"""Asset discovery, zarr level selection, and output directory preparation."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from aind_s3_cache.json_utils import get_json
from aind_s3_cache.uri_utils import as_pathlike
from aind_zarr_utils.neuroglancer import get_image_sources
from aind_zarr_utils.pipeline_transformed import (
    alignment_zarr_uri_and_metadata_from_zarr_or_asset_pathlike,
    pipeline_transforms_local_paths,
)

from aind_ibl_ephys_alignment_preprocessing._constants import (
    REGISTRATION_TRANSFORMS,
    TEMPLATE_TO_CCF_FORWARD_WARP,
    TEMPLATE_TO_CCF_TRANSFORMS,
)
from aind_ibl_ephys_alignment_preprocessing.registration_frame import (
    REGISTRATION_SIDECAR_NAMES,
    check_registration_template,
    find_registration_sidecar,
)
from aind_ibl_ephys_alignment_preprocessing.types import (
    AssetInfo,
    OutputDirs,
    PipelineRegistrationInfo,
    ZarrPaths,
)

if TYPE_CHECKING:
    from aind_ibl_ephys_alignment_preprocessing.types import PipelineConfig

logger = logging.getLogger(__name__)


def image_asset_path(data_root: Path, source_uri: str) -> Path:
    """Locate a mounted image asset from its URI and processing layout.

    S3 prefixes may have several components. Code Ocean mounts the asset under
    its own directory name, without the bucket's enclosing prefix directories.
    Neither acquisition prefixes nor timestamps identify that directory.
    """
    kind, _, path = as_pathlike(source_uri)
    for parent in path.parents:
        if parent.name == "image_tile_fusing":
            asset = parent.parent
            break
    else:
        raise ValueError(f"Image source has no image_tile_fusing asset layout: {source_uri!r}")
    if kind != "s3" and asset.is_absolute() and Path(asset).is_dir():
        return Path(asset)
    return data_root / asset.name


#: Legacy CSV registration settings retained for backwards compatibility.
PER_BRAIN_PATH_COLUMNS = ("registration_asset", "template_to_ccf_asset")


def manifest_registration_override(config: PipelineConfig) -> Path | None:
    """Return the resolved ``registration_asset`` override, including legacy CSV input.

    See :func:`manifest_per_brain_path`.
    """
    return manifest_per_brain_path(config, "registration_asset")


def manifest_template_override(config: PipelineConfig) -> Path | None:
    """Return the resolved template override, including legacy CSV input.

    See :func:`manifest_per_brain_path`.
    """
    return manifest_per_brain_path(config, "template_to_ccf_asset")


def manifest_per_brain_path(config: PipelineConfig, column: str) -> Path | None:
    """Return a registration choice from run settings, legacy CSV, or discovery.

    Every supplied source must agree. The name is retained for compatibility
    with callers that previously read these choices only from CSV columns.

    Parameters
    ----------
    config : PipelineConfig
        Pipeline configuration with resolved paths.
    column : str
        Registration setting naming a directory.

    Returns
    -------
    Path or None
        The path fragment, relative to ``config.data_root``, or ``None`` when
        the column is absent/empty (the overwhelming majority of manifests).

    Raises
    ------
    ValueError
        If supplied sources name different directories.
    """
    from aind_ibl_ephys_alignment_preprocessing.registration_settings import resolve_registration_settings

    return resolve_registration_settings(config)[column]


def resolve_template_to_ccf_dir(config: PipelineConfig) -> Path | None:
    """Resolve the manifest's template->CCF directory, for brains registered to another template.

    Parameters
    ----------
    config : PipelineConfig
        Pipeline configuration with resolved paths.

    Returns
    -------
    Path or None
        The directory, or ``None`` to keep the pipeline's SmartSPIM template->CCF chain.

    Raises
    ------
    FileNotFoundError
        If the directory does not exist or lacks a transform the run needs; ``emit_qc`` adds the forward warp.
    """
    override = manifest_template_override(config)
    if override is None:
        return None
    tmpl_dir = config.data_root / override
    if not tmpl_dir.is_dir():
        raise FileNotFoundError(
            f"template_to_ccf_asset {override} not found under {config.data_root} (resolved to {tmpl_dir})"
        )
    required = TEMPLATE_TO_CCF_TRANSFORMS + ((TEMPLATE_TO_CCF_FORWARD_WARP,) if config.emit_qc else ())
    missing = [name for name in required if not (tmpl_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"template_to_ccf_asset {override} is missing {', '.join(missing)} in {tmpl_dir}")
    logger.info("using template->CCF override %s", tmpl_dir)
    return tmpl_dir


def resolve_registration_dir(config: PipelineConfig, asset_path: Path) -> tuple[Path, str | None]:
    """Resolve the registration directory and the channel it was computed from.

    Without an override this is the stitched asset's own
    ``image_atlas_alignment/<channel>/``, and the channel is left to the caller
    (``processing.json`` names it). With one, the manifest points straight at a
    directory and the channel comes from its *name* -- ``processing.json`` names
    the channel that was registered in error, which is the whole reason an
    override exists, so it must not be consulted.

    Parameters
    ----------
    config : PipelineConfig
        Pipeline configuration with resolved paths.
    asset_path : Path
        The stitched SmartSPIM asset root.

    Returns
    -------
    tuple[Path, str or None]
        ``(registration_dir, channel)``. *channel* is ``None`` when there is no
        override, meaning "keep whatever the asset's own metadata says".

    Raises
    ------
    FileNotFoundError
        If the override names a directory that does not exist, or one missing
        either transform or the transform sidecar.
    """
    override = manifest_registration_override(config)
    if override is None:
        return asset_path / "image_atlas_alignment", None

    reg_dir = config.data_root / override
    if not reg_dir.is_dir():
        raise FileNotFoundError(
            f"registration_asset {override} not found under {config.data_root} (resolved to {reg_dir})"
        )
    missing = [name for name in REGISTRATION_TRANSFORMS if not (reg_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"registration_asset {override} is missing {', '.join(missing)} in {reg_dir}")
    # Without a sidecar the frame falls back to the pipeline's anchored geometry and
    # the template to the pipeline's, both guesses an off-pipeline registration
    # usually breaks, silently.
    if find_registration_sidecar(reg_dir) is None:
        raise FileNotFoundError(
            f"registration_asset {override} has no transform sidecar ({' or '.join(REGISTRATION_SIDECAR_NAMES)}) "
            f"in {reg_dir}; it declares the frame and template the registration was computed in. Generate it "
            "beside the transforms (README: 'Generate the sidecar from ANTs outputs')."
        )
    # ``ccf_<channel>`` is the standalone capsule's layout; the pipeline's own is
    # ``image_atlas_alignment/<channel>``, where the name is already the channel.
    channel = reg_dir.name.removeprefix("ccf_")
    logger.info("using registration override %s (channel %s)", reg_dir, channel)
    return reg_dir, channel


def find_asset_info(config: PipelineConfig) -> AssetInfo:
    """Discover histology inputs while preserving actionable filesystem failures."""
    from aind_diagnostics import input_file

    with input_file(config.data_root, role="histology inputs"):
        return _find_asset_info(config)


def _find_asset_info(config: PipelineConfig) -> AssetInfo:
    """Discover SmartSPIM asset structure from the Neuroglancer JSON.

    Parameters
    ----------
    config : PipelineConfig
        Pipeline configuration with resolved paths.

    Returns
    -------
    AssetInfo
        Discovered asset metadata (paths, zarr channels, transforms).

    Raises
    ------
    ValueError
        If no image sources are found in the Neuroglancer file.
    FileNotFoundError
        If the inferred asset path does not exist.
    """
    from aind_diagnostics import Diagnostic, DiagnosticError, DiagnosticReport, input_file

    with input_file(config.neuroglancer_file, role="Neuroglancer annotations"):
        ng_data = get_json(str(config.neuroglancer_file))
    sources = get_image_sources(ng_data, remove_zarr_protocol=True)
    a_zarr_uri = next(iter(sources.values()), None)
    if a_zarr_uri is None:
        raise ValueError("No image sources found in neuroglancer data")
    asset_paths = {image_asset_path(config.data_root, uri) for uri in sources.values() if uri}
    if len(asset_paths) != 1:
        raise ValueError(f"Neuroglancer image layers reference multiple assets: {sources!r}")
    asset_path = next(iter(asset_paths))
    if not asset_path.exists():
        raise FileNotFoundError(f"Asset path not found: {asset_path}")
    asset_path_str = str(asset_path)
    zarr_path = asset_path / "image_tile_fusing" / "OMEZarr"
    image_channel_zarrs = [p for p in zarr_path.iterdir() if p.is_dir() and p.suffix == ".zarr"]
    with input_file(
        asset_path,
        role="histology metadata",
        asset=asset_path.name,
        expected="Readable acquisition and processing metadata describing the histology images and registration.",
    ):
        alignment_zarr_uri, metadata, processing_data = alignment_zarr_uri_and_metadata_from_zarr_or_asset_pathlike(
            asset_uri=asset_path_str,
        )

    # An override moves the transforms out of the stitched asset, and with them
    # the channel they were computed from. The zarr itself never moves: only
    # the registration directory lives elsewhere.
    registration_dir_path, override_channel = resolve_registration_dir(config, asset_path)
    if override_channel is not None:
        override_zarr = zarr_path / f"{override_channel}.zarr"
        if not override_zarr.is_dir():
            raise DiagnosticError(
                DiagnosticReport(
                    diagnostics=(
                        Diagnostic(
                            code="preprocessing.registration_channel_missing",
                            message="The registration override names a channel absent from the histology asset.",
                            expected="A histology image channel matching the registration override.",
                            observed={
                                "requested_channel": override_channel,
                                "available_channels": [
                                    str(channel) for channel in sorted(p.stem for p in image_channel_zarrs)
                                ],
                            },
                            subject={"asset": asset_path.name, "path": str(override_zarr)},
                            next_step="Check the registration override and select the intended histology channel.",
                        ),
                    )
                )
            )
        alignment_zarr_uri = override_zarr.as_posix()

    other_channels = list({p.as_posix() for p in image_channel_zarrs} - {alignment_zarr_uri})
    zarr_paths = ZarrPaths(
        registration=alignment_zarr_uri,
        additional=other_channels,
        metadata=metadata,
        processing=processing_data,
    )

    pt_tx_str, pt_tx_inverted, img_tx_str, img_tx_inverted = pipeline_transforms_local_paths(
        alignment_zarr_uri,
        processing_data,
        anonymous=True,
    )
    pipeline_reg_info = PipelineRegistrationInfo(
        pt_tx_str=pt_tx_str,
        pt_tx_inverted=pt_tx_inverted,
        img_tx_str=img_tx_str,
        img_tx_inverted=img_tx_inverted,
    )

    if override_channel is None:
        # No override: the registration lives beside the channel the asset's own
        # metadata nominated, so the stem is the channel.
        registration_dir_path = registration_dir_path / Path(alignment_zarr_uri).stem
    template_to_ccf_dir = resolve_template_to_ccf_dir(config)
    check_registration_template(registration_dir_path, config.template_25, template_to_ccf_dir)
    return AssetInfo(
        asset_path=asset_path,
        asset_uri=_infer_asset_uri(a_zarr_uri),
        zarr_volumes=zarr_paths,
        pipeline_registration_chains=pipeline_reg_info,
        registration_dir_path=registration_dir_path,
        template_to_ccf_dir=template_to_ccf_dir,
    )


def _infer_asset_uri(source_uri: str) -> str | None:
    """Infer the asset-level URI from a source URI inside that asset.

    Neuroglancer sources often point inside the stitched SmartSPIM asset, for
    example ``s3://bucket/<asset>/image_tile_fusing/...``. The datapackage
    registry should name the asset that contains ``image_atlas_alignment/``,
    not the nested zarr. The processing directory marks the asset boundary,
    including any enclosing S3 prefix directories.
    """
    if "://" not in source_uri:
        return None
    return source_uri.split("/image_tile_fusing/", 1)[0]


def prepare_result_dirs(mouse_id: str, results_root: Path) -> OutputDirs:
    """Create the output directory tree for a single mouse.

    Parameters
    ----------
    mouse_id : str
        Mouse identifier.
    results_root : Path
        Root results directory.

    Returns
    -------
    OutputDirs
        Freshly-created directory tree.
    """
    histology_ccf = results_root / mouse_id / "ccf_space_histology"
    histology_img = results_root / mouse_id / "image_space_histology"
    tracks_root = results_root / mouse_id / "track_data"
    spim = tracks_root / "spim"
    template = tracks_root / "template"
    ccf = tracks_root / "ccf"
    bregma = tracks_root / "bregma_xyz"
    for d in (histology_ccf, histology_img, spim, template, ccf, bregma):
        d.mkdir(parents=True, exist_ok=True)
    return OutputDirs(histology_ccf, histology_img, tracks_root, spim, template, ccf, bregma)


def determine_desired_level(zarr_metadata: dict, desired_voxel_size_um: float) -> int:  # type: ignore[type-arg]
    """Select the highest-resolution multiscale level not exceeding *desired_voxel_size_um*.

    Parameters
    ----------
    zarr_metadata : dict
        OME-Zarr metadata containing ``coordinateTransformations``.
    desired_voxel_size_um : float
        Target voxel size in micrometers. Required rather than defaulted: the one
        value that governs a run lives on
        :attr:`~aind_ibl_ephys_alignment_preprocessing.types.PipelineConfig.desired_voxel_size_um`,
        and a second default here would be dead code that still reads like the
        answer.

    Returns
    -------
    int
        Zero-based multiscale level index.

    Notes
    -----
    The comparison is against ``min(z, y, x)`` of each level, so on an
    anisotropic pyramid the target acts as a floor on the *finest* axis rather
    than a target for the grid: a volume whose z is finer than its xy is selected
    on z and processed with xy coarser than asked for.
    """
    scales = np.array([np.array(x[0]["scale"][2:]).min() for x in zarr_metadata["coordinateTransformations"]])
    level: int = int(
        np.maximum(
            np.searchsorted(scales, desired_voxel_size_um, side="right") - 1,
            0,
        )
    )
    return level
