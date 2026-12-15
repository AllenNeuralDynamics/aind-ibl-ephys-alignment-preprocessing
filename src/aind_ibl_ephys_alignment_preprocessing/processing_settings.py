"""Freeze processing choices at discovery for downstream stages."""

import json
from pathlib import Path
from typing import Any

from aind_ibl_ephys_alignment_preprocessing.types import PipelineConfig

PROCESSING_SETTINGS_FILENAME = "processing_settings.json"


def processing_settings(config: PipelineConfig) -> dict[str, Any]:
    """Record the settings that govern discovery's plans and viable work."""
    return {
        "schema_version": 1,
        "coherence_block_source": config.coherence_block_source,
        "emit_qc": config.emit_qc,
        "skip_ephys": config.skip_ephys,
    }


def write_processing_settings(config: PipelineConfig) -> dict[str, Any]:
    """Save effective settings beside the filtered manifest."""
    settings = processing_settings(config)
    (config.results_root / PROCESSING_SETTINGS_FILENAME).write_text(json.dumps(settings, indent=2) + "\n")
    return settings


def bind_processing_settings(config: PipelineConfig, saved: Any, **explicit: str | bool | None) -> PipelineConfig:
    """Apply discovery's settings and reject contradictory legacy arguments."""
    if (
        not isinstance(saved, dict)
        or type(saved.get("schema_version")) is not int
        or saved["schema_version"] != 1
        or saved.get("coherence_block_source") not in ("all", "main", "surface")
        or any(type(saved.get(key)) is not bool for key in ("emit_qc", "skip_ephys"))
    ):
        raise ValueError("Invalid discovery processing settings")
    updates = {key: saved[key] for key in ("coherence_block_source", "emit_qc", "skip_ephys")}
    for key, value in explicit.items():
        if value is not None and updates[key] != value:
            raise ValueError(
                f"{key}={value!r} conflicts with discovery's {updates[key]!r}; rerun discovery to change it"
            )
    return config.model_copy(update=updates)


def read_processing_settings(directory: Path) -> Any:
    """Read the optional sidecar from a discovery capture."""
    path = directory / PROCESSING_SETTINGS_FILENAME
    if not path.is_file():
        return None
    saved = json.loads(path.read_text())
    if not isinstance(saved, dict):
        raise ValueError(f"Expected a settings object in {path}")
    return saved
