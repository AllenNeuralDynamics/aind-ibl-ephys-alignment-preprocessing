"""Conversion decisions survive dispatch and control both extractors."""

import json
import shutil
from types import SimpleNamespace

import pandas as pd
import pytest
from aind_ephys_ibl_gui_conversion.conversion_plan import PLAN_FILENAME, inventory_digest

from aind_ibl_ephys_alignment_preprocessing import stages
from aind_ibl_ephys_alignment_preprocessing.conversion_planning import (
    build_discovery_plans,
    carry_unit_diagnostics,
    read_plan_registry,
)
from aind_ibl_ephys_alignment_preprocessing.diagnostics import require_coherence_blocks, require_discovery_plans
from aind_ibl_ephys_alignment_preprocessing.ephys_inventory import carry_inventory, discover_inventory

from .test_ephys_inventory import _config, _sources, _write


def test_surface_only_request_is_reported_in_saved_discovery_plan(tmp_path, monkeypatch):
    from aind_diagnostics import ReportedFailure

    config = _config(tmp_path).model_copy(update={"coherence_block_source": "surface"})
    sources = _sources(config)
    monkeypatch.setattr(stages, "_probe_viability", lambda *args: (True, None, []))
    stages.stage_discover(config, inventory_sources=sources)
    registry = json.loads((config.results_root / PLAN_FILENAME).read_text())
    plan = registry["units"]["rec__ProbeA"]
    assert plan["status"] == "blocked"
    diagnosis = next(d for d in plan["diagnostics"] if d["code"] == "preprocessing.coherence_blocks_absent")
    assert diagnosis["observed"]["requested_block_source"] == "surface"
    assert diagnosis["observed"]["available_block_roles"] == []
    assert diagnosis["subject"]["unit"] == "rec__ProbeA"
    with pytest.raises(ReportedFailure) as caught:
        require_discovery_plans(config.results_root)
    message = str(caught.value)
    assert "Coherency block source" in message and "'all'" in message and "surface_finding" in message


def test_coherence_request_keeps_unknown_roles_and_checks_selected_blocks():
    from aind_diagnostics import ReportedFailure

    plan = {
        "unit": "session__ProbeA",
        "scope": {"collection": "ProbeA"},
        "continuous_inputs": [
            {"asset": "raw", "path": "main.zarr", "role": "main", "selected": True},
            {"asset": "raw", "path": "other.zarr", "role": "unknown", "selected": True},
            {"asset": "surface", "path": "surface.zarr", "role": "surface", "selected": False},
        ],
    }
    require_coherence_blocks(plan, "all")
    require_coherence_blocks(plan, "main")
    with pytest.raises(ReportedFailure) as caught:
        require_coherence_blocks(plan, "surface")
    diagnosis = caught.value.diagnostic_report["diagnostics"][0]
    assert diagnosis["observed"]["available_block_roles"] == ["main", "unknown"]
    assert len(diagnosis["evidence"]) == 2
    assert diagnosis["evidence"][1]["role"] == "unknown"
    assert plan["continuous_inputs"][1]["role"] == "unknown"
    plan["continuous_inputs"][2]["selected"] = True
    require_coherence_blocks(plan, "surface")


def test_equivalent_coherence_failures_group_without_discarding_block_evidence():
    from aind_diagnostics import DiagnosticReport

    from aind_ibl_ephys_alignment_preprocessing.diagnostics import coherence_request_diagnostic

    diagnoses = []
    for unit in ("day1__ProbeA", "day2__ProbeB"):
        plan = {
            "unit": unit,
            "scope": {"collection": unit.split("__")[1]},
            "continuous_inputs": [
                {"asset": unit, "path": f"{unit}/main.zarr", "role": "main", "selected": True},
                {"asset": unit, "path": f"{unit}/other.zarr", "role": "unknown", "selected": True},
            ],
        }
        diagnoses.append(coherence_request_diagnostic(plan, "surface"))
    report = DiagnosticReport(diagnostics=tuple(diagnoses))
    text = report.render()
    assert text.count("ERROR:") == 1
    assert "Affected (2)" in text
    assert text.count("Next step:") == 1
    assert "main.zarr" not in text and "Selected blocks:" not in text
    assert "main, unknown" in text and "surface_finding" in text
    wire = report.to_dict()
    assert wire["diagnostics"][1]["evidence"][1] == {
        "asset": "day2__ProbeB",
        "path": "day2__ProbeB/other.zarr",
        "role": "unknown",
    }


def test_canonical_unit_worker_and_pack_plans(tmp_path, monkeypatch):
    config = _config(tmp_path)
    sources = _sources(config)
    monkeypatch.setattr(stages, "_probe_viability", lambda *args: (True, None, []))
    (path,) = stages.stage_discover(config, inventory_sources=sources)
    inventory = json.loads((config.results_root / "ephys_inventory.json").read_text())
    registry = read_plan_registry(config.results_root, inventory)
    assert registry["execution_enabled"] is False
    assert set(registry["units"]) == {"rec__ProbeA"}
    plan = registry["units"]["rec__ProbeA"]
    assert plan["main_recording"]["experiment"] == "experiment7"
    assert plan["main_recording"]["reason"] == "longest_recorded_duration"

    flattened = tmp_path / "flattened"
    shutil.copytree(path.parent, flattened)
    cfg = stages.find_ephys_stream_config(flattened)
    assert cfg["conversion_plan"] == PLAN_FILENAME
    worker = tmp_path / "worker/rec__ProbeA"
    carry_unit_diagnostics(cfg, worker)
    assert json.loads((worker / PLAN_FILENAME).read_text()) == plan

    # Both saved artifacts reach the extraction wrapper together.
    calls = []
    monkeypatch.setattr(stages, "run_ephys_for_stream", lambda *a, **k: calls.append(k))
    stages.stage_ephys(config.model_copy(update={"results_root": tmp_path / "extract"}), stream_config=cfg)
    assert len(calls) == 1
    actual_plan, actual_inventory = calls[0]["conversion_decisions"]
    assert actual_plan == plan
    assert actual_inventory["scope"]["collection"] == "ProbeA"

    pack = config.model_copy(
        update={"manifest_csv": config.results_root / "manifest.csv", "results_root": tmp_path / "pack"}
    )
    carry_inventory(pack)
    assert json.loads((pack.results_root / "123" / PLAN_FILENAME).read_text()) == registry


def test_stale_plan_registry_and_unit_plan_are_refused(tmp_path):
    config = _config(tmp_path)
    inventory = discover_inventory(config, [], _sources(config))
    registry = json.loads((config.results_root / PLAN_FILENAME).read_text())
    registry["inventory_digest"] = "stale"
    _write(config.results_root / PLAN_FILENAME, registry)
    with pytest.raises(ValueError, match="do not match"):
        read_plan_registry(config.results_root, inventory)
    inv_path = tmp_path / "input/ephys_inventory.json"
    plan_path = tmp_path / "input" / PLAN_FILENAME
    _write(inv_path, inventory)
    _write(plan_path, {"inventory_digest": "stale"})
    with pytest.raises(ValueError, match="does not match"):
        carry_unit_diagnostics(
            {"_inventory_path": str(inv_path), "_conversion_plan_path": str(plan_path)}, tmp_path / "worker"
        )


def test_malformed_worker_inventory_uses_the_generic_file_report(tmp_path):
    from aind_diagnostics import DiagnosticError

    path = tmp_path / "ephys_inventory.json"
    path.write_text('{"private": "source data", broken}')
    with pytest.raises(DiagnosticError) as caught:
        carry_unit_diagnostics({"_inventory_path": str(path)}, tmp_path / "worker")
    diagnosis = caught.value.diagnostic_report["diagnostics"][0]
    assert diagnosis["code"] == "preprocessing.invalid_json"
    assert "recording inventory" in diagnosis["message"]
    assert diagnosis["subject"]["path"] == str(path)
    assert "source data" not in json.dumps(caught.value.diagnostic_report)
    assert diagnosis["observed"]["column"] > 1


def test_rows_in_one_unit_must_agree_on_overrides(tmp_path):
    config = _config(tmp_path)
    inventory = discover_inventory(config, [], _sources(config))
    frame = pd.read_csv(config.manifest_csv)
    frame["main_recording_id"] = "first"
    other = frame.copy()
    other["main_recording_id"] = "second"
    with pytest.raises(ValueError, match="Conflicting main_recording_id"):
        build_discovery_plans(inventory, pd.concat([frame, other]))


def test_override_survives_per_sort_launcher_with_relocated_outputs(tmp_path):
    config = _config(tmp_path)
    sources = _sources(config)
    raw = config.data_root / "raw/ecephys_compressed"
    original = next(raw.iterdir())
    longer = raw / original.name.replace("experiment7", "experiment8")
    shutil.copytree(original, longer)
    attrs = json.loads((longer / ".zattrs").read_text())
    attrs["annotations"]["experiment_name"] = "experiment8"
    _write(longer / ".zattrs", attrs)
    _write(longer / "traces_seg0/.zarray", {"shape": [300000, 2]})
    inventory = discover_inventory(config, [], sources)
    default = read_plan_registry(config.results_root, inventory)["units"]["rec__ProbeA"]
    assert default["main_recording"]["experiment"] == "experiment8"
    assert default["status"] == "blocked"  # no sorting for the longer block

    chosen = next(r for r in inventory["recordings"] if r["experiment"] == "experiment7")
    frame = pd.read_csv(config.manifest_csv)
    frame["main_recording_id"] = chosen["id"]
    frame.to_csv(config.manifest_csv, index=False)
    inventory = discover_inventory(config, [], sources)
    expected = read_plan_registry(config.results_root, inventory)["units"]["rec__ProbeA"]
    assert expected["main_recording"]["reason"] == "explicit_override"
    _write(config.data_root / "ephys_inventory.json", inventory)
    shutil.copy2(config.results_root / PLAN_FILENAME, config.data_root / PLAN_FILENAME)
    (config.data_root / "sorted/spikesorted").mkdir()
    _write(config.data_root / "sorted/data_description.json", {"source_data": ["rec"]})

    launcher = config.model_copy(update={"results_root": tmp_path / "launcher"})
    (path,) = stages.stage_ephys_launch(launcher)
    assert json.loads((path.parent / PLAN_FILENAME).read_text()) == expected
    # Older inventory-only intermediates can also resolve the CSV override.
    (config.data_root / PLAN_FILENAME).unlink()
    legacy = config.model_copy(update={"results_root": tmp_path / "legacy-launcher"})
    (path,) = stages.stage_ephys_launch(legacy)
    assert json.loads((path.parent / PLAN_FILENAME).read_text()) == expected


def test_rejected_manifest_rows_still_have_plans(tmp_path, monkeypatch):
    from aind_ibl_ephys_alignment_preprocessing.coverage import CoverageError

    config = _config(tmp_path)
    sources = _sources(config)
    monkeypatch.setattr(stages, "_probe_viability", lambda *a: (False, "no track", []))
    with pytest.raises(CoverageError):
        stages.stage_discover(config, inventory_sources=sources)
    inventory = json.loads((config.results_root / "ephys_inventory.json").read_text())
    registry = read_plan_registry(config.results_root, inventory)
    assert "rec__ProbeA" in registry["units"]
    assert registry["inventory_digest"] == inventory_digest(inventory)


@pytest.mark.parametrize("fail", [False, True])
@pytest.mark.parametrize("source", ["all", "surface"])
def test_worker_shares_execution_and_records_outcome(tmp_path, monkeypatch, fail, source):
    import aind_ephys_ibl_gui_conversion.ephys as converter

    from aind_ibl_ephys_alignment_preprocessing import conversion_planning, ephys

    config = _config(tmp_path)
    (config.data_root / "sorted/spikesorted").mkdir(parents=True)
    (config.data_root / "raw/ecephys_compressed").mkdir(parents=True)
    statuses, calls = [], []
    execution = SimpleNamespace(
        check_request=lambda collection: None,
        stream=SimpleNamespace(output_folder=tmp_path / "output", blocks=[SimpleNamespace(source="main")]),
        write_receipt=lambda destination, status, **kwargs: statuses.append(status),
    )
    monkeypatch.setattr(conversion_planning, "bind_extraction", lambda *args: execution)

    def extract(*args, **kwargs):
        calls.append(kwargs["execution"])
        if fail:
            raise RuntimeError("extraction failed")

    monkeypatch.setattr(converter, "extract_spikes", extract)
    monkeypatch.setattr(converter, "extract_continuous", extract)
    args = ("sort", "rec", "ProbeA", None, stages.prepare_result_dirs("123", config.results_root), config.data_root)
    plan = {
        "scope": {"collection": "ProbeA"},
        "continuous_inputs": [{"asset": "raw", "path": "main.zarr", "role": "main", "selected": True}],
    }
    if fail:
        with pytest.raises(RuntimeError, match="extraction failed"):
            ephys.run_ephys_for_stream(*args, conversion_decisions=(plan, {}), coherence_block_source=source)
    else:
        ephys.run_ephys_for_stream(*args, conversion_decisions=(plan, {}), coherence_block_source=source)
    assert calls == [execution, execution]
    assert statuses == ["started", "failed" if fail else "complete"]


def test_binder_uses_exact_asset_roots(tmp_path, monkeypatch):
    import aind_ephys_ibl_gui_conversion.planned_extraction as extraction

    from aind_ibl_ephys_alignment_preprocessing.conversion_planning import bind_extraction

    main, secondary, sorted_root = (tmp_path / name for name in ("raw", "surface", "sorted"))
    for root in (main, secondary, sorted_root):
        root.mkdir()
    inv = dict(assets=[dict(key="r", name="raw"), dict(key="s", name="surface")])
    plan = dict(
        plan_version="1.0.0",
        inventory_digest=inventory_digest(inv),
        status="ready",
        findings=[],
        main_recording=dict(id="main", asset="r"),
        analyzers=[dict(id="a", asset="sort")],
        sorting_family="f",
        sorting_families=[dict(id="f", analyzer_ids=["a"])],
        continuous_inputs=[
            dict(id="main", asset="r", selected=True, role="main"),
            dict(id="secondary", asset="s", selected=True, role="surface"),
        ],
    )
    captured = []
    monkeypatch.setattr(extraction, "prepare_extraction", lambda *args: captured.append(args))
    bind_extraction(plan, inv, tmp_path, sorted_root, main, tmp_path / "results")
    assert captured[0][2] == dict(r=main, s=secondary, sort=sorted_root)

    # Renamed fixed slots still bind by asset identity; main is not inferred
    # from the sorting's single-input resolver or from mount ordering.
    main.rename(tmp_path / "slot_two")
    secondary.rename(tmp_path / "slot_one")
    for slot, name in (("slot_two", "raw"), ("slot_one", "surface")):
        _write(tmp_path / slot / "data_description.json", dict(name=name))
        (tmp_path / slot / "ecephys_compressed").mkdir()
    bind_extraction(plan, inv, tmp_path, sorted_root, None, tmp_path / "results")
    assert captured[-1][2] == dict(r=tmp_path / "slot_two", s=tmp_path / "slot_one", sort=sorted_root)
