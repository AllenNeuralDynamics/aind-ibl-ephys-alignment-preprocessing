"""Real manifest and recording metadata protect the default capsule workflow."""

import gzip
import json
from pathlib import Path

import pandas as pd
import pytest

from aind_ibl_ephys_alignment_preprocessing.conversion_planning import build_discovery_plans
from aind_ibl_ephys_alignment_preprocessing.diagnostics import require_coherence_blocks, require_discovery_plans


@pytest.fixture
def real_session():
    root = Path(__file__).parent / "fixtures/real_sessions"
    inventory = json.loads(gzip.decompress((root / "860083.json.gz").read_bytes()))
    return inventory, pd.read_csv(root / "860083_manifest.csv")


def test_real_quadbase_manifest_passes_surface_only_discovery(real_session):
    inventory, frame = real_session
    registry = build_discovery_plans(inventory, frame, coherence_block_source="surface")
    expected = {f"Probe{probe}-{shank}" for probe in "ABC" for shank in range(1, 5)}
    assert len(registry["units"]) == len(frame) == 12
    assert {p["scope"]["collection"] for p in registry["units"].values()} == expected
    for plan in registry["units"].values():
        assert plan["status"] == "ready", plan.get("diagnostics")
        assert plan["main_recording"]["experiment"] == "experiment1"
        assert not plan.get("diagnostics")
        require_coherence_blocks(plan, "surface")
        assert [r["role"] for r in plan["continuous_inputs"]].count("surface") == 2


def test_real_nidaq_only_experiments_do_not_block_alignment(tmp_path):
    root = Path(__file__).parent / "fixtures"
    inventory = json.loads(gzip.decompress((root / "main_only_856493.json.gz").read_bytes()))
    sorted_asset = next(a for a in inventory["assets"] if a["role"] == "sorted")
    frame = pd.DataFrame(
        [
            dict(
                mouseid="856493",
                sorted_recording=sorted_asset["name"],
                probe_file="tracks.json",
                ephys_collection=f"ProbeC-{shank}",
            )
            for shank in range(1, 5)
        ]
    )
    registry = build_discovery_plans(inventory, frame, coherence_block_source="surface")
    assert len(registry["units"]) == 4
    for plan in registry["units"].values():
        assert plan["status"] == "ready"
        assert len(plan["continuous_inputs"]) == 1
        assert plan["continuous_inputs"][0]["role"] == "main"
        assert plan["main_recording"]["experiment"] == "experiment1"
        require_coherence_blocks(plan, "surface")
        (diagnosis,) = plan["diagnostics"]
        assert diagnosis["code"] == "preprocessing.surface_coherency_omitted"
        assert diagnosis["severity"] == "warning"
        assert diagnosis["observed"]["available_block_roles"] == ["main"]
    (tmp_path / "ephys_conversion_plan.json").write_text(json.dumps(registry))
    require_discovery_plans(tmp_path)
    # Later experiments have auxiliary data, not missing/unknown probe roles.
    secondary = [r for r in inventory["recordings"] if r["experiment"] != "experiment1"]
    assert {r["experiment"] for r in secondary} == {"experiment2", "experiment3", "experiment4"}
    assert all("NI-DAQ" in r["stream"] for r in secondary)


def test_real_manifest_mismatch_keeps_the_requested_collection(real_session):
    inventory, frame = real_session
    frame = frame.iloc[[0]].copy()
    frame["ephys_collection"] = "ProbeD-1"
    registry = build_discovery_plans(inventory, frame, coherence_block_source="surface")
    plan = next(iter(registry["units"].values()))
    assert plan["scope"]["collection"] == "ProbeD-1"
    assert plan["status"] == "blocked"
    assert plan["main_recording"] is None
    assert "no_main_recording" in {f["code"] for f in plan["findings"]}
