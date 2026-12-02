"""Real manifest and recording metadata protect the default capsule workflow."""

import gzip
import json
from pathlib import Path

import pandas as pd
import pytest
from aind_diagnostics import ReportedFailure

from aind_ibl_ephys_alignment_preprocessing.conversion_planning import build_discovery_plans
from aind_ibl_ephys_alignment_preprocessing.diagnostics import require_coherence_blocks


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


def test_real_main_only_recording_still_requires_surface_data(real_session):
    inventory, frame = real_session
    registry = build_discovery_plans(inventory, frame, coherence_block_source="surface")
    plan = next(iter(registry["units"].values()))
    plan["continuous_inputs"] = [r for r in plan["continuous_inputs"] if r["role"] == "main"]
    with pytest.raises(ReportedFailure) as caught:
        require_coherence_blocks(plan, "surface")
    diagnosis = caught.value.diagnostic_report["diagnostics"][0]
    assert diagnosis["code"] == "preprocessing.coherence_blocks_absent"
    assert diagnosis["observed"]["available_block_roles"] == ["main"]
    require_coherence_blocks(plan, "main")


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
