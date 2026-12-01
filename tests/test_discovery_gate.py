"""Discovery refuses plans that extraction cannot execute."""

import json

import pytest

from aind_ibl_ephys_alignment_preprocessing.diagnostics import require_discovery_plans


@pytest.mark.parametrize("status", ["ready", "incomplete", "blocked"])
def test_discovery_gate_distinguishes_missing_sorting_from_blocked(tmp_path, status):
    (tmp_path / "ephys_conversion_plan.json").write_text(json.dumps({"units": {"ProbeA": {"status": status}}}))
    inventory = {
        "findings": [
            {
                "code": "source_scan_incomplete",
                "asset": "raw-asset",
                "path": ".",
                "detail": "AccessDenied",
            }
        ]
    }
    (tmp_path / "ephys_inventory.json").write_text(json.dumps(inventory))
    if status == "blocked":
        with pytest.raises(RuntimeError, match="raw-asset.*AccessDenied"):
            require_discovery_plans(tmp_path)
    else:
        require_discovery_plans(tmp_path)


def test_legacy_discovery_without_plan(tmp_path):
    require_discovery_plans(tmp_path)


def test_incomplete_continuous_input_stops_at_discovery(tmp_path):
    plan = {
        "status": "incomplete",
        "findings": [
            {
                "code": "continuous_input_unresolved",
                "reason": "lfp_duration_mismatch",
                "severity": "incomplete",
            }
        ],
    }
    (tmp_path / "ephys_conversion_plan.json").write_text(json.dumps({"units": {"June1__ProbeA": plan}}))
    with pytest.raises(RuntimeError, match="lfp_duration_mismatch"):
        require_discovery_plans(tmp_path)


def test_missing_sorted_shanks_can_still_execute(tmp_path):
    plan = {
        "status": "incomplete",
        "findings": [
            {
                "code": "main_shanks_without_sorting",
                "severity": "incomplete",
            }
        ],
    }
    (tmp_path / "ephys_conversion_plan.json").write_text(json.dumps({"units": {"ProbeA": plan}}))
    require_discovery_plans(tmp_path)
