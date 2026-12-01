"""Discovery diagnostics distinguish missing outputs, failed access and annotations."""

import json
from pathlib import Path

import pandas as pd
import pytest
from aind_ephys_ibl_gui_conversion.diagnostics import DiagnosticReport

from aind_ibl_ephys_alignment_preprocessing.coverage import CoverageError, build_coverage
from aind_ibl_ephys_alignment_preprocessing.diagnostics import check_diagnostics, check_sorting_output, discovery_report
from aind_ibl_ephys_alignment_preprocessing.stages import _assert_coverage, _track_annotation_present
from aind_ibl_ephys_alignment_preprocessing.types import ManifestRow


def _row(index=0):
    return ManifestRow.from_series(
        pd.Series(
            dict(
                mouseid=856493,
                sorted_recording="ecephys_856493_2026-07-23_15-12-36_sorted_2026-09-30_20-16-07",
                probe_file="856493_FINAL_AL_XY_20261019",
                ephys_collection=f"ProbeA-{index + 1}",
                histology_track_id=f"20260723_ProbeA_Shank{index + 1}",
            ),
            name=index,
        )
    )


def test_absent_collection_has_authorable_location_and_observed_alternatives(tmp_path):
    directory = tmp_path / "postprocessed"
    directory.mkdir()
    for index in range(1, 5):
        (directory / f"experiment1_Record Node 103#Neuropix-PXI-111.ProbeC-{index}_recording1.zarr").mkdir()
    row = _row()
    result = check_sorting_output(tmp_path, row, Path("manifest.csv"))
    assert not result.passed
    diagnostic = result.diagnostics[0]
    assert diagnostic.outcome == "failed"
    assert diagnostic.observed["available_sorted_collections"] == [f"ProbeC-{i}" for i in range(1, 5)]
    assert diagnostic.subject["column"] == "ephys_collection"
    assert diagnostic.subject["row"] == 2
    assert "bad sorting" not in result.reason
    assert "Verify" in diagnostic.next_step


def test_inspection_failure_does_not_claim_collection_absence(tmp_path, monkeypatch):
    row = _row()

    def denied(_path):
        raise PermissionError("AccessDenied https://host/object?credential=secret")

    monkeypatch.setattr(Path, "iterdir", denied)
    diagnostic = check_sorting_output(tmp_path, row, Path("manifest.csv")).diagnostics[0]
    assert diagnostic.outcome == "unknown"
    assert "available_sorted_collections" not in diagnostic.observed
    assert diagnostic.observed["error_type"] == "PermissionError"
    assert "absent" not in diagnostic.message
    assert "secret" not in json.dumps(diagnostic.to_dict())


def test_failed_discovery_keeps_coverage_and_structured_evidence(tmp_path):
    rows = [_row(i) for i in range(4)]
    checked = [check_sorting_output(None, row, Path("manifest.csv")) for row in rows]
    coverage = build_coverage(
        mouse_id="856493",
        manifest_csv=Path("manifest.csv"),
        judged=[(r, c.passed, c.reason, c.notes) for r, c in zip(rows, checked, strict=True)],
        unit_by_row={},
        skip_ephys=False,
        row_diagnostics={
            i: check_diagnostics(c, r, Path("manifest.csv")) for i, (r, c) in enumerate(zip(rows, checked, strict=True))
        },
    )
    coverage.write(tmp_path)
    with pytest.raises(CoverageError) as caught:
        _assert_coverage(coverage, allow_partial=False)
    report = discovery_report(tmp_path)
    assert report.facts["coverage"] == {"rows_requested": 4, "rows_viable": 0}
    assert len(report.diagnostics) == 4
    assert "Affected (4)" in report.render()
    assert caught.value.diagnostic_report["diagnostics"] == report.to_dict()["diagnostics"]


def test_annotation_checks_distinguish_absent_and_unsupported(tmp_path):
    row = _row()
    missing = _track_annotation_present(tmp_path, row)
    assert missing.diagnostics[0].outcome == "failed"
    from dataclasses import replace

    unsupported = _track_annotation_present(tmp_path, replace(row, annotation_format="csv"))
    assert unsupported.diagnostics[0].outcome == "unsupported"
    assert "JSON" in DiagnosticReport(unsupported.diagnostics).render()
