"""Manifest checks and discovery reports using the conversion wire contract."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

from aind_ephys_ibl_gui_conversion.diagnostics import Diagnostic, DiagnosticReport, Outcome

from aind_ibl_ephys_alignment_preprocessing.types import ManifestRow


@dataclass(frozen=True)
class CheckResult:
    """Retain a verdict's evidence while supporting legacy tuple unpacking."""

    passed: bool
    reason: str | None = None
    notes: list[str] = field(default_factory=list)
    diagnostics: tuple[Diagnostic, ...] = ()

    def __iter__(self) -> Iterator[Any]:
        """Preserve the private viability helper's three-value calling form."""
        yield self.passed
        yield self.reason
        yield self.notes


class AnnotationCheck(CheckResult):
    """Preserve the annotation helper's legacy two-value unpacking form."""

    def __iter__(self) -> Iterator[Any]:
        """Expose the historical pair while retaining structured diagnoses."""
        yield self.passed
        yield self.reason


def annotation_failure(
    row: ManifestRow, code: str, message: str, observed: dict[str, Any], outcome: Outcome = "failed"
) -> AnnotationCheck:
    """Explain the specific annotation expectation that could not be met."""
    diagnostic = Diagnostic(
        code="preprocessing." + code,
        message=message,
        expected="A readable JSON annotation layer containing probe-track points.",
        observed=observed,
        next_step="Check probe_file, histology_track_id and the annotation file's layers and access.",
        subject=dict(path=f"{row.probe_file}.json", layer=row.histology_track_id, column="histology_track_id"),
        evidence=(dict(path=f"{row.probe_file}.json", layer=row.histology_track_id),),
        outcome=outcome,
    )
    return AnnotationCheck(False, message, diagnostics=(diagnostic,))


def row_subject(row: ManifestRow, manifest: Path | None = None) -> dict[str, Any]:
    """Point to the authorable manifest column and physical CSV line."""
    return dict(
        recording=row.recording_id,
        collection=row.ephys_collection,
        asset=str(row.sorted_recording),
        path=str(manifest) if manifest else None,
        row=row.row_index + 2 if row.row_index is not None else None,
        column="ephys_collection",
    )


def check_diagnostics(result: object, row: ManifestRow, manifest: Path) -> list[dict[str, Any]]:
    """Locate modern diagnoses while accepting legacy viability call results."""
    if not isinstance(result, CheckResult):
        return []
    return [
        replace(
            d,
            subject={**d.subject, **row_subject(row, manifest), "column": d.subject.get("column", "ephys_collection")},
        ).to_dict()
        for d in result.diagnostics
    ]


def check_sorting_output(folder: Path | None, row: ManifestRow, manifest: Path) -> CheckResult:
    """Inspect exact collection names; distinguish absence from failed access."""
    from aind_ibl_ephys_alignment_preprocessing.ephys import _normalize_collection, analyzer_collection

    subject = row_subject(row, manifest)
    code = "sorting_output_absent"
    outcome: Outcome = "failed"
    message = "The requested collection has no spike-sorting output in the inspected asset."
    observed: dict[str, Any] = {}
    try:
        if folder is None:
            code, outcome = "sorted_asset_unavailable", "unknown"
            message = "The selected sorting asset could not be located."
        else:
            directory = folder / "postprocessed"
            available = sorted(
                {
                    collection
                    for p in directory.iterdir()
                    if p.is_dir() and (collection := analyzer_collection(p.name)) is not None
                }
            )
            if _normalize_collection(str(row.ephys_collection)) in available:
                return CheckResult(True)
            observed["available_sorted_collections"] = available
    except FileNotFoundError:
        observed["missing_directory"] = "postprocessed"
    except OSError as exc:
        code, outcome = "sorting_inspection_failed", "unknown"
        message = "The sorting outputs could not be inspected."
        observed["error_type"] = type(exc).__name__
    diagnostic = Diagnostic(
        code="preprocessing." + code,
        message=message,
        expected="Readable spike-sorting output matching this row's ephys_collection.",
        observed=observed,
        next_step=(
            "Check that the selected asset is mounted and readable by the worker."
            if outcome == "unknown"
            else "Verify ephys_collection against the available streams and intended histology tracks; "
            "inspect upstream sorting if the requested stream is correct."
        ),
        subject=subject,
        evidence=(dict(asset=str(row.sorted_recording), path="postprocessed"),),
        outcome=outcome,
    )
    return CheckResult(False, "no spike-sorting output: " + message, diagnostics=(diagnostic,))


def discovery_report(root: Path) -> DiagnosticReport:
    """Collect saved library diagnoses and progress even when discovery failed."""
    import json

    diagnostics: dict[str, Diagnostic] = {}
    facts = {}
    coverage_file = root / "coverage.json"
    if coverage_file.is_file():
        coverage = json.loads(coverage_file.read_text())
        facts["coverage"] = {k: coverage[k] for k in ("rows_requested", "rows_viable")}
        for row in coverage.get("rows", []):
            for item in row.get("diagnostics", []):
                d = Diagnostic(**{k: v for k, v in item.items() if k != "id"})
                diagnostics[d.id] = d
    plan_file = root / "ephys_conversion_plan.json"
    if plan_file.is_file():
        plans = json.loads(plan_file.read_text())
        from collections import Counter

        facts["conversion_plans"] = dict(Counter(p["status"] for p in plans["units"].values()))
        for plan in plans["units"].values():
            for item in plan.get("diagnostics", []):
                d = Diagnostic(**{k: v for k, v in item.items() if k != "id"})
                diagnostics[d.id] = d
    return DiagnosticReport(tuple(diagnostics.values()), facts=facts)
