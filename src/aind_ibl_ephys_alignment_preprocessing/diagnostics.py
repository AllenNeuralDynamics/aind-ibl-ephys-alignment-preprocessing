"""Manifest checks and discovery reports using the conversion wire contract."""

from __future__ import annotations

import json
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from aind_diagnostics import Diagnostic, DiagnosticReport, Outcome, ReportedFailure
from aind_ephys_ibl_gui_conversion.coherence_policy import coherence_block_status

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


def coherence_request_diagnostic(plan: dict[str, Any], source: str) -> Diagnostic | None:
    """Explain an unavailable requested block role without guessing acquisition roles."""
    if source == "all":
        return None
    inputs = [item for item in plan.get("continuous_inputs", []) if item.get("selected")]
    roles = sorted({item.get("role", "unknown") for item in inputs})
    status = coherence_block_status(source, roles)
    if status == "available":
        return None
    if status == "omitted":
        return Diagnostic(
            code="preprocessing.surface_coherency_omitted",
            severity="warning",
            outcome="unsupported",
            message=(
                "Surface coherency is omitted because only main-recording data is available. "
                "Alignment and other QC can continue."
            ),
            expected="Surface coherency requires a selected surface recording; it is optional for alignment.",
            observed={"requested_block_source": source, "available_block_roles": roles},
            next_step=(
                "No change is needed for alignment. "
                "Supply a surface-finding recording if surface coherency is required."
            ),
            subject={"unit": plan.get("unit"), "collection": plan.get("scope", {}).get("collection")},
            evidence=tuple(
                dict(asset=item.get("asset"), path=item.get("path"), role=item.get("role")) for item in inputs
            ),
        )
    return Diagnostic(
        code="preprocessing.coherence_blocks_absent",
        message=f"Coherency is set to '{source}', but no eligible recording blocks are identified as {source}.",
        expected=f"At least one selected recording block identified as {source}.",
        observed={
            "requested_block_source": source,
            "available_block_roles": roles,
        },
        next_step=(
            "In the trigger's 'Coherency block source' setting (or --coherence-block-source), choose 'all' "
            "to use all eligible blocks, or 'main' to use the main recording. "
            "If surface-only coherency is intended, provide the surface_finding recording reference. "
            "Blocks with an unknown role are not automatically treated as surface recordings."
        ),
        subject={"unit": plan.get("unit"), "collection": plan.get("scope", {}).get("collection")},
        # Per-block paths stay in evidence so equivalent requests group across units.
        evidence=tuple(dict(asset=item.get("asset"), path=item.get("path"), role=item.get("role")) for item in inputs),
    )


def require_coherence_blocks(plan: dict[str, Any], source: str) -> None:
    """Reject unsupported requests before opening raw recordings or sorting analyzers."""
    diagnostic = coherence_request_diagnostic(plan, source)
    if diagnostic is not None and diagnostic.severity == "error":
        raise ReportedFailure(DiagnosticReport(diagnostics=(diagnostic,)).to_dict())


def annotation_failure(
    row: ManifestRow,
    code: str,
    message: str,
    observed: dict[str, Any],
    outcome: Outcome = "failed",
    *,
    annotation_path: str | None = None,
    next_step: str = "Check probe_file, histology_track_id and the annotation file's layers and access.",
) -> AnnotationCheck:
    """Explain the specific annotation expectation that could not be met."""
    diagnostic = Diagnostic(
        code="preprocessing." + code,
        message=message,
        expected="A readable JSON annotation layer containing probe-track points.",
        observed=observed,
        next_step=next_step,
        subject={"path": f"{row.probe_file}.json", "layer": row.histology_track_id, "column": "histology_track_id"},
        evidence=({"path": annotation_path or f"{row.probe_file}.json", "layer": row.histology_track_id},),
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
        d.updated(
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
    diagnostics: dict[str, Diagnostic] = {}
    facts: dict[str, Any] = {}
    coverage_file = root / "coverage.json"
    if coverage_file.is_file():
        coverage = json.loads(coverage_file.read_text())
        facts["coverage"] = {k: coverage[k] for k in ("rows_requested", "rows_viable")}
        for row in coverage.get("rows", []):
            for item in row.get("diagnostics", []):
                d = Diagnostic.model_validate(item)
                diagnostics[d.id] = d
    plan_file = root / "ephys_conversion_plan.json"
    if plan_file.is_file():
        plans = json.loads(plan_file.read_text())
        from collections import Counter

        facts["conversion_plans"] = dict(Counter(p["status"] for p in plans["units"].values()))
        for plan in plans["units"].values():
            for item in plan.get("diagnostics", []):
                d = Diagnostic.model_validate(item)
                diagnostics[d.id] = d
    return DiagnosticReport(diagnostics=tuple(diagnostics.values()), facts=facts)


def saved_discovery_report(root: Path) -> dict[str, Any] | None:
    """Load prior discovery evidence without masking the original failure."""
    try:
        report = discovery_report(root).to_dict()
        return report if report["diagnostics"] else None
    except (OSError, ValueError, KeyError, TypeError, RecursionError):
        return None


def plan_failure_reasons(plan: dict[str, Any]) -> list[str]:
    """Match extraction's exception for known missing sorting shanks."""
    reasons = [
        finding["code"] + (f" ({finding['reason']})" if finding.get("reason") else "")
        for finding in plan.get("findings", [])
        if finding["code"] != "main_shanks_without_sorting"
    ]
    if plan["status"] == "blocked" and not reasons:
        reasons.append("blocked conversion plan")
    return reasons


def require_discovery_plans(root: Path) -> None:
    """Stop a worker after discovery if its saved plans cannot execute."""
    plan_file = root / "ephys_conversion_plan.json"
    if not plan_file.exists():
        return  # Compatibility with library versions predating conversion plans.
    plans = json.loads(plan_file.read_text())
    blocked = [
        f"{name}: {', '.join(reasons)}"
        for name, plan in plans["units"].items()
        if (reasons := plan_failure_reasons(plan))
    ]
    if not blocked:
        return
    report = saved_discovery_report(root)
    if report is not None:
        raise ReportedFailure(report)
    details = []
    inventory_file = root / "ephys_inventory.json"
    if inventory_file.exists():
        inventory = json.loads(inventory_file.read_text())
        for finding in inventory.get("findings", []):
            if finding.get("code") in {
                "source_scan_incomplete",
                "source_unavailable",
            }:
                details.append(
                    f"Could not inspect input {finding.get('asset')} "
                    f"at {finding.get('path', '.')}: "
                    f"{finding.get('detail') or finding['code']}"
                )
    raise RuntimeError(
        "Discovery blocked conversion. "
        + "; ".join(details)
        + "; blocked collections: "
        + ", ".join(blocked)
        + ". Review input metadata and conversion decisions in ephys_inventory.json "
        "and ephys_conversion_plan.json in discovery results."
    )
