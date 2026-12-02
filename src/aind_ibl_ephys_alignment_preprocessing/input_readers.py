"""Explain JSON reader failures at the operation that knows the expected format."""

from __future__ import annotations

import json
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from aind_diagnostics import Diagnostic, DiagnosticError, DiagnosticReport, error_context


@contextmanager
def json_input(path: Path, *, role: str, asset: str | None = None) -> Iterator[None]:
    """Annotate a JSON read and explain decoding failures without copying source data.

    Use only around the read/parse call. Filesystem errors retain their original
    type, message, and native paths for the execution host to report.
    """
    with error_context(path=str(path), role=role, asset=asset):
        try:
            yield
        except (json.JSONDecodeError, UnicodeDecodeError) as error:
            observed: dict[str, Any] = {"exception_type": type(error).__name__}
            if isinstance(error, json.JSONDecodeError):
                observed.update(line=error.lineno, column=error.colno)
            else:
                observed["encoding"] = error.encoding
            diagnostic = Diagnostic(
                code="preprocessing.invalid_json",
                message=f"The {role} could not be decoded or parsed as JSON.",
                expected=f"Readable JSON for {role}.",
                observed=observed,
                subject={"path": str(path), "asset": asset},
                next_step=(
                    "Check the JSON format and text encoding at this source; restore or regenerate malformed metadata."
                ),
            )
            raise DiagnosticError(DiagnosticReport(diagnostics=(diagnostic,))) from error
