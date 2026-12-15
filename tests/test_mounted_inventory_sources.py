"""Mounted inputs retain recording associations without a launch descriptor table."""

import json
from types import SimpleNamespace

import pytest

from aind_ibl_ephys_alignment_preprocessing.ephys_inventory import _local_sources


def _asset(root, mount, marker, description):
    folder = root / mount
    (folder / marker).mkdir(parents=True)
    (folder / "data_description.json").write_text(json.dumps(description))
    return folder


def _row(pin, recording="original", surface=None):
    return SimpleNamespace(sorted_recording=pin, recording_id=recording, surface_finding=surface)


def test_many_mounted_recordings_keep_their_own_raw_sources(tmp_path):
    rows = []
    for number in range(40):
        name = f"recording-{number}"
        pin = f"sorting-{number}"
        _asset(tmp_path, name, "ecephys_compressed", {"name": name})
        _asset(tmp_path, pin, "spikesorted", {"source_data": [name]})
        rows.append(_row(pin, name))
    sources = _local_sources(SimpleNamespace(data_root=tmp_path), rows)
    by_key = {s["key"]: s for s in sources}
    assert len(sources) == 80
    for number in range(40):
        assert by_key[f"sorting-{number}"]["source_keys"] == [f"recording-{number}"]
        assert by_key[f"recording-{number}"]["local_mount"] == f"recording-{number}"
    assert all("uri" not in source for source in sources)


@pytest.mark.parametrize("field,value", [("source_data", ["original"]), ("input_data_name", "original")])
def test_renamed_captures_and_multiple_sortings_share_one_raw(tmp_path, field, value):
    _asset(tmp_path, "nested/corrected-raw", "ecephys_compressed", {"name": "original"})
    _asset(tmp_path, "second-raw", "ecephys_compressed", {"name": "unrelated"})
    _asset(tmp_path, "pin-a", "spikesorted", {field: value})
    _asset(tmp_path, "pin-b", "spikesorted", {field: value})
    sources = _local_sources(SimpleNamespace(data_root=tmp_path), [_row("pin-a"), _row("pin-b")])
    by_key = {s["key"]: s for s in sources}
    assert len(sources) == 3
    assert by_key["pin-a"]["source_keys"] == ["nested/corrected-raw"]
    assert by_key["pin-b"]["source_keys"] == ["nested/corrected-raw"]
    assert by_key["nested/corrected-raw"]["local_mount"] == "nested/corrected-raw"
    assert "second-raw" not in by_key


def test_surface_mount_is_deduplicated_when_it_is_also_a_raw_input(tmp_path):
    _asset(tmp_path, "nested/raw", "ecephys_compressed", {"name": "original"})
    _asset(tmp_path, "sort", "spikesorted", {"source_data": ["original"]})
    sources = _local_sources(SimpleNamespace(data_root=tmp_path), [_row("sort", surface="raw")])
    assert len(sources) == 2
    assert next(s for s in sources if s["role"] == "sorted")["source_keys"] == ["nested/raw"]


def test_missing_raw_remains_an_unavailable_source(tmp_path):
    _asset(tmp_path, "sort", "spikesorted", {"source_data": ["original"]})
    sources = _local_sources(SimpleNamespace(data_root=tmp_path), [_row("sort")])
    assert next(s for s in sources if s["role"] == "raw") == {"key": "original", "name": "original", "role": "raw"}


def test_ambiguous_raw_captures_do_not_select_one(tmp_path):
    _asset(tmp_path, "capture-a", "ecephys_compressed", {"name": "original"})
    _asset(tmp_path, "capture-b", "ecephys_compressed", {"name": "original"})
    _asset(tmp_path, "sort", "spikesorted", {"source_data": ["original"]})
    with pytest.raises(ValueError, match="ambiguous raw ecephys session"):
        _local_sources(SimpleNamespace(data_root=tmp_path), [_row("sort")])
