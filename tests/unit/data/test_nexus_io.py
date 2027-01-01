"""Tests for the helpers every model shares to write itself into, and read itself from, a NeXus group."""

import math

import h5py
import numpy as np
import pytest

from tavi.library.data.nexus_io import (
    ENCODING_ATTR,
    escape_name,
    make_group,
    read_columns,
    read_json,
    read_value,
    unescape_name,
    write_columns,
    write_json,
    write_value,
)


def make_file() -> h5py.File:
    """An HDF5 file held in memory only, ordered as a project file is."""
    return h5py.File("in-memory", "w", driver="core", backing_store=False, track_order=True)


@pytest.mark.parametrize("name", ["plain", "Pt.", "Sum of Counts", "a/b", "50%", "%2F", ".", "..", ""])
def test_escaped_names_are_legal_and_reverse(name):
    with make_file() as root:
        escaped = escape_name(name)
        root.create_dataset(escaped, data=1.0)

        assert unescape_name(escaped) == name
        assert list(root) == [escaped]


def test_names_needing_no_escape_are_kept_as_is():
    assert escape_name("Sum of Counts") == "Sum of Counts"


@pytest.mark.parametrize(
    "value",
    ["text", "héllo", "", True, False, 3, -(2**40), 2.5, ["a", "b"], [], {"k": [1, 2]}, None, 2**70],
)
def test_values_read_back_as_written_and_as_their_type(value):
    with make_file() as root:
        write_value(root, "v", value)

        restored = read_value(root["v"])

    assert restored == value
    assert type(restored) is type(value)


def test_scalars_are_stored_natively_and_the_rest_as_marked_json():
    with make_file() as root:
        write_value(root, "number", 2.5)
        write_value(root, "list", ["a"])

        assert root["number"].dtype.kind == "f"
        assert ENCODING_ATTR not in root["number"].attrs
        assert root["list"].attrs[ENCODING_ATTR] == "json"


def test_a_numeric_array_is_stored_natively_and_reads_back_as_one():
    ub_matrix = np.arange(9, dtype=float)
    with make_file() as root:
        write_value(root, "UBMatrix", ub_matrix)

        assert root["UBMatrix"].shape == (9,)
        np.testing.assert_array_equal(read_value(root["UBMatrix"]), ub_matrix)


def test_numpy_values_nested_in_a_list_are_saved_as_their_python_values():
    with make_file() as root:
        write_value(root, "v", [np.float64(1.5), np.array([1, 2])])

        assert read_value(root["v"]) == [1.5, [1, 2]]


def test_json_keeps_nan():
    with make_file() as root:
        write_json(root, "v", {"chi": math.nan})

        assert math.isnan(read_json(root, "v")["chi"])


def test_columns_keep_their_order_and_awkward_names():
    columns = {"zeta": [1.0, 2.0], "Pt.": [1.0, 2.0], "a/b": [3.0, 4.0], "alpha": []}
    with make_file() as root:
        write_columns(root, columns)

        restored = read_columns(root)

    assert restored == columns
    assert list(restored) == list(columns)


def test_make_group_sets_attrs_and_tracks_order():
    with make_file() as root:
        parent = make_group(root, "entry", NX_class="NXentry", tavi_store="raw_scans")
        for name in ("c", "a", "b"):
            make_group(parent, name)

        assert parent.attrs["NX_class"] == "NXentry"
        assert parent.attrs["tavi_store"] == "raw_scans"
        assert "NX_class" not in parent["a"].attrs
        assert list(parent) == ["c", "a", "b"]
