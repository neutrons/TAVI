"""Tests for each scan writing itself into, and reading itself back from, its own NeXus entry."""

import h5py
import numpy as np
import pytest

from tavi.library.data.algorithms.histogram import Histogram
from tavi.library.data.combine import CombineOps
from tavi.library.data.nexus_io import make_group
from tavi.library.data.normalization import Normalization
from tavi.library.data.scan import (
    UUID,
    HistogramData,
    ProcessedScan,
    Provenance,
    RawScan,
    ScanData,
    ScanMetadata,
    TaviMetadata,
)
from tavi.library.data.tavi_data import TaviData

COLUMNS = ["qh", "detector", "monitor"]
HISTOGRAM_COLUMNS = ["qh", "en", "detector", "monitor"]


def make_metadata() -> ScanMetadata:
    """Metadata shaped as the SPICE loader leaves it: mostly text, plus lists, numbers and a UB array."""
    data = {
        "scan": "3",
        "Sum of Counts": "1234",
        "def/x": "qh",
        "AngleMode": 0,
        "Energy": 14.7,
        "UBMatrix": np.arange(9, dtype=float),
        "errors": [],
        "others": ["a note"],
    }
    return ScanMetadata(data=data, categories={"ORNL Metadata": list(data)})


def make_raw_scan(uuid_val="scan-001", name="scan0001", qh=None, en=None, detector=None, metadata=None) -> RawScan:
    """A raw scan carrying an x, a second map axis, raw counts and a monitor."""
    qh = qh if qh is not None else [1.0, 1.4, 2.1]
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(
            data={
                "qh": qh,
                "en": en if en is not None else [0.0] * len(qh),
                "detector": detector if detector is not None else [10.0, 20.0, 30.0][: len(qh)],
                "monitor": [1000.0] * len(qh),
            }
        ),
        metadata=metadata if metadata is not None else ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "detector"),
            friendly_name=name,
            friendly_path="/IPTS-1",
            normalization=Normalization(column="time", value=10),
        ),
        prov=Provenance(raw_file=f"{name}.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_two_scans() -> tuple[TaviData, list[UUID]]:
    """Two raw scans over overlapping qh, so a rebin has something to merge."""
    first = make_raw_scan("scan-001", "scan0001", qh=[1.0, 2.0], en=[0.0, 1.0], detector=[10.0, 20.0])
    second = make_raw_scan("scan-002", "scan0002", qh=[1.02, 3.0], en=[0.0, 1.0], detector=[30.0, 40.0])
    return TaviData(raw_scans={first.uuid: first, second.uuid: second}), [first.uuid, second.uuid]


def make_processed_scan() -> ProcessedScan:
    """A 1D rebin of two raw scans."""
    tavi_data, uuids = make_two_scans()
    return CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", step=0.5).exec()


def make_histogram() -> HistogramData:
    """A 2D map of two raw scans, with empty (NaN) bins."""
    tavi_data, uuids = make_two_scans()
    return Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[3, 3]).exec()


@pytest.fixture
def entry():
    """An empty group in an in-memory file, as ``TaviData.save_nexus`` hands each scan."""
    with h5py.File("in-memory", "w", driver="core", backing_store=False, track_order=True) as root:
        yield make_group(root, "entry")


def assert_metadata_equal(restored: ScanMetadata, original: ScanMetadata) -> None:
    """Every field equal and of the same type, numpy arrays compared element-wise."""
    assert list(restored.data) == list(original.data)
    assert restored.categories == original.categories
    for key, value in original.data.items():
        if isinstance(value, np.ndarray):
            np.testing.assert_array_equal(restored.data[key], value)
        else:
            assert restored.data[key] == value
            assert type(restored.data[key]) is type(value)


# --- the parts of a scan ---------------------------------------------------------------


def test_scan_data_round_trips_in_column_order(entry):
    data = ScanData(data={"zeta": [1.0, 2.0], "Pt.": [1.0, 2.0], "alpha": [3.0, 4.0]})

    data.to_nexus(entry)

    assert entry.attrs["NX_class"] == "NXdata"
    restored = ScanData.from_nexus(entry)
    assert restored == data
    assert list(restored.data) == ["zeta", "Pt.", "alpha"]


def test_scan_metadata_round_trips_each_value_as_its_type(entry):
    metadata = make_metadata()

    metadata.to_nexus(entry)

    assert entry.attrs["NX_class"] == "NXcollection"
    assert_metadata_equal(ScanMetadata.from_nexus(entry), metadata)


# --- whole scans -----------------------------------------------------------------------


def test_raw_scan_round_trips(entry):
    scan = make_raw_scan(metadata=make_metadata())

    scan.to_nexus(entry)

    restored = RawScan.from_nexus(entry)
    assert restored.uuid == scan.uuid
    assert restored.data == scan.data
    assert restored.tavimeta == scan.tavimeta
    assert restored.prov == scan.prov
    assert_metadata_equal(restored.metadata, scan.metadata)


def test_raw_scan_is_plottable_by_a_nexus_viewer(entry):
    make_raw_scan().to_nexus(entry)

    assert entry.attrs["NX_class"] == "NXentry"
    assert entry.attrs["default"] == "data"
    assert entry["title"].asstr()[()] == "scan0001"
    assert entry["data"].attrs["NX_class"] == "NXdata"
    assert entry["data"].attrs["signal"] == "detector"
    assert entry["data"].attrs["axes"] == "qh"


def test_signal_and_axes_are_left_out_when_the_scan_lacks_those_columns(entry):
    scan = make_raw_scan()
    scan.tavimeta.default_axis = ("missing_x", "missing_y")

    scan.to_nexus(entry)

    assert "signal" not in entry["data"].attrs
    assert "axes" not in entry["data"].attrs


def test_processed_scan_round_trips_with_its_recipe(entry):
    scan = make_processed_scan()

    scan.to_nexus(entry)

    restored = ProcessedScan.from_nexus(entry)
    assert type(restored) is ProcessedScan
    assert restored.recipe == scan.recipe
    assert restored.data == scan.data
    assert restored.tavimeta == scan.tavimeta
    assert entry.attrs["dimension"] == "1d"


def test_histogram_round_trips_its_map(entry):
    histogram = make_histogram()

    histogram.to_nexus(entry)

    restored = HistogramData.from_nexus(entry)
    assert type(restored) is HistogramData
    assert restored.recipe == histogram.recipe
    assert restored.intensity_name == histogram.intensity_name
    assert restored.data == histogram.data
    for field in ("x_edges", "y_edges", "x_centers", "y_centers", "intensity", "error", "counts", "norm_sums"):
        np.testing.assert_array_equal(getattr(restored, field), getattr(histogram, field))
    assert restored.counts.dtype.kind == "i"
    assert np.isnan(histogram.intensity).any()


def test_histogram_map_is_the_entrys_default_nxdata(entry):
    histogram = make_histogram()

    histogram.to_nexus(entry)

    nxdata = entry["histogram"]
    assert entry.attrs["default"] == "histogram"
    assert entry.attrs["dimension"] == "2d"
    assert nxdata.attrs["NX_class"] == "NXdata"
    assert nxdata.attrs["signal"] == "intensity"
    assert list(nxdata.attrs["axes"]) == ["x_centers", "y_centers"]
    assert nxdata["intensity"].shape == histogram.intensity.shape
    assert nxdata["x_centers"].attrs["long_name"] == histogram.tavimeta.default_axis[0]


def test_a_processed_scan_refuses_a_histogram_entry(entry):
    make_histogram().to_nexus(entry)

    # the recipe says 2d: read as a 1D scan it is refused rather than loaded with its map dropped.
    with pytest.raises(ValueError):
        ProcessedScan.from_nexus(entry)
