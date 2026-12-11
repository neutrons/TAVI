"""Tests for ReadOnlyTaviData."""

import pytest

from tavi.library.data.plot import Plot, PlotSeries
from tavi.library.data.readonly_tavi_data import ReadOnlyTaviData, as_read_only
from tavi.library.data.scan import UUID, Provenance, RawScan, ScanData, ScanMetadata, TaviMetadata
from tavi.library.data.tavi_data import TaviData
from tavi.meta.exception.nonrecoverable.read_only_error import ReadOnlyError


def make_raw_scan(uuid_val="scan-001") -> RawScan:
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0], "en": [2.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(default_axis=("qh", "en"), friendly_name="test_scan", friendly_path="/exp1"),
        prov=Provenance(raw_file="scan.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_plot(uuid_val="plot-001", source_uuid="scan-001") -> Plot:
    series = PlotSeries(
        source_scan_uuid=UUID(value=source_uuid),
        scan_name="test_scan",
        normalized_by=None,
        x_name="qh",
        y_name="en",
        error_name="error",
    )
    return Plot(uuid=UUID(value=uuid_val), series=[series])


def make_wrapper() -> tuple[TaviData, ReadOnlyTaviData, RawScan, Plot]:
    scan = make_raw_scan()
    plot = make_plot()
    data = TaviData(raw_scans={scan.uuid: scan}, plots={plot.uuid: plot})
    return data, ReadOnlyTaviData(data), scan, plot


def test_fetch_by_uuid_returns_an_equal_deep_copy():
    _, wrapper, scan, plot = make_wrapper()

    copy = wrapper.fetch_by_uuid(scan.uuid)

    assert copy == scan
    assert copy is not scan
    assert copy.data is not scan.data
    assert wrapper.fetch_by_uuid(plot.uuid) == plot


def test_mutating_a_fetched_item_leaves_the_owner_untouched():
    data, wrapper, scan, _ = make_wrapper()

    fetched = wrapper.fetch_by_uuid(scan.uuid)
    fetched.data.data["qh"].append(99.0)
    fetched.tavimeta.friendly_name = "changed"

    assert data.raw_scans[scan.uuid].data.data["qh"] == [1.0]
    assert data.raw_scans[scan.uuid].tavimeta.friendly_name == "test_scan"


def test_wrapper_sees_scans_the_owner_adds_later():
    data, wrapper, _, _ = make_wrapper()
    late = make_raw_scan("scan-002")

    data.raw_scans[late.uuid] = late

    assert wrapper.fetch_by_uuid(late.uuid) == late


@pytest.mark.parametrize("name", ["raw_scans", "processed_scans", "plots", "fits", "filters", "all_scans", "purge"])
def test_wrapper_exposes_no_stores_or_bulk_queries(name):
    _, wrapper, _, _ = make_wrapper()

    with pytest.raises(ReadOnlyError, match=name):
        getattr(wrapper, name)


def test_wrapper_refuses_assignment_and_deletion():
    _, wrapper, _, _ = make_wrapper()

    with pytest.raises(ReadOnlyError):
        wrapper.raw_scans = {}
    with pytest.raises(ReadOnlyError):
        wrapper.new_member = 1
    with pytest.raises(ReadOnlyError):
        del wrapper.fetch_by_uuid


def test_as_read_only_wraps_a_tavi_data():
    data, _, scan, _ = make_wrapper()

    wrapper = as_read_only(data)

    assert isinstance(wrapper, ReadOnlyTaviData)
    assert wrapper.fetch_by_uuid(scan.uuid) == scan


def test_wrapper_refuses_purge_and_unknown_attributes():
    _, wrapper, _, _ = make_wrapper()

    with pytest.raises(ReadOnlyError, match="purge"):
        wrapper.purge([UUID(value="scan-001")])
    with pytest.raises(ReadOnlyError):
        wrapper.data  # noqa: B018
    with pytest.raises(ReadOnlyError):
        wrapper.__dict__  # noqa: B018


def test_fetch_by_uuid_raises_key_error_for_unknown_uuid():
    _, wrapper, _, _ = make_wrapper()

    with pytest.raises(KeyError):
        wrapper.fetch_by_uuid(UUID(value="missing"))


def test_wrapper_only_wraps_tavi_data():
    with pytest.raises(TypeError):
        ReadOnlyTaviData({"raw_scans": {}})


def test_wrapper_refuses_reading_its_private_state():
    _, wrapper, _, _ = make_wrapper()

    for name in ("_data", "_ReadOnlyTaviData__data"):
        with pytest.raises(ReadOnlyError):
            getattr(wrapper, name)


def test_as_read_only_passes_an_existing_wrapper_through():
    _, wrapper, _, _ = make_wrapper()
    assert as_read_only(wrapper) is wrapper


def test_hasattr_and_getattr_with_a_default_answer_for_a_refused_name():
    _, wrapper, _, _ = make_wrapper()

    assert not hasattr(wrapper, "raw_scans")
    assert getattr(wrapper, "purge", None) is None


def test_repr_counts_every_store():
    _, wrapper, _, _ = make_wrapper()

    assert repr(wrapper) == "ReadOnlyTaviData(raw_scans=1, processed_scans=0, plots=1, fits=0, filters=0)"
