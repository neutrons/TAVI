"""Tests for ReadOnlyTaviData."""

import pytest

from tavi.library.data.plot import Plot, PlotSeries
from tavi.library.data.readonly_tavi_data import ReadOnlyBucket, ReadOnlyError, ReadOnlyTaviData, as_read_only
from tavi.library.data.scan import UUID, Provenance, RawScan, ScanData, ScanMetadata, TaviMetadata
from tavi.library.data.tavi_data import TaviData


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


def make_view() -> tuple[TaviData, ReadOnlyTaviData, RawScan, Plot]:
    scan = make_raw_scan()
    plot = make_plot()
    data = TaviData(raw_scans={scan.uuid: scan}, plots={plot.uuid: plot})
    return data, ReadOnlyTaviData(data), scan, plot


def test_bucket_item_is_an_equal_deep_copy():
    _, view, scan, _ = make_view()

    copy = view.raw_scans[scan.uuid]

    assert copy == scan
    assert copy is not scan
    assert copy.data is not scan.data


def test_mutating_a_returned_item_leaves_the_owner_untouched():
    data, view, scan, _ = make_view()

    view.raw_scans[scan.uuid].data.data["qh"].append(99.0)
    view.fetch_by_uuid(scan.uuid).tavimeta.friendly_name = "changed"

    assert data.raw_scans[scan.uuid].data.data["qh"] == [1.0]
    assert data.raw_scans[scan.uuid].tavimeta.friendly_name == "test_scan"


def test_values_and_items_are_deep_copies():
    _, view, scan, _ = make_view()

    (key, value), *_ = view.raw_scans.items()

    assert value == scan and value is not scan
    assert key == scan.uuid and key is not scan.uuid
    assert next(iter(view.raw_scans.values())) is not scan


def test_bucket_refuses_item_assignment_and_deletion():
    _, view, scan, _ = make_view()

    with pytest.raises(TypeError):
        view.raw_scans[scan.uuid] = make_raw_scan()
    with pytest.raises(TypeError):
        del view.raw_scans[scan.uuid]


def test_bucket_has_no_dict_mutators():
    _, view, _, _ = make_view()

    for name in ("pop", "update", "clear", "setdefault", "popitem"):
        assert not hasattr(view.raw_scans, name)


def test_bucket_refuses_attribute_assignment():
    _, view, _, _ = make_view()

    with pytest.raises(ReadOnlyError):
        view.raw_scans.anything = {}


def test_view_refuses_overwriting_a_store():
    _, view, _, _ = make_view()

    with pytest.raises(AttributeError):
        view.raw_scans = {}
    with pytest.raises(ReadOnlyError):
        view.new_member = 1
    with pytest.raises(ReadOnlyError):
        del view.plots


def test_view_refuses_purge_and_unknown_attributes():
    _, view, _, _ = make_view()

    with pytest.raises(ReadOnlyError, match="purge"):
        view.purge([UUID(value="scan-001")])
    with pytest.raises(ReadOnlyError):
        view.data  # noqa: B018
    with pytest.raises(ReadOnlyError):
        view.__dict__  # noqa: B018


def test_view_tracks_owner_changes():
    data, view, _, _ = make_view()
    bucket = view.raw_scans
    late = make_raw_scan("scan-002")

    data.raw_scans[late.uuid] = late

    assert late.uuid in bucket
    assert len(bucket) == 2
    assert bucket[late.uuid] == late


def test_view_tracks_owner_rebinding_a_store():
    data, view, scan, _ = make_view()
    bucket = view.raw_scans

    data.raw_scans = {}

    assert scan.uuid not in bucket
    assert len(bucket) == 0


def test_all_scans_merges_raw_and_processed():
    _, view, scan, plot = make_view()

    scans = view.all_scans()

    assert isinstance(scans, ReadOnlyBucket)
    assert scan.uuid in scans
    assert plot.uuid not in scans


def test_fetch_by_uuid_raises_key_error_for_unknown_uuid():
    _, view, _, _ = make_view()

    with pytest.raises(KeyError):
        view.fetch_by_uuid(UUID(value="missing"))


def test_filter_raw_scans_returns_uuids():
    _, view, scan, _ = make_view()

    assert view.filter_raw_scans([]) == [scan.uuid]


def test_snapshot_is_detached():
    data, view, scan, _ = make_view()

    snapshot = view.snapshot()
    snapshot.raw_scans.clear()

    assert scan.uuid in data.raw_scans


def test_view_only_wraps_tavi_data():
    with pytest.raises(TypeError):
        ReadOnlyTaviData({"raw_scans": {}})


def test_view_refuses_reading_its_private_state():
    _, view, _, _ = make_view()

    for name in ("_data", "_ReadOnlyTaviData__data"):
        with pytest.raises(ReadOnlyError):
            getattr(view, name)


def test_bucket_refuses_reading_its_private_state():
    _, view, _, _ = make_view()

    for name in ("_resolve", "_name"):
        with pytest.raises(ReadOnlyError):
            getattr(view.raw_scans, name)


def test_as_read_only_wraps_a_tavi_data():
    data, _, scan, _ = make_view()
    view = as_read_only(data)
    assert isinstance(view, ReadOnlyTaviData)
    assert view.raw_scans[scan.uuid] == scan


def test_as_read_only_passes_an_existing_view_through():
    _, view, _, _ = make_view()
    assert as_read_only(view) is view
