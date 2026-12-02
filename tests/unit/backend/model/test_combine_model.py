"""Tests for tavi.backend.model.combine_model."""

import pytest

from tavi.backend.model.combine_model import CombineModel
from tavi.library.data.combine_recipe import HistogramSettings, ToleranceSettings
from tavi.library.data.combine_request import CombineRequest
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.model_response import ResponseCode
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
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.exception_event import ReportErrorEvent
from tavi.meta.event.type.presenter_event import SaveProcessedScanEvent


def make_raw_scan(uuid_val="scan-001", name="scan0001", x_vals=None, y_vals=None, monitor=None) -> RawScan:
    if x_vals is None:
        x_vals = [1.0, 2.0, 3.0]
    if y_vals is None:
        y_vals = [10.0, 20.0, 30.0]
    if monitor is None:
        monitor = [1.0] * len(x_vals)
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": x_vals, "detector": y_vals, "monitor": monitor}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "detector"),
            normalization=Normalization(column="monitor", value=1.0),
            friendly_name=name,
            friendly_path="/exp",
        ),
        prov=Provenance(raw_file=f"{name}.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_tavi_data(*scans: RawScan) -> TaviData:
    return TaviData(raw_scans={scan.uuid: scan for scan in scans})


def make_request(*scans: RawScan, **overrides) -> CombineRequest:
    defaults = dict(
        source_scan_uuids=[scan.uuid for scan in scans],
        x_axis="qh",
        y_axis="detector",
    )
    defaults.update(overrides)
    return CombineRequest(**defaults)


@pytest.fixture
def saved():
    received = []
    EventBroker().register(SaveProcessedScanEvent, received.append)
    return received


@pytest.fixture
def errors():
    received = []
    EventBroker().register(ReportErrorEvent, received.append)
    return received


# ---------------------------------------------------------------------------
# append (no rebin)
# ---------------------------------------------------------------------------


def test_append_registers_the_result_in_processed_scans(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    CombineModel(tavi_data).combine(make_request(scan))

    assert len(saved) == 1


def make_map_scan(uuid_val, qh, en) -> RawScan:
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": qh, "en": en, "detector": [4.0] * len(qh), "monitor": [1.0] * len(qh)}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(default_axis=("en", "detector"), friendly_name=uuid_val, friendly_path="/exp"),
        prov=Provenance(raw_file=f"{uuid_val}.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def edges_of(*scans, column="qh", start="", stop="", step=""):
    return CombineModel(make_tavi_data(*scans))._histogram_edges(
        [scan.uuid for scan in scans], column, "X", start, stop, step
    )


def test_blank_step_gives_one_bin_per_measured_position():
    """Readback jitter stays one position, and each outer bin is centred on its position."""
    first = make_map_scan("scan-001", [1.6499, 1.65], [0.0, 1.0])
    second = make_map_scan("scan-002", [1.7999, 1.8001], [0.0, 1.0])

    edges = edges_of(first, second)

    assert edges == pytest.approx([1.57495, 1.72495, 1.87505])


def test_blank_step_gives_unevenly_spaced_positions_a_bin_each():
    scan = make_map_scan("scan-001", [1.0, 2.0, 4.0], [0.0, 0.0, 0.0])

    edges = edges_of(scan)

    assert edges == pytest.approx([0.5, 1.5, 3.0, 5.0])


def test_blank_step_with_one_position_gives_a_unit_wide_bin():
    scan = make_map_scan("scan-001", [2.0, 2.001], [0.0, 1.0])

    assert edges_of(scan) == pytest.approx([1.5005, 2.5005])


def test_blank_step_takes_typed_start_and_stop_as_outer_edges():
    scan = make_map_scan("scan-001", [1.0, 2.0, 3.0], [0.0, 0.0, 0.0])

    assert edges_of(scan, start="0.8", stop="2.2") == pytest.approx([0.8, 1.5, 2.2])


def test_blank_step_reports_a_range_holding_no_values():
    scan = make_map_scan("scan-001", [1.0, 2.0], [0.0, 0.0])

    with pytest.raises(ValueError, match="hold none"):
        edges_of(scan, start="1.2", stop="1.8")


def test_blank_step_on_one_axis_keeps_the_typed_step_on_the_other(saved: list[SaveProcessedScanEvent]):
    first = make_map_scan("scan-001", [1.6499, 1.65], [0.0, 1.0])
    second = make_map_scan("scan-002", [1.7999, 1.8001], [0.0, 1.0])
    tavi_data = make_tavi_data(first, second)

    CombineModel(tavi_data).combine(
        make_request(
            first,
            second,
            x_axis="qh",
            y_axis="en",
            z_axis="detector",
            normalization=Normalization(column="monitor"),
            rebin_mode=RebinMode.HISTOGRAM,
            x_step="",
            y_step="1",
        )
    )

    stored = saved[0].processed_scan
    assert stored.x_centers == pytest.approx([1.6499, 1.8], abs=1e-4)
    assert stored.y_edges == pytest.approx([-0.5, 0.5, 1.5])


def test_histogram_registers_the_map_in_processed_scans(saved: list[SaveProcessedScanEvent]):
    first = make_map_scan("scan-001", [1.0, 1.0], [0.0, 1.0])
    second = make_map_scan("scan-002", [2.0, 2.0], [0.0, 1.0])
    tavi_data = make_tavi_data(first, second)

    response = CombineModel(tavi_data).combine(
        make_request(
            first,
            second,
            x_axis="qh",
            y_axis="en",
            z_axis="detector",
            normalization=Normalization(column="monitor"),
            rebin_mode=RebinMode.HISTOGRAM,
            x_step="1",
            y_step="1",
        )
    )

    assert response.code is ResponseCode.OK
    stored = saved[0].processed_scan
    assert isinstance(stored, HistogramData)
    assert stored.intensity.shape == (2, 2)
    assert [e.processed_scan.uuid for e in saved] == [stored.uuid]


def test_histogram_records_the_edges_the_panel_grid_resolved_to(saved: list[SaveProcessedScanEvent]):
    """Blank Start/Stop are read off the data; the recipe keeps the edges that produced, not the blanks."""
    first = make_map_scan("scan-001", [1.0, 1.0], [0.0, 1.0])
    second = make_map_scan("scan-002", [2.0, 2.0], [0.0, 1.0])

    CombineModel(make_tavi_data(first, second)).combine(
        make_request(
            first,
            second,
            x_axis="qh",
            y_axis="en",
            z_axis="detector",
            normalization=Normalization(column="monitor", value=100),
            rebin_mode=RebinMode.HISTOGRAM,
            x_step="1",
            y_step="1",
        )
    )

    recipe = saved[0].processed_scan.recipe
    assert recipe.source_scan_uuids == [first.uuid, second.uuid]
    assert recipe.columns == ["qh", "en", "detector", "monitor"]
    assert recipe.settings == HistogramSettings(
        x_edges=[0.5, 1.5, 2.5], y_edges=[-0.5, 0.5, 1.5], normalization=Normalization(column="monitor", value=100)
    )


def test_tolerance_rebin_records_the_request_it_ran(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()

    CombineModel(make_tavi_data(scan)).combine(
        make_request(
            scan,
            normalization=Normalization(column=" monitor ", value=10),
            rebin_mode=RebinMode.TOLERANCE,
            tolerance="0.1",
            step="5",
        )
    )

    recipe = saved[0].processed_scan.recipe
    assert recipe.columns == ["qh", "detector", "monitor"]
    assert recipe.settings == ToleranceSettings(tol=0.1, normalization=Normalization(column="monitor", value=10))


def test_rebin_without_a_normalization_is_reported():
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(
        make_request(scan, rebin_mode=RebinMode.TOLERANCE, tolerance="0.1")
    )

    assert response.code is ResponseCode.ERROR
    assert "normalization column" in response.message


def test_append_returns_ok():
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(make_request(scan))

    assert response.code is ResponseCode.OK


def test_append_lays_two_scans_end_to_end(saved: list[SaveProcessedScanEvent]):
    first = make_raw_scan(uuid_val="a", name="scan0001", x_vals=[1.0, 2.0], y_vals=[1.0, 2.0])
    second = make_raw_scan(uuid_val="b", name="scan0002", x_vals=[3.0, 4.0], y_vals=[3.0, 4.0])
    tavi_data = make_tavi_data(first, second)

    CombineModel(tavi_data).combine(make_request(first, second))

    combined = saved[0].processed_scan
    assert combined.data.data["qh"] == [1.0, 2.0, 3.0, 4.0]


def test_append_carries_only_the_named_columns(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    CombineModel(tavi_data).combine(make_request(scan))

    combined = saved[0].processed_scan
    assert list(combined.data.data) == ["qh", "detector"]


def test_append_result_is_a_processed_scan(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    CombineModel(tavi_data).combine(make_request(scan))

    assert isinstance(saved[0].processed_scan, ProcessedScan)


def test_append_publishes_add_processed_scan(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    CombineModel(tavi_data).combine(make_request(scan))

    combined = saved[0].processed_scan
    assert [e.processed_scan.uuid for e in saved] == [combined.uuid]


def test_add_processed_scan_carries_the_combined_name(saved: list[SaveProcessedScanEvent]):
    first = make_raw_scan(uuid_val="a", name="scan0001")
    second = make_raw_scan(uuid_val="b", name="scan0002")

    CombineModel(make_tavi_data(first, second)).combine(make_request(first, second))

    assert saved[0].processed_scan.tavimeta.friendly_name == "scan0001+scan0002"


# ---------------------------------------------------------------------------
# tolerance rebin
# ---------------------------------------------------------------------------


def test_tolerance_rebin_merges_points_within_the_tolerance(saved: list[SaveProcessedScanEvent]):
    first = make_raw_scan(uuid_val="a", x_vals=[1.0, 2.0], y_vals=[10.0, 20.0])
    second = make_raw_scan(uuid_val="b", x_vals=[1.0, 2.0], y_vals=[10.0, 20.0])
    tavi_data = make_tavi_data(first, second)

    response = CombineModel(tavi_data).combine(
        make_request(
            first,
            second,
            normalization=Normalization(column="monitor"),
            rebin_mode=RebinMode.TOLERANCE,
            tolerance="0.1",
        )
    )

    combined = saved[0].processed_scan
    assert response.code is ResponseCode.OK
    assert combined.data.data["qh"] == [1.0, 2.0]


def test_tolerance_rebin_adds_the_normalization_column_to_the_carried_ones(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    CombineModel(tavi_data).combine(
        make_request(
            scan, normalization=Normalization(column="monitor"), rebin_mode=RebinMode.TOLERANCE, tolerance="0.1"
        )
    )

    combined = saved[0].processed_scan
    assert "monitor" in combined.data.data


def test_tolerance_rebin_ignores_a_step_left_in_the_other_tab():
    """The visible tab is the whole request; CombineOps refuses a tolerance and a step together."""
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    response = CombineModel(tavi_data).combine(
        make_request(
            scan,
            normalization=Normalization(column="monitor"),
            rebin_mode=RebinMode.TOLERANCE,
            tolerance="0.1",
            step="0.02",
            start="0",
            finish="2",
        )
    )

    assert response.code is ResponseCode.OK


# ---------------------------------------------------------------------------
# equal-step rebin
# ---------------------------------------------------------------------------


def test_equal_step_rebin_bins_onto_the_requested_grid(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan(x_vals=[0.1, 0.2, 1.1], y_vals=[10.0, 20.0, 30.0])
    tavi_data = make_tavi_data(scan)

    response = CombineModel(tavi_data).combine(
        make_request(
            scan,
            normalization=Normalization(column="monitor"),
            rebin_mode=RebinMode.EQUAL_STEP,
            step="1",
            start="0",
            finish="2",
        )
    )

    combined = saved[0].processed_scan
    assert response.code is ResponseCode.OK
    assert len(combined.data.data["qh"]) == 2


def test_equal_step_rebin_reads_the_grid_off_the_data_when_the_edges_are_blank(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan(x_vals=[0.1, 0.2, 1.1], y_vals=[10.0, 20.0, 30.0])
    tavi_data = make_tavi_data(scan)

    response = CombineModel(tavi_data).combine(
        make_request(scan, normalization=Normalization(column="monitor"), rebin_mode=RebinMode.EQUAL_STEP, step="1")
    )

    assert response.code is ResponseCode.OK
    assert saved


def test_equal_step_rebin_ignores_a_tolerance_left_in_the_other_tab():
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    response = CombineModel(tavi_data).combine(
        make_request(
            scan,
            normalization=Normalization(column="monitor"),
            rebin_mode=RebinMode.EQUAL_STEP,
            step="1",
            tolerance="0.1",
        )
    )

    assert response.code is ResponseCode.OK


def test_multiplication_scales_the_normalized_counts(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan(x_vals=[1.0], y_vals=[10.0], monitor=[2.0])
    tavi_data = make_tavi_data(scan)
    plain = CombineModel(tavi_data)
    plain.combine(
        make_request(
            scan, normalization=Normalization(column="monitor"), rebin_mode=RebinMode.TOLERANCE, tolerance="0.1"
        )
    )
    unscaled = saved[0].processed_scan.data.data["detector"][0]

    scaled_data = make_tavi_data(scan)
    CombineModel(scaled_data).combine(
        make_request(
            scan,
            normalization=Normalization(column="monitor", value=10),
            rebin_mode=RebinMode.TOLERANCE,
            tolerance="0.1",
        )
    )

    scaled = saved[1].processed_scan.data.data["detector"][0]
    assert scaled == pytest.approx(unscaled * 10)


# ---------------------------------------------------------------------------
# failures
# ---------------------------------------------------------------------------


def test_missing_axis_is_reported():
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(make_request(scan, y_axis=""))

    assert response.code is ResponseCode.ERROR
    assert "x-axis and a y-axis" in response.message


def test_unparsable_tolerance_names_the_field():
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(
        make_request(
            scan, normalization=Normalization(column="monitor"), rebin_mode=RebinMode.TOLERANCE, tolerance="abc"
        )
    )

    assert response.code is ResponseCode.ERROR
    assert response.message == "Tolerance 'abc' is not numeric."


def test_blank_step_is_reported_as_required():
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(
        make_request(scan, normalization=Normalization(column="monitor"), rebin_mode=RebinMode.EQUAL_STEP, step="")
    )

    assert response.code is ResponseCode.ERROR
    assert response.message == "Step is required for this rebin."


def test_column_no_origin_carries_is_reported():
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(make_request(scan, y_axis="made_up"))

    assert response.code is ResponseCode.ERROR
    assert "made_up" in response.message
    # a KeyError's own str() would wrap the message in quotes
    assert not response.message.startswith("'")


def test_normalization_without_a_rebin_is_reported():
    """An append is refused a weighting it has no way to apply, rather than dropping it."""
    scan = make_raw_scan()

    response = CombineModel(make_tavi_data(scan)).combine(
        make_request(scan, normalization=Normalization(column="monitor"))
    )

    assert response.code is ResponseCode.ERROR
    assert "needs a rebin" in response.message


def test_combining_nothing_is_reported():
    response = CombineModel(TaviData()).combine(CombineRequest(source_scan_uuids=[], x_axis="qh", y_axis="detector"))

    assert response.code is ResponseCode.ERROR
    assert "at least one scan" in response.message


def test_a_failure_publishes_report_error(errors):
    scan = make_raw_scan()

    CombineModel(make_tavi_data(scan)).combine(make_request(scan, y_axis=""))

    assert len(errors) == 1


def test_a_failure_registers_nothing():
    scan = make_raw_scan()
    tavi_data = make_tavi_data(scan)

    CombineModel(tavi_data).combine(make_request(scan, y_axis="made_up"))

    assert tavi_data.processed_scans == {}


def test_a_failure_publishes_no_add_processed_scan(saved: list[SaveProcessedScanEvent]):
    scan = make_raw_scan()

    CombineModel(make_tavi_data(scan)).combine(make_request(scan, y_axis="made_up"))

    assert saved == []
