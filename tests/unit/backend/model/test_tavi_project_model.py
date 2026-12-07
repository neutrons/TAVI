"""Tests for TaviProjectModel."""

from unittest.mock import MagicMock, patch

import numpy as np
import pytest

from tavi.backend.model.plot_model import PlotModel
from tavi.backend.model.plot_resolver import scans_for_plots
from tavi.backend.model.tavi_project_model import TaviProjectModel
from tavi.library.data.combine_recipe import AppendSettings, CombineRecipe, HistogramSettings, sources_in_order
from tavi.library.data.enum.filter_operator import FilterOperator
from tavi.library.data.enum.filter_scope import FilterScope
from tavi.library.data.filter import FilterCriterion, ScanFilter
from tavi.library.data.fit_entry import (
    FitCurve,
    FitEntry,
    FitMember,
    FitOutcome,
    FitResultSummary,
    FitSummary,
    FitSummaryPoint,
    ParamField,
    PeakField,
    PeakResult,
)
from tavi.library.data.model_response import ResponseCode
from tavi.library.data.normalization import Normalization
from tavi.library.data.plot import Plot, PlotSeries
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
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.model_event import (
    AddFitEvent,
    AddPlotEvent,
    AddRawScanEvent,
    ApplyFilterEvent,
    ClearFilterEvent,
    ClearRawScansEvent,
    RemoveFitEvent,
    RemovePlotEvent,
    RemoveProcessedScanEvent,
    RemoveRawScanEvent,
    RestoreFitMemberEvent,
    SyncFitHistoryEvent,
    SyncItemNameEvent,
    SyncRecentProjectsEvent,
)
from tavi.meta.event.type.presenter_event import (
    ClearFocusEvent,
    FocusEvent,
    FocusFitEvent,
    FocusFitSummaryEvent,
    FocusHistogramEvent,
    FocusPlotEvent,
    FocusProcessedScanEvent,
    FocusRawScanEvent,
    RecomputeFitEvent,
    SaveFitEvent,
    SaveFitSummaryEvent,
    SavePlotEvent,
    StartApplicationEvent,
    SyncFitEvent,
)

SETTINGS_YAML = "TAVI:\n  recent:\n    projects:\n      - /path/to/project1\n      - /path/to/project2\n"


def make_filestore():
    fs = MagicMock()
    fs.read_user_data_file.return_value = SETTINGS_YAML
    return fs


def make_raw_scan(uuid_val="scan-001"):
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0], "en": [3.0, 4.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "en"),
            normalization=Normalization(column="monitor", value=1.0),
            friendly_name="test_scan",
            friendly_path="/exp1",
        ),
        prov=Provenance(raw_file="scan.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_processed_scan(uuid_val="combined-001"):
    return ProcessedScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0, 3.0, 4.0], "en": [3.0, 4.0, 5.0, 6.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(default_axis=("qh", "en"), friendly_name="scan1+scan2", friendly_path=""),
        prov=Provenance(raw_file="", contributing_scans={UUID(value="scan-001"): 1, UUID(value="scan-002"): 1}),
        recipe=CombineRecipe(sources=[], columns=[], settings=AppendSettings()),
    )


def make_histogram(uuid_val="hist-001", name="scan1+scan2_hist_normmonitor") -> HistogramData:
    return HistogramData(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0], "en": [0.0, 1.0], "detector": [4.0, 9.0], "monitor": [1.0, 1.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "en"),
            friendly_name=name,
            friendly_path="",
            normalization=Normalization(column="monitor", value=1.0),
        ),
        prov=Provenance(raw_file="", contributing_scans={UUID(value="scan-001"): 1}),
        intensity_name="detector",
        x_edges=np.array([0.5, 1.5, 2.5]),
        y_edges=np.array([-0.5, 0.5, 1.5]),
        x_centers=np.array([1.0, 2.0]),
        y_centers=np.array([0.0, 1.0]),
        intensity=np.array([[4.0, np.nan], [np.nan, 9.0]]),
        error=np.array([[2.0, np.nan], [np.nan, 3.0]]),
        counts=np.array([[1, 0], [0, 1]]),
        recipe=CombineRecipe(
            sources=[],
            columns=[],
            settings=HistogramSettings(x_edges=[0.5, 1.5, 2.5], y_edges=[-0.5, 0.5, 1.5]),
        ),
        norm_sums=np.ones((2, 2)),
    )


def make_plot(uuid_val="plot-001", series=None, fits=None):
    if series is None:
        series = [
            PlotSeries(
                source_scan_uuid=UUID(value="scan-001"),
                scan_name="test_plot",
                normalized_by="monitor",
                x_name="qh",
                y_name="en",
                error_name="err",
            )
        ]
    return Plot(uuid=UUID(value=uuid_val), series=series, fits=fits or [])


def make_param(value=0):
    return ParamField(value=str(value), fixed=False, minimum="", maximum="")


def make_fit_member(scan_name="test_scan", source_uuid="scan-001", range_max="10", friendly_name=None):
    return FitMember(
        series=make_series(scan_name, uuid_val=source_uuid, friendly_name=friendly_name),
        range_min="0",
        range_max=range_max,
        background="None",
        background_constant=make_param(0),
        peaks=[PeakField(shape="Gaussian", amplitude=make_param(1), center=make_param(0), fwhm=make_param(1))],
    )


def make_fit_entry(uuid_val="fit-001", scan_name="test_scan", source_uuid="scan-001", members=None):
    if members is None:
        members = [make_fit_member(scan_name, source_uuid=source_uuid)]
    return FitEntry(uuid=UUID(value=uuid_val), members=members)


def make_fit_summary(uuid_val="summary-001", source_uuid="scan-001"):
    point = FitSummaryPoint(source_scan_uuid=UUID(value=source_uuid), scan_name="test_scan", x=10, x_err=0.1, y=1)
    return FitSummary(
        uuid=UUID(value=uuid_val), name="peak1 center vs temp", x_label="temp", y_label="peak1 center", points=[point]
    )


def make_series(scan_name, uuid_val="scan-001", friendly_name=None):
    return PlotSeries(
        source_scan_uuid=UUID(value=uuid_val),
        scan_name=scan_name,
        friendly_name=friendly_name,
        normalized_by=None,
        x_name="qh",
        y_name="en",
        error_name="err",
    )


@pytest.fixture(autouse=True)
def patch_resource():
    with patch("tavi.backend.model.tavi_project_model.Resource"):
        yield


@pytest.fixture
def model():
    with patch("tavi.backend.model.tavi_project_model.RawScanLoadController"):
        m = TaviProjectModel(make_filestore())
    return m


# ---------------------------------------------------------------------------
# __init__ — event wiring
# ---------------------------------------------------------------------------


def test_init_registers_downstream_ready_handler(model):
    broker = EventBroker()
    assert model.sync_on_ready in broker.registry[StartApplicationEvent]


def test_init_registers_focus_event_handler(model):
    broker = EventBroker()
    assert model._handle_focus_event in broker.registry[FocusEvent]


def test_init_tavi_data_empty(model):
    assert model.tavi_data.raw_scans == {}
    assert model.tavi_data.plots == {}


# ---------------------------------------------------------------------------
# get_plots_handle
# ---------------------------------------------------------------------------


def test_get_plots_handle_returns_same_dict(model):
    handle = model.get_plots_handle()
    assert handle is model.tavi_data.plots


def test_get_plots_handle_reflects_mutations(model):
    plot = make_plot()
    handle = model.get_plots_handle()
    model.tavi_data.plots[plot.uuid] = plot
    assert plot.uuid in handle


# ---------------------------------------------------------------------------
# load_raw_scan_from_folder
# ---------------------------------------------------------------------------


def test_load_raw_scan_from_folder_returns_ok(model):
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = []
    result = model.load_raw_scan_from_folder("/some/folder")
    assert result.code == ResponseCode.OK


def test_load_raw_scan_from_folder_stores_scan(model):
    scan = make_raw_scan()
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = [scan]

    model.load_raw_scan_from_folder("/some/folder")

    assert scan.uuid in model.tavi_data.raw_scans


def test_load_raw_scan_from_folder_publishes_append_event(model):
    scan = make_raw_scan()
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = [scan]

    received = []
    EventBroker().register(AddRawScanEvent, received.append)
    model.load_raw_scan_from_folder("/some/folder")

    assert len(received) == 1
    assert received[0].uuid == scan.uuid
    assert received[0].friendly_name == scan.tavimeta.friendly_name


def test_load_raw_scan_from_folder_multiple_scans_all_stored(model):
    scans = [make_raw_scan(f"scan-{i:03d}") for i in range(3)]
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = scans

    model.load_raw_scan_from_folder("/some/folder")

    assert len(model.tavi_data.raw_scans) == 3
    for scan in scans:
        assert scan.uuid in model.tavi_data.raw_scans


def test_load_raw_scan_from_folder_multiple_scans_each_publishes_event(model):
    scans = [make_raw_scan(f"scan-{i:03d}") for i in range(3)]
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = scans

    received = []
    EventBroker().register(AddRawScanEvent, received.append)
    model.load_raw_scan_from_folder("/some/folder")

    assert len(received) == 3


def test_load_raw_scan_from_folder_empty_folder(model):
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = []

    received = []
    EventBroker().register(AddRawScanEvent, received.append)
    model.load_raw_scan_from_folder("/empty/folder")

    assert len(received) == 0
    assert model.tavi_data.raw_scans == {}


def test_load_raw_scan_from_folder_skips_a_scan_already_loaded(model):
    """A uuid is the md5 of the file text, so re-reading an unchanged file must be a no-op."""
    scan = make_raw_scan()
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = [scan]
    model.load_raw_scan_from_folder("/some/folder")

    received = []
    EventBroker().register(AddRawScanEvent, received.append)
    result = model.load_raw_scan_from_folder("/some/folder")

    assert result.code == ResponseCode.OK
    assert received == []
    assert len(model.tavi_data.raw_scans) == 1


def test_load_raw_scan_from_folder_keeps_the_stored_copy_of_a_skipped_scan(model):
    """Tavimeta is writable, so a skipped re-load must not overwrite edits made to the held scan."""
    scan = make_raw_scan()
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = [scan]
    model.load_raw_scan_from_folder("/some/folder")
    model.tavi_data.raw_scans[scan.uuid].tavimeta.friendly_name = "renamed_by_user"

    model.raw_scan_load_controller.load_folder.return_value = [make_raw_scan()]
    model.load_raw_scan_from_folder("/some/folder")

    assert model.tavi_data.raw_scans[scan.uuid].tavimeta.friendly_name == "renamed_by_user"


def test_load_raw_scan_from_folder_loads_a_changed_file_as_a_new_scan(model):
    """A file appended to since the last load hashes differently and must come in alongside the old one."""
    original = make_raw_scan("scan-001")
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = [original]
    model.load_raw_scan_from_folder("/some/folder")

    grown = make_raw_scan("scan-001-with-more-points")
    model.raw_scan_load_controller.load_folder.return_value = [grown]

    received = []
    EventBroker().register(AddRawScanEvent, received.append)
    model.load_raw_scan_from_folder("/some/folder")

    assert [e.uuid for e in received] == [grown.uuid]
    assert set(model.tavi_data.raw_scans) == {original.uuid, grown.uuid}


def test_load_raw_scan_from_folder_loads_new_scans_alongside_skipped_ones(model):
    """A partially-overlapping folder announces only the scans the project does not already hold."""
    known = make_raw_scan("scan-001")
    model.raw_scan_load_controller = MagicMock()
    model.raw_scan_load_controller.load_folder.return_value = [known]
    model.load_raw_scan_from_folder("/some/folder")

    fresh = make_raw_scan("scan-002")
    model.raw_scan_load_controller.load_folder.return_value = [known, fresh]

    received = []
    EventBroker().register(AddRawScanEvent, received.append)
    model.load_raw_scan_from_folder("/some/folder")

    assert [e.uuid for e in received] == [fresh.uuid]
    assert set(model.tavi_data.raw_scans) == {known.uuid, fresh.uuid}


# ---------------------------------------------------------------------------
# sync_on_ready
# ---------------------------------------------------------------------------


def test_sync_on_ready_calls_emit_sync_recent_projects(model):
    model.emit_sync_recent_projects = MagicMock()
    model.sync_on_ready(StartApplicationEvent())
    model.emit_sync_recent_projects.assert_called_once()


# ---------------------------------------------------------------------------
# emit_sync_recent_projects
# ---------------------------------------------------------------------------


def test_emit_sync_recent_projects_publishes_event(model):
    received = []
    EventBroker().register(SyncRecentProjectsEvent, received.append)

    model.emit_sync_recent_projects()

    assert len(received) == 1
    assert isinstance(received[0], SyncRecentProjectsEvent)


def test_emit_sync_recent_projects_includes_projects_from_settings(model):
    received = []
    EventBroker().register(SyncRecentProjectsEvent, received.append)

    model.emit_sync_recent_projects()

    assert "/path/to/project1" in received[0].recent_projects
    assert "/path/to/project2" in received[0].recent_projects


def test_emit_sync_recent_projects_reads_from_filestore(model):
    model.emit_sync_recent_projects()
    model.filestore.read_user_data_file.assert_called_with("settings.yaml")


def test_downstream_ready_event_triggers_sync(model):
    received = []
    EventBroker().register(SyncRecentProjectsEvent, received.append)

    EventBroker().publish(StartApplicationEvent())

    assert len(received) == 1


# ---------------------------------------------------------------------------
# _handle_focus_event — raw scan routing
# ---------------------------------------------------------------------------


def test_handle_focus_event_raw_scan_publishes_raw_scan_focus_event(model):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    received = []
    EventBroker().register(FocusRawScanEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert len(received) == 1
    assert received[0].scans[0].uuid == scan.uuid


def test_handle_focus_event_raw_scan_does_not_publish_plot_event(model):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    plot_received = []
    EventBroker().register(FocusPlotEvent, plot_received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert len(plot_received) == 0


# ---------------------------------------------------------------------------
# _handle_focus_event — processed scan routing
# ---------------------------------------------------------------------------


def test_handle_focus_event_processed_scan_publishes_processed_scan_focus_event(model):
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    received = []
    EventBroker().register(FocusProcessedScanEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert len(received) == 1
    assert received[0].scans[0].uuid == scan.uuid


def test_handle_focus_event_processed_scan_is_not_focused_as_a_raw_scan(model):
    """The combine panel stages what FocusRawScanEvent carries, and a combination refuses processed origins."""
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    raw_received = []
    EventBroker().register(FocusRawScanEvent, raw_received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert raw_received == []


def test_handle_focus_event_raw_and_processed_scans_are_focused_raw_first(model):
    raw = make_raw_scan()
    processed = make_processed_scan()
    model.tavi_data.raw_scans[raw.uuid] = raw
    model.tavi_data.processed_scans[processed.uuid] = processed

    received = []
    EventBroker().register(FocusRawScanEvent, received.append)
    EventBroker().register(FocusProcessedScanEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[processed.uuid, raw.uuid]))

    assert [type(e) for e in received] == [FocusRawScanEvent, FocusProcessedScanEvent]


def test_handle_focus_event_histogram_publishes_histogram_focus_event(model):
    hist = make_histogram()
    model.tavi_data.processed_scans[hist.uuid] = hist

    received = []
    EventBroker().register(FocusHistogramEvent, received.append)
    processed = []
    EventBroker().register(FocusProcessedScanEvent, processed.append)
    EventBroker().publish(FocusEvent(ids=[hist.uuid]))

    assert [h.uuid for e in received for h in e.histograms] == [hist.uuid]
    assert processed == []


def test_histogram_focus_names_the_scans_the_map_was_binned_from(model):
    raw = make_raw_scan()
    model.tavi_data.raw_scans[raw.uuid] = raw
    hist = make_histogram()
    hist.recipe = hist.recipe.model_copy(update={"sources": sources_in_order([raw.uuid])})
    model.tavi_data.processed_scans[hist.uuid] = hist

    received = []
    EventBroker().register(FocusHistogramEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[hist.uuid]))

    assert received[0].origin_names == {raw.uuid: "test_scan"}


def test_rename_item_renames_a_histogram(model):
    hist = make_histogram()
    model.tavi_data.processed_scans[hist.uuid] = hist

    model.rename_item(hist.uuid, "L-E map")

    renamed = model.tavi_data.processed_scans[hist.uuid]
    assert isinstance(renamed, HistogramData)
    assert renamed.tavimeta.friendly_name == "L-E map"


def test_handle_focus_event_plot_resolves_a_processed_series_against_processed_scans(model):
    """A plot saved while a processed scan was focused refocuses without a KeyError."""
    processed = make_processed_scan()
    model.tavi_data.processed_scans[processed.uuid] = processed
    plot = make_plot(series=[make_series("scan1+scan2", uuid_val=processed.uuid.value)])
    model.tavi_data.plots[plot.uuid] = plot

    received = []
    EventBroker().register(FocusPlotEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[plot.uuid]))

    assert received[0].scans[processed.uuid].uuid == processed.uuid


def test_focusing_a_processed_scan_draws_it_through_plot_model(model):
    """The whole chain: a tree click on a Combined row ends in a preview plot of that scan."""
    plot_model = PlotModel(model.get_plots_handle(), model.get_raw_scans_handle(), model.get_processed_scans_handle())
    processed = make_processed_scan()
    model.tavi_data.processed_scans[processed.uuid] = processed

    received = []
    EventBroker().register(FocusPlotEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[processed.uuid]))

    assert [s.source_scan_uuid for s in received[0].plots[0].series] == [processed.uuid]
    assert plot_model._focused_uuids() == [processed.uuid]


# ---------------------------------------------------------------------------
# _handle_focus_event — plot routing
# ---------------------------------------------------------------------------


def test_handle_focus_event_plot_publishes_plot_focus_event(model):
    plot = make_plot()
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.plots[plot.uuid] = plot

    received = []
    EventBroker().register(FocusPlotEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[plot.uuid]))

    assert len(received) == 1
    assert received[0].plots[0].uuid == plot.uuid


def test_handle_focus_event_unmatched_uuid_raises(model):
    """
    FocusEvent ids come from the tree, which only ever lists TaviData-owned uuids — an
    unresolvable one means tree/TaviData are out of sync, and must surface loudly, not be
    silently dropped.
    """
    with pytest.raises(KeyError):
        EventBroker().publish(FocusEvent(ids=[UUID(value="not-persisted")]))


def test_handle_focus_event_plot_publishes_scans_referenced_by_its_series(model):
    plot = make_plot()
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.plots[plot.uuid] = plot

    received = []
    EventBroker().register(FocusPlotEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[plot.uuid]))

    assert received[0].scans[plot.series[0].source_scan_uuid].uuid == scan.uuid


def test_handle_focus_event_plot_does_not_publish_raw_scan_event(model):
    plot = make_plot()
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.plots[plot.uuid] = plot

    raw_received = []
    EventBroker().register(FocusRawScanEvent, raw_received.append)
    EventBroker().publish(FocusEvent(ids=[plot.uuid]))

    assert len(raw_received) == 0


# ---------------------------------------------------------------------------
# _handle_focus_event — fit routing
# ---------------------------------------------------------------------------


def test_handle_focus_event_fit_publishes_fit_focus_event(model):
    fit = make_fit_entry()
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(FocusFitEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[fit.uuid]))

    assert len(received) == 1
    assert received[0].fits[0].uuid == fit.uuid


def test_handle_focus_event_fit_publishes_fit_recompute_event(model):
    fit = make_fit_entry()
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(RecomputeFitEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[fit.uuid]))

    assert len(received) == 1
    assert received[0].fits[0].uuid == fit.uuid


def test_handle_focus_event_fit_publishes_focus_before_recompute(model):
    """
    Regression test for a real bug: FitModel recomputes and publishes SyncFitEvent
    synchronously while still inside the fit-routing publish call. If FocusFitEvent (which
    PlotterPresenter/FittingPresenter use to mark a fit as pending) were published after -
    or as the same event FitModel itself reacts to - FitModel's registration order relative to
    those presenters could make its resulting SyncFitEvent arrive before the presenters had
    marked anything pending, silently dropping the curve. Selecting a fit must never depend on
    subscriber registration order like that.
    """
    fit = make_fit_entry()
    model.tavi_data.fits[fit.uuid] = fit

    call_order = []
    EventBroker().register(FocusFitEvent, lambda e: call_order.append("focus"))
    EventBroker().register(RecomputeFitEvent, lambda e: call_order.append("recompute"))

    EventBroker().publish(FocusEvent(ids=[fit.uuid]))

    assert call_order == ["focus", "recompute"]


def test_handle_focus_event_fit_does_not_publish_plot_or_raw_scan_events(model):
    fit = make_fit_entry()
    model.tavi_data.fits[fit.uuid] = fit

    raw_received = []
    plot_received = []
    EventBroker().register(FocusRawScanEvent, raw_received.append)
    EventBroker().register(FocusPlotEvent, plot_received.append)

    EventBroker().publish(FocusEvent(ids=[fit.uuid]))

    assert raw_received == []
    assert plot_received == []


def test_handle_focus_event_multi_member_fit_carries_every_member_scan(model):
    first, second = make_raw_scan("scan-001"), make_raw_scan("scan-002")
    model.tavi_data.raw_scans[first.uuid] = first
    model.tavi_data.raw_scans[second.uuid] = second
    fit = make_fit_entry(
        members=[make_fit_member("run1", source_uuid="scan-001"), make_fit_member("run2", source_uuid="scan-002")]
    )
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(FocusFitEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[fit.uuid]))

    assert set(received[0].scans) == {first.uuid, second.uuid}


# ---------------------------------------------------------------------------
# _handle_focus_event — mixed routing
# ---------------------------------------------------------------------------


def test_handle_focus_event_mixed_uuids_publishes_one_focus_event_per_type(model):
    """Focus events only add, so a scan+plot multiselect publishes both side by side, scans first."""
    scan = make_raw_scan()
    plot = make_plot()
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.plots[plot.uuid] = plot

    call_order = []
    EventBroker().register(FocusRawScanEvent, lambda e: call_order.append(("scans", e.scans)))
    EventBroker().register(FocusPlotEvent, lambda e: call_order.append(("plots", e.plots)))

    EventBroker().publish(FocusEvent(ids=[scan.uuid, plot.uuid]))

    assert [kind for kind, _ in call_order] == ["scans", "plots"]
    assert call_order[1][1] == [plot]


def test_handle_focus_event_refocuses_plots_own_attached_fits(model):
    """
    Selecting a saved plot alone must also re-focus whatever fits were overlaid on it when it
    was saved (``Plot.fits``, stamped by ``PlotModel.save_focused_plots``) - otherwise
    re-opening a plot that was saved together with a fit silently drops the fit.
    """
    fit = make_fit_entry()
    plot = make_plot(series=[make_series("test_scan")], fits=[fit.uuid])
    model.tavi_data.raw_scans[UUID(value="scan-001")] = make_raw_scan()
    model.tavi_data.plots[plot.uuid] = plot
    model.tavi_data.fits[fit.uuid] = fit

    fit_focus_received = []
    recompute_received = []
    EventBroker().register(FocusFitEvent, fit_focus_received.append)
    EventBroker().register(RecomputeFitEvent, recompute_received.append)

    EventBroker().publish(FocusEvent(ids=[plot.uuid]))

    assert len(fit_focus_received) == 1
    assert fit_focus_received[0].fits == [fit]
    assert recompute_received[0].fits == [fit]


def test_handle_focus_event_empty_ids_publishes_nothing(model):
    raw_received = []
    plot_received = []
    EventBroker().register(FocusRawScanEvent, raw_received.append)
    EventBroker().register(FocusPlotEvent, plot_received.append)

    EventBroker().publish(FocusEvent(ids=[]))

    assert len(raw_received) == 0
    assert len(plot_received) == 0


# ---------------------------------------------------------------------------
# _refocus_items
# ---------------------------------------------------------------------------


def test_focus_captures_most_recent_focus(model: TaviProjectModel):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    received = []
    EventBroker().register(FocusRawScanEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert len(received) == 1
    assert received[0].scans[0].uuid == scan.uuid
    assert model._last_focused_items[0] == scan.uuid


def test_refocus_without_changes_leaves_focus_untouched(model: TaviProjectModel):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    received = []
    EventBroker().register(FocusRawScanEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert len(received) == 1
    assert received[0].scans[0].uuid == scan.uuid

    model._refocus_items()
    assert len(received) == 1


def test_refocus_excludes_provided_uuids(model: TaviProjectModel):
    scan = make_raw_scan("s1")
    other_scan = make_raw_scan("s2")
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.raw_scans[other_scan.uuid] = other_scan

    received = []
    EventBroker().register(FocusRawScanEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid, other_scan.uuid]))

    assert len(received) == 1
    assert len(received[0].scans) == 2
    assert received[0].scans[0].uuid == scan.uuid
    assert received[0].scans[1].uuid == other_scan.uuid

    model._refocus_items([other_scan.uuid])
    assert len(received) == 2
    assert len(received[1].scans) == 1
    assert received[0].scans[0].uuid == scan.uuid


# ---------------------------------------------------------------------------
# _handle_save_plot_event
# ---------------------------------------------------------------------------


def test_init_registers_save_plot_event_handler(model):
    broker = EventBroker()
    assert model._handle_save_plot_event in broker.registry[SavePlotEvent]


def test_handle_save_plot_event_stores_plot(model):
    plot = make_plot()

    EventBroker().publish(SavePlotEvent(plot=plot))

    assert model.tavi_data.plots[plot.uuid].uuid == plot.uuid


def test_handle_save_plot_event_publishes_plot_append_event(model):
    plot = make_plot()

    received = []
    EventBroker().register(AddPlotEvent, received.append)
    EventBroker().publish(SavePlotEvent(plot=plot))

    assert len(received) == 1
    assert received[0].uuid == plot.uuid
    assert received[0].friendly_path == ""


def test_handle_save_plot_event_friendly_name_is_run_name_plus_plot_suffix(model):
    plot = make_plot(series=[make_series("run1")])

    received = []
    EventBroker().register(AddPlotEvent, received.append)
    EventBroker().publish(SavePlotEvent(plot=plot))

    assert received[0].friendly_name == "run1_Plot"


def test_handle_save_plot_event_friendly_name_concatenates_multiple_run_names(model):
    plot = make_plot(series=[make_series("run1"), make_series("run2")])

    received = []
    EventBroker().register(AddPlotEvent, received.append)
    EventBroker().publish(SavePlotEvent(plot=plot))

    assert received[0].friendly_name == "run1_run2_Plot"


# ---------------------------------------------------------------------------
# rename_item
# ---------------------------------------------------------------------------


def test_rename_item_stores_a_plots_new_name(model):
    plot = make_plot()
    EventBroker().publish(SavePlotEvent(plot=plot))

    model.rename_item(plot.uuid, "Bragg peak")

    assert model.tavi_data.plots[plot.uuid].name == "Bragg peak"
    assert model.tavi_data.plots[plot.uuid].display_name == "Bragg peak"


def test_rename_item_stores_a_fits_new_name(model):
    fit = make_fit_entry()
    EventBroker().publish(SaveFitEvent(fit_uuid=fit.uuid, members=fit.members))

    model.rename_item(fit.uuid, "Gaussian over run1")

    assert model.tavi_data.fits[fit.uuid].name == "Gaussian over run1"


def test_rename_item_publishes_sync_item_name_event_for_a_plot(model):
    plot = make_plot()
    EventBroker().publish(SavePlotEvent(plot=plot))

    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    model.rename_item(plot.uuid, "Bragg peak")

    assert len(received) == 1
    assert received[0].uuid == plot.uuid
    assert received[0].friendly_name == "Bragg peak"


def test_rename_item_publishes_the_same_event_for_a_fit(model):
    """Plots and fits share one carrier - a renamed row is relabelled the same way either way."""
    fit = make_fit_entry()
    EventBroker().publish(SaveFitEvent(fit_uuid=fit.uuid, members=fit.members))

    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    model.rename_item(fit.uuid, "Gaussian over run1")

    assert len(received) == 1
    assert received[0].uuid == fit.uuid
    assert received[0].friendly_name == "Gaussian over run1"


def test_rename_item_leaves_a_plots_series_untouched(model):
    plot = make_plot(series=[make_series("run1"), make_series("run2")])
    EventBroker().publish(SavePlotEvent(plot=plot))

    model.rename_item(plot.uuid, "Bragg peak")

    assert model.tavi_data.plots[plot.uuid].series == plot.series


def test_rename_item_leaves_a_fits_members_untouched(model):
    fit = make_fit_entry()
    EventBroker().publish(SaveFitEvent(fit_uuid=fit.uuid, members=fit.members))
    before = model.tavi_data.fits[fit.uuid].members

    model.rename_item(fit.uuid, "Gaussian over run1")

    assert model.tavi_data.fits[fit.uuid].members == before


def test_rename_item_trims_surrounding_whitespace(model):
    plot = make_plot()
    EventBroker().publish(SavePlotEvent(plot=plot))

    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    model.rename_item(plot.uuid, "  Bragg peak  ")

    assert model.tavi_data.plots[plot.uuid].name == "Bragg peak"
    assert received[0].friendly_name == "Bragg peak"


def test_rename_item_returns_ok(model):
    plot = make_plot()
    EventBroker().publish(SavePlotEvent(plot=plot))

    assert model.rename_item(plot.uuid, "Bragg peak").code == ResponseCode.OK


@pytest.mark.parametrize("blank", ["", "   "])
def test_rename_item_rejects_a_blank_name(model, blank):
    """A blank name would mean reverting to the derived one, which renaming does not offer."""
    plot = make_plot(series=[make_series("run1")])
    EventBroker().publish(SavePlotEvent(plot=plot))

    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    response = model.rename_item(plot.uuid, blank)

    assert response.code == ResponseCode.ERROR
    assert model.tavi_data.plots[plot.uuid].name is None
    assert model.tavi_data.plots[plot.uuid].display_name == "run1_Plot"
    assert received == []


def test_rename_item_rejects_an_unknown_uuid(model):
    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    response = model.rename_item(UUID(value="no-such-item"), "Bragg peak")

    assert response.code == ResponseCode.ERROR
    assert received == []


def test_rename_item_refuses_a_raw_scan(model):
    """A raw scan is named by the file it came from; renaming it would only disagree with its data."""
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    response = model.rename_item(scan.uuid, "Bragg peak")

    assert response.code == ResponseCode.ERROR
    assert model.tavi_data.raw_scans[scan.uuid].tavimeta.friendly_name == "test_scan"
    assert received == []


def test_rename_item_stores_a_combined_scans_new_name(model):
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    response = model.rename_item(scan.uuid, "  Al powder, both passes  ")

    assert response.code == ResponseCode.OK
    assert model.tavi_data.processed_scans[scan.uuid].tavimeta.friendly_name == "Al powder, both passes"


def test_rename_item_publishes_the_same_event_for_a_combined_scan(model):
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    received = []
    EventBroker().register(SyncItemNameEvent, received.append)
    model.rename_item(scan.uuid, "Al powder")

    assert [(e.uuid, e.friendly_name) for e in received] == [(scan.uuid, "Al powder")]


def test_rename_item_leaves_a_combined_scans_data_and_provenance_untouched(model):
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    model.rename_item(scan.uuid, "Al powder")

    renamed = model.tavi_data.processed_scans[scan.uuid]
    assert renamed.data == scan.data
    assert renamed.prov == scan.prov
    assert renamed.tavimeta.default_axis == scan.tavimeta.default_axis


def test_rename_item_does_not_mutate_the_combined_scan_it_replaces(model):
    """The stored scan is replaced, not edited, so a copy an event already carried keeps its name."""
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    model.rename_item(scan.uuid, "Al powder")

    assert scan.tavimeta.friendly_name == "scan1+scan2"


@pytest.mark.parametrize("blank", ["", "   "])
def test_rename_item_rejects_a_blank_name_for_a_combined_scan(model, blank):
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    response = model.rename_item(scan.uuid, blank)

    assert response.code == ResponseCode.ERROR
    assert model.tavi_data.processed_scans[scan.uuid].tavimeta.friendly_name == "scan1+scan2"


def test_a_renamed_combined_scan_is_focused_under_its_new_name(model):
    plot_model = PlotModel(model.get_plots_handle(), model.get_raw_scans_handle(), model.get_processed_scans_handle())
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan
    model.rename_item(scan.uuid, "Al powder")

    received = []
    EventBroker().register(FocusPlotEvent, received.append)
    EventBroker().publish(FocusEvent(ids=[scan.uuid]))

    assert received[0].plots[0].series[0].run_name == "Al powder"
    assert plot_model._focused_uuids() == [scan.uuid]


def test_renamed_plot_keeps_its_name_when_saved_again(model):
    """Restaging and resaving a renamed plot must not relabel it after its runs."""
    plot = make_plot(series=[make_series("run1")])
    EventBroker().publish(SavePlotEvent(plot=plot))
    model.rename_item(plot.uuid, "Bragg peak")
    renamed = model.tavi_data.plots[plot.uuid]

    received = []
    EventBroker().register(AddPlotEvent, received.append)
    EventBroker().publish(SavePlotEvent(plot=renamed))

    assert received[0].friendly_name == "Bragg peak"


def test_renamed_fit_keeps_its_name_when_refit(model):
    """Refitting a member must not relabel the fit after its runs again."""
    fit = make_fit_entry()
    EventBroker().publish(SaveFitEvent(fit_uuid=fit.uuid, members=fit.members))
    model.rename_item(fit.uuid, "Gaussian over run1")

    EventBroker().publish(SaveFitEvent(fit_uuid=fit.uuid, members=fit.members))

    assert model.tavi_data.fits[fit.uuid].name == "Gaussian over run1"


# ---------------------------------------------------------------------------
# remove_items
# ---------------------------------------------------------------------------


def test_remove_items_drops_scan_from_tavi_data(model):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    response = model.remove_items([scan.uuid])

    assert response.code == ResponseCode.OK
    assert scan.uuid not in model.tavi_data.raw_scans


def test_remove_items_publishes_raw_scan_remove_event(model):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    received = []
    EventBroker().register(RemoveRawScanEvent, received.append)
    model.remove_items([scan.uuid])

    assert len(received) == 1
    removed_event: RemoveRawScanEvent = received[0]
    assert removed_event.uuid == scan.uuid
    assert removed_event.raw_scan == scan


def test_remove_items_drops_a_combined_histogram_and_announces_it(model):
    hist = make_histogram()
    model.tavi_data.processed_scans[hist.uuid] = hist

    received = []
    EventBroker().register(RemoveProcessedScanEvent, received.append)
    model.remove_items([hist.uuid])

    assert hist.uuid not in model.tavi_data.processed_scans
    assert [e.uuid for e in received] == [hist.uuid]


def test_remove_items_drops_a_1d_combined_scan(model):
    scan = make_processed_scan()
    model.tavi_data.processed_scans[scan.uuid] = scan

    received = []
    EventBroker().register(RemoveProcessedScanEvent, received.append)
    model.remove_items([scan.uuid])

    assert model.tavi_data.processed_scans == {}
    assert [e.uuid for e in received] == [scan.uuid]


def test_remove_items_mutates_shared_handle_in_place(model):
    """PlotModel holds this dict by reference — rebinding it would strand that copy."""
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    handle = model.get_raw_scans_handle()

    model.remove_items([scan.uuid])

    assert handle is model.get_raw_scans_handle()
    assert scan.uuid not in handle


def test_remove_items_ignores_unknown_uuid(model):
    received = []
    EventBroker().register(RemoveRawScanEvent, received.append)

    response = model.remove_items([UUID(value="never-loaded")])

    assert response.code == ResponseCode.OK
    assert received == []


def test_remove_items_ignores_duplicate_uuids(model):
    """A folder and a scan inside it can both be selected, so the same uuid can arrive twice."""
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan

    received = []
    EventBroker().register(RemoveRawScanEvent, received.append)
    model.remove_items([scan.uuid, scan.uuid])

    assert len(received) == 1


def test_remove_items_removes_plot_directly(model):
    plot = make_plot()
    model.tavi_data.plots[plot.uuid] = plot

    received = []
    EventBroker().register(RemovePlotEvent, received.append)
    model.remove_items([plot.uuid])

    assert plot.uuid not in model.tavi_data.plots
    assert [e.uuid for e in received] == [plot.uuid]


def test_remove_items_removes_plot_whose_only_series_loses_its_scan(model):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    plot = make_plot(series=[make_series("run1", uuid_val=scan.uuid.value)])
    model.tavi_data.plots[plot.uuid] = plot

    received = []
    EventBroker().register(RemovePlotEvent, received.append)
    model.remove_items([scan.uuid])

    assert plot.uuid not in model.tavi_data.plots
    assert [e.uuid for e in received] == [plot.uuid]


def test_remove_items_prunes_series_but_keeps_multi_series_plot(model):
    """Removing one run must not destroy the other series of a fused plot."""
    gone = make_raw_scan(uuid_val="scan-gone")
    kept = make_raw_scan(uuid_val="scan-kept")
    model.tavi_data.raw_scans[gone.uuid] = gone
    model.tavi_data.raw_scans[kept.uuid] = kept
    plot = make_plot(series=[make_series("run1", uuid_val="scan-gone"), make_series("run2", uuid_val="scan-kept")])
    model.tavi_data.plots[plot.uuid] = plot

    received = []
    EventBroker().register(RemovePlotEvent, received.append)
    model.remove_items([gone.uuid])

    assert received == []
    surviving = model.tavi_data.plots[plot.uuid].series
    assert [s.source_scan_uuid for s in surviving] == [kept.uuid]


def test_remove_items_leaves_unrelated_plot_alone(model):
    scan = make_raw_scan(uuid_val="scan-gone")
    other = make_raw_scan(uuid_val="scan-other")
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.raw_scans[other.uuid] = other
    plot = make_plot(series=[make_series("run1", uuid_val="scan-other")])
    model.tavi_data.plots[plot.uuid] = plot

    model.remove_items([scan.uuid])

    assert plot.uuid in model.tavi_data.plots
    assert len(model.tavi_data.plots[plot.uuid].series) == 1


def test_remove_items_leaves_remaining_plots_resolvable(model):
    """scans_for_plots would raise if a surviving plot still pointed at a removed scan."""
    gone = make_raw_scan(uuid_val="scan-gone")
    kept = make_raw_scan(uuid_val="scan-kept")
    model.tavi_data.raw_scans[gone.uuid] = gone
    model.tavi_data.raw_scans[kept.uuid] = kept
    plot = make_plot(series=[make_series("run1", uuid_val="scan-gone"), make_series("run2", uuid_val="scan-kept")])
    model.tavi_data.plots[plot.uuid] = plot

    model.remove_items([gone.uuid])

    scans_for_plots(list(model.tavi_data.plots.values()), model.tavi_data.raw_scans)


# ---------------------------------------------------------------------------
# remove_items — with a live PlotModel attached (the wiring __main__ builds)
# ---------------------------------------------------------------------------


def test_remove_folder_after_focusing_and_removing_one_scan(model):
    """
    The reported crash: focus three scans, remove one, then remove the whole folder.

    ``remove_items`` empties ``raw_scans`` before publishing the first of its per-scan events,
    so a handler that prunes only the event's own uuid leaves the other focused scans of the
    batch behind and the redraw raises KeyError on them.
    """
    plot_model = PlotModel(model.get_plots_handle(), model.get_raw_scans_handle())
    scans = [make_raw_scan(uuid_val=f"scan-{i}") for i in range(3)]
    for scan in scans:
        model.tavi_data.raw_scans[scan.uuid] = scan

    EventBroker().publish(FocusEvent(ids=[scan.uuid for scan in scans]))
    assert len(plot_model._last_plots) == 3

    model.remove_items([scans[0].uuid])
    assert len(plot_model._last_plots) == 2

    model.remove_items([scan.uuid for scan in scans[1:]])

    assert plot_model._last_plots == []
    assert model.tavi_data.raw_scans == {}


def test_remove_folder_with_every_scan_focused(model):
    """Same batch problem without the preceding single removal."""
    plot_model = PlotModel(model.get_plots_handle(), model.get_raw_scans_handle())
    scans = [make_raw_scan(uuid_val=f"batch-{i}") for i in range(4)]
    for scan in scans:
        model.tavi_data.raw_scans[scan.uuid] = scan

    EventBroker().publish(FocusEvent(ids=[scan.uuid for scan in scans]))

    model.remove_items([scan.uuid for scan in scans])

    assert plot_model._last_plots == []


def test_remove_folder_leaves_scan_focused_from_another_folder(model):
    plot_model = PlotModel(model.get_plots_handle(), model.get_raw_scans_handle())
    folder = [make_raw_scan(uuid_val=f"folder-{i}") for i in range(3)]
    other = make_raw_scan(uuid_val="other-folder-scan")
    for scan in [*folder, other]:
        model.tavi_data.raw_scans[scan.uuid] = scan

    EventBroker().publish(FocusEvent(ids=[scan.uuid for scan in [*folder, other]]))

    model.remove_items([scan.uuid for scan in folder])

    sources = [s.source_scan_uuid for p in plot_model._last_plots for s in p.series]
    assert sources == [other.uuid]
    assert other.uuid in model.tavi_data.raw_scans


# ---------------------------------------------------------------------------
# remove_items — fits
# ---------------------------------------------------------------------------


def test_remove_items_removes_fit_directly(model):
    fit = make_fit_entry()
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(RemoveFitEvent, received.append)
    model.remove_items([fit.uuid])

    assert fit.uuid not in model.tavi_data.fits
    assert [e.uuid for e in received] == [fit.uuid]


def test_remove_items_removes_fit_whose_source_scan_is_removed(model):
    """A fit whose only member's scan goes has nothing left to survive on."""
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    fit = make_fit_entry(source_uuid=scan.uuid.value)
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(RemoveFitEvent, received.append)
    model.remove_items([scan.uuid])

    assert fit.uuid not in model.tavi_data.fits
    assert [e.uuid for e in received] == [fit.uuid]


def test_remove_items_leaves_fit_on_unrelated_scan_alone(model):
    gone = make_raw_scan(uuid_val="scan-gone")
    kept = make_raw_scan(uuid_val="scan-kept")
    model.tavi_data.raw_scans[gone.uuid] = gone
    model.tavi_data.raw_scans[kept.uuid] = kept
    fit = make_fit_entry(source_uuid="scan-kept")
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(RemoveFitEvent, received.append)
    model.remove_items([gone.uuid])

    assert fit.uuid in model.tavi_data.fits
    assert received == []


def test_remove_items_announces_a_fit_once_when_it_and_its_scan_both_go(model):
    """Selecting a scan and its fit together must not delete the same entry twice."""
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    fit = make_fit_entry(source_uuid=scan.uuid.value)
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(RemoveFitEvent, received.append)
    response = model.remove_items([fit.uuid, scan.uuid])

    assert response.code == ResponseCode.OK
    assert [e.uuid for e in received] == [fit.uuid]


def test_remove_items_removes_every_fit_sharing_a_removed_scan(model):
    scan = make_raw_scan()
    model.tavi_data.raw_scans[scan.uuid] = scan
    for i in range(3):
        fit = make_fit_entry(uuid_val=f"fit-{i}", source_uuid=scan.uuid.value)
        model.tavi_data.fits[fit.uuid] = fit

    model.remove_items([scan.uuid])

    assert model.tavi_data.fits == {}


def test_remove_items_prunes_one_member_of_a_two_member_fit_and_keeps_it(model):
    """Removing one run of a multi-scan fit must not destroy the fit of the other run."""
    gone, kept = make_raw_scan("scan-gone"), make_raw_scan("scan-kept")
    model.tavi_data.raw_scans[gone.uuid] = gone
    model.tavi_data.raw_scans[kept.uuid] = kept
    fit = make_fit_entry(
        members=[make_fit_member("gone", source_uuid="scan-gone"), make_fit_member("kept", source_uuid="scan-kept")]
    )
    model.tavi_data.fits[fit.uuid] = fit

    received = []
    EventBroker().register(RemoveFitEvent, received.append)
    model.remove_items([gone.uuid])

    assert received == []
    assert [m.source_scan_uuid for m in model.tavi_data.fits[fit.uuid].members] == [kept.uuid]


# ---------------------------------------------------------------------------
# _handle_save_fit_event
# ---------------------------------------------------------------------------


def make_outcome(member) -> FitOutcome:
    curve = FitCurve(
        source_scan_uuid=member.source_scan_uuid, scan_name=member.series.scan_name, x=[1.0, 2.0], best_fit=[1.1, 1.9]
    )
    result = FitResultSummary(
        reduced_chi_squared=1.0,
        peaks=[PeakResult(amplitude=1.0, amplitude_err=None, center=0.0, center_err=None, fwhm=1.0, fwhm_err=None)],
    )
    return FitOutcome(member=member.model_copy(update={"result": result}), curve=curve)


def make_save_fit_event(fit, members=None) -> SaveFitEvent:
    """Save ``members`` (default: all of ``fit``'s), each with a result, under ``fit``'s uuid."""
    members = fit.members if members is None else members
    return SaveFitEvent(fit_uuid=fit.uuid, members=[make_outcome(member).member for member in members])


def test_init_registers_save_fit_event_handler(model):
    broker = EventBroker()
    assert model._handle_save_fit_event in broker.registry[SaveFitEvent]


def test_handle_save_fit_event_stores_fit(model):
    fit = make_fit_entry()

    EventBroker().publish(make_save_fit_event(fit))

    stored = model.tavi_data.fits[fit.uuid]
    assert stored.uuid == fit.uuid
    assert [m.source_scan_uuid for m in stored.members] == [UUID(value="scan-001")]
    assert stored.members[0].result is not None


def test_handle_save_fit_event_publishes_fit_append_event(model):
    fit = make_fit_entry()

    received = []
    EventBroker().register(AddFitEvent, received.append)
    EventBroker().publish(make_save_fit_event(fit))

    assert len(received) == 1
    assert received[0].uuid == fit.uuid
    assert received[0].friendly_path == ""


def test_handle_save_fit_event_friendly_name_is_run_name_plus_fit_suffix(model):
    fit = make_fit_entry(scan_name="run1")

    received = []
    EventBroker().register(AddFitEvent, received.append)
    EventBroker().publish(make_save_fit_event(fit))

    assert received[0].friendly_name == "run1_Fit"
    assert model.tavi_data.fits[fit.uuid].name == "run1_Fit"


def test_handle_save_fit_event_friendly_name_prefers_friendly_name_over_scan_title(model):
    """The legend title can be shared by many scans, so the fit is named after the scan's own name."""
    fit = make_fit_entry(members=[make_fit_member("shared title", friendly_name="run1")])

    received = []
    EventBroker().register(AddFitEvent, received.append)
    EventBroker().publish(make_save_fit_event(fit))

    assert received[0].friendly_name == "run1_Fit"


def test_handle_save_fit_event_names_a_multi_member_fit_after_first_and_last_runs(model):
    fit = make_fit_entry(
        members=[
            make_fit_member("run1", source_uuid="scan-001"),
            make_fit_member("run2", source_uuid="scan-002"),
            make_fit_member("run3", source_uuid="scan-003"),
        ]
    )

    received = []
    EventBroker().register(AddFitEvent, received.append)
    EventBroker().publish(make_save_fit_event(fit))

    assert received[0].friendly_name == "run1-run3_Fit"
    assert model.tavi_data.fits[fit.uuid].name == "run1-run3_Fit"


def test_handle_save_fit_event_does_not_reannounce_a_refit(model):
    """Refitting a fit already in the project (same uuid) must not add it to the tree a second time."""
    fit = make_fit_entry()
    EventBroker().publish(make_save_fit_event(fit))

    received = []
    EventBroker().register(AddFitEvent, received.append)
    EventBroker().publish(make_save_fit_event(fit))

    assert received == []


def test_sync_fit_event_alone_saves_nothing(model):
    """A recompute only syncs the UI - the project is written by SaveFitEvent alone."""
    fit = make_fit_entry()
    received = []
    EventBroker().register(AddFitEvent, received.append)

    EventBroker().publish(SyncFitEvent(fit_uuid=fit.uuid, outcomes=[make_outcome(m) for m in fit.members]))

    assert fit.uuid not in model.tavi_data.fits
    assert received == []


def test_get_fits_handle_is_the_live_fits_dict(model):
    assert model.get_fits_handle() is model.tavi_data.fits


def test_handle_save_fit_event_merges_a_partial_outcome_keeping_other_members(model):
    """Refitting one series of a multi-scan fit must replace only that member, not drop the rest."""
    first = make_fit_member("run1", source_uuid="scan-001")
    second = make_fit_member("run2", source_uuid="scan-002")
    fit = make_fit_entry(members=[first, second])
    EventBroker().publish(make_save_fit_event(fit))

    refit = second.model_copy(update={"range_max": "5"})
    EventBroker().publish(make_save_fit_event(fit, members=[refit]))

    stored = model.tavi_data.fits[fit.uuid]
    assert [m.source_scan_uuid for m in stored.members] == [first.source_scan_uuid, second.source_scan_uuid]
    assert stored.members[0].range_max == "10"
    assert stored.members[1].range_max == "5"
    assert stored.name == "run1-run2_Fit"


def test_handle_save_fit_event_does_not_cache_the_curve(model):
    """TAVI must not cache the actual fitted data points - only the fit's uuid-keyed spec is stored."""
    fit = make_fit_entry()

    EventBroker().publish(make_save_fit_event(fit))

    stored = model.tavi_data.fits[fit.uuid]
    for obj in (stored, *stored.members):
        assert not hasattr(obj, "best_fit")
        assert not hasattr(obj, "curve")
        assert not hasattr(obj, "x")


# ---------------------------------------------------------------------------
# fit member undo/redo
# ---------------------------------------------------------------------------


def save_refits(fit, *range_maxes):
    """Save ``fit`` once per ``range_max``, each a refit of its first member - the "dialing in" loop."""
    member = fit.members[0]
    for range_max in range_maxes:
        EventBroker().publish(make_save_fit_event(fit, members=[member.model_copy(update={"range_max": range_max})]))


def undo(model, fit, source_uuid="scan-001"):
    model.undo_fit_member(fit.uuid, UUID(value=source_uuid))


def redo(model, fit, source_uuid="scan-001"):
    model.redo_fit_member(fit.uuid, UUID(value=source_uuid))


def stored_range_max(model, fit, index=0):
    return model.tavi_data.fits[fit.uuid].members[index].range_max


def test_first_save_publishes_history_with_nothing_to_undo(model):
    fit = make_fit_entry()
    received = []
    EventBroker().register(SyncFitHistoryEvent, received.append)

    EventBroker().publish(make_save_fit_event(fit))

    assert [(e.source_scan_uuid, e.can_undo, e.can_redo) for e in received] == [(UUID(value="scan-001"), False, False)]


def test_refit_makes_the_member_undoable(model):
    fit = make_fit_entry()
    received = []
    EventBroker().register(SyncFitHistoryEvent, received.append)

    save_refits(fit, "1", "2")

    assert (received[-1].can_undo, received[-1].can_redo) == (True, False)


def test_undo_restores_the_previous_member_and_redo_reapplies_it(model):
    fit = make_fit_entry()
    save_refits(fit, "1", "2")

    undo(model, fit)
    assert stored_range_max(model, fit) == "1"

    redo(model, fit)
    assert stored_range_max(model, fit) == "2"


def test_undo_publishes_history_restored_then_recompute_of_that_member_only(model):
    first, second = make_fit_member("run1", source_uuid="scan-001"), make_fit_member("run2", source_uuid="scan-002")
    fit = make_fit_entry(members=[first, second])
    EventBroker().publish(make_save_fit_event(fit))
    save_refits(fit, "5")

    calls = []
    EventBroker().register(SyncFitHistoryEvent, lambda e: calls.append(("history", e.can_undo, e.can_redo)))
    EventBroker().register(RestoreFitMemberEvent, lambda e: calls.append(("restored", e.source_scan_uuid)))
    EventBroker().register(RecomputeFitEvent, lambda e: calls.append(("recompute", e.fits[0].members)))
    undo(model, fit)

    assert calls[0] == ("history", False, True)
    assert calls[1] == ("restored", first.source_scan_uuid)
    assert calls[2][0] == "recompute"
    assert [m.source_scan_uuid for m in calls[2][1]] == [first.source_scan_uuid]
    assert calls[2][1][0].range_max == "10"


def test_undo_leaves_other_members_alone(model):
    first, second = make_fit_member("run1", source_uuid="scan-001"), make_fit_member("run2", source_uuid="scan-002")
    fit = make_fit_entry(members=[first, second])
    EventBroker().publish(make_save_fit_event(fit))
    EventBroker().publish(make_save_fit_event(fit, members=[second.model_copy(update={"range_max": "7"})]))
    save_refits(fit, "5")

    undo(model, fit)

    assert stored_range_max(model, fit, 0) == "10"
    assert stored_range_max(model, fit, 1) == "7"


def test_undo_with_nothing_to_undo_publishes_nothing(model):
    fit = make_fit_entry()
    EventBroker().publish(make_save_fit_event(fit))
    received = []
    EventBroker().register(RecomputeFitEvent, received.append)

    undo(model, fit)
    undo(model, make_fit_entry(uuid_val="unknown-fit"))

    assert received == []


def test_a_failed_previous_fit_is_not_an_undo_step(model):
    fit = make_fit_entry()
    failed = fit.members[0].model_copy(update={"result": None})
    EventBroker().publish(SaveFitEvent(fit_uuid=fit.uuid, members=[failed]))
    received = []
    EventBroker().register(SyncFitHistoryEvent, received.append)

    save_refits(fit, "1")

    assert received[-1].can_undo is False


def test_removing_a_fit_forgets_its_history(model):
    fit = make_fit_entry()
    save_refits(fit, "1", "2")

    model.remove_items([fit.uuid])

    assert not model._fit_history.can_undo((fit.uuid, UUID(value="scan-001")))


def test_focus_event_clears_focus_before_routing(model):
    """Subscribers must let go of the old selection before the new one's chain (here FocusFitEvent) reaches them."""
    fit = make_fit_entry()
    model.tavi_data.fits[fit.uuid] = fit
    call_order = []
    EventBroker().register(ClearFocusEvent, lambda e: call_order.append("clear"))
    EventBroker().register(FocusFitEvent, lambda e: call_order.append("focus"))

    EventBroker().publish(FocusEvent(ids=[fit.uuid]))

    assert call_order == ["clear", "focus"]


# ---------------------------------------------------------------------------
# ApplyFilterEvent / ClearFilterEvent
# ---------------------------------------------------------------------------


def make_numbered_scan(uuid_val: str, scan_number: str) -> RawScan:
    return make_raw_scan(uuid_val).model_copy(update={"metadata": ScanMetadata(data={"scan": scan_number})})


def make_scan_filter(operator=FilterOperator.GREATER, value="1") -> ScanFilter:
    return ScanFilter(
        name="Filter", criteria=[FilterCriterion(scope=FilterScope.META, key="scan", operator=operator, value=value)]
    )


def store_numbered_scans(model, count=3):
    for n in range(1, count + 1):
        scan = make_numbered_scan(f"s{n}", str(n))
        model.tavi_data.raw_scans[scan.uuid] = scan


def record_listing(model):
    """Record, in order, the focus clears and raw scan listing events the model publishes."""
    received = []
    for event_type in (ClearFocusEvent, ClearRawScansEvent, AddRawScanEvent, FocusEvent):
        EventBroker().register(event_type, received.append)
    return received


def listed_uuids(received):
    return [e.uuid for e in received if isinstance(e, AddRawScanEvent)]


def test_apply_filter_event_clears_focus_and_listing_then_lists_passing_scans(model):
    store_numbered_scans(model)
    received = record_listing(model)

    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter()))

    assert [type(e) for e in received] == [ClearFocusEvent, ClearRawScansEvent, AddRawScanEvent, AddRawScanEvent]
    assert listed_uuids(received) == [UUID(value="s2"), UUID(value="s3")]


def test_apply_filter_clears_focus_when_filtered(model: TaviProjectModel):
    store_numbered_scans(model)
    received = record_listing(model)
    model._last_focused_items = [UUID(value="s1")]

    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter()))

    assert [type(e) for e in received] == [ClearFocusEvent, ClearRawScansEvent, AddRawScanEvent, AddRawScanEvent]
    assert listed_uuids(received) == [UUID(value="s2"), UUID(value="s3")]


def test_apply_filter_ignores_focus_when_not_filtered(model: TaviProjectModel):
    store_numbered_scans(model)
    received = record_listing(model)
    model._last_focused_items = [UUID(value="s2")]

    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter()))

    assert [type(e) for e in received] == [ClearRawScansEvent, AddRawScanEvent, AddRawScanEvent]
    assert listed_uuids(received) == [UUID(value="s2"), UUID(value="s3")]


def test_apply_filter_event_keeps_every_scan_in_the_project(model):
    store_numbered_scans(model)

    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter()))

    assert len(model.tavi_data.raw_scans) == 3


def test_apply_filter_events_narrow_together_until_cleared(model):
    store_numbered_scans(model)
    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter(FilterOperator.GREATER, "1")))
    received = record_listing(model)

    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter(FilterOperator.LESS, "3")))

    assert listed_uuids(received) == [UUID(value="s2")]


def test_clear_filter_event_relists_every_scan(model):
    store_numbered_scans(model)
    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter()))
    received = record_listing(model)

    EventBroker().publish(ClearFilterEvent())

    assert [type(e) for e in received[:2]] == [ClearFocusEvent, ClearRawScansEvent]
    assert listed_uuids(received) == [UUID(value=f"s{n}") for n in range(1, 4)]
    assert model._applied_filters == []


def test_relisted_scan_carries_its_name_and_path(model):
    store_numbered_scans(model, count=1)
    received = record_listing(model)

    EventBroker().publish(ClearFilterEvent())

    scan = model.tavi_data.raw_scans[UUID(value="s1")]
    assert received[-1] == AddRawScanEvent(
        uuid=scan.uuid, friendly_name=scan.tavimeta.friendly_name, friendly_path=scan.tavimeta.friendly_path
    )


def test_load_while_filtered_stores_every_scan_but_lists_only_passing_ones(model):
    EventBroker().publish(ApplyFilterEvent(filter=make_scan_filter()))
    model.raw_scan_load_controller = MagicMock()
    scans = [make_numbered_scan("s1", "1"), make_numbered_scan("s2", "2")]
    model.raw_scan_load_controller.load_folder.return_value = scans
    received = record_listing(model)

    model.load_raw_scan_from_folder("/some/folder")

    assert set(model.tavi_data.raw_scans) == {UUID(value="s1"), UUID(value="s2")}
    assert [type(e) for e in received] == [AddRawScanEvent]
    assert listed_uuids(received) == [UUID(value="s2")]


# ---------------------------------------------------------------------------
# Group fit summaries
# ---------------------------------------------------------------------------


def test_save_fit_summary_stores_it_beside_the_fits(model):
    summary = make_fit_summary()

    EventBroker().publish(SaveFitSummaryEvent(summary=summary))

    assert model.tavi_data.fits[summary.uuid] == summary


def test_save_fit_summary_lists_it_under_fits(model):
    summary = make_fit_summary()
    received = []
    EventBroker().register(AddFitEvent, received.append)

    EventBroker().publish(SaveFitSummaryEvent(summary=summary))

    assert [(e.uuid, e.friendly_name) for e in received] == [(summary.uuid, "peak1 center vs temp")]


def test_focusing_a_fit_summary_publishes_it_and_nothing_to_recompute(model):
    summary = make_fit_summary()
    model.tavi_data.fits[summary.uuid] = summary
    received = []
    for event_type in (ClearFocusEvent, FocusFitEvent, RecomputeFitEvent, FocusPlotEvent, FocusFitSummaryEvent):
        EventBroker().register(event_type, received.append)

    EventBroker().publish(FocusEvent(ids=[summary.uuid]))

    assert [type(e) for e in received] == [ClearFocusEvent, FocusFitSummaryEvent]
    assert received[1].summaries == [summary]


def test_removing_a_summarys_source_scan_keeps_the_summary(model):
    scan = make_raw_scan()
    summary = make_fit_summary()
    model.tavi_data.raw_scans[scan.uuid] = scan
    model.tavi_data.fits[summary.uuid] = summary

    model.remove_items([scan.uuid])

    assert summary.uuid in model.tavi_data.fits


def test_rename_item_renames_a_fit_summary(model):
    summary = make_fit_summary()
    model.tavi_data.fits[summary.uuid] = summary

    response = model.rename_item(summary.uuid, "center trend")

    assert response.code == ResponseCode.OK
    assert model.tavi_data.fits[summary.uuid].name == "center trend"
