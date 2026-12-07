"""Tests for DataFilePresenter."""

from unittest.mock import MagicMock

import numpy as np
import pytest

from tavi.frontend.presenter.data_file_presenter import DataFilePresenter, combine_summary
from tavi.frontend.view.data_file_view import DataFileView
from tavi.library.data.combine_recipe import (
    AppendSettings,
    CombineRecipe,
    EqualStepSettings,
    HistogramSettings,
    ToleranceSettings,
    sources_in_order,
)
from tavi.library.data.fit_entry import FitSummary, FitSummaryPoint
from tavi.library.data.normalization import Normalization
from tavi.library.data.plot import PlotSeries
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
from tavi.meta.event.type.model_event import RemoveFitEvent, RemoveProcessedScanEvent
from tavi.meta.event.type.presenter_event import (
    ClearFocusEvent,
    FocusFitSummaryEvent,
    FocusHistogramEvent,
    SyncStageEvent,
)


def make_scan(uuid_val="scan-001", data=None, metadata=None) -> RawScan:
    if data is None:
        data = {"qh": [1.0, 2.0], "en": [3.0, 4.0]}
    if metadata is None:
        metadata = ScanMetadata(
            data={"scan": "1"},
            categories={"ORNL Metadata": ["scan"]},
        )
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data=data),
        metadata=metadata,
        tavimeta=TaviMetadata(default_axis=("qh", "en"), friendly_name="test_scan", friendly_path="/exp1"),
        prov=Provenance(raw_file="scan.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_series(uuid_val="scan-001") -> PlotSeries:
    return PlotSeries(
        source_scan_uuid=UUID(value=uuid_val),
        scan_name="test_scan",
        normalized_by=None,
        x_name="qh",
        y_name="en",
        error_name="err",
    )


def make_stage_event(*scans: RawScan) -> SyncStageEvent:
    """A ``SyncStageEvent`` staging one series per scan, in order - the first leads."""
    return SyncStageEvent(
        series=[make_series(scan.uuid.value) for scan in scans], scans={scan.uuid: scan for scan in scans}
    )


@pytest.fixture
def presenter(qtbot):
    p = DataFilePresenter()
    qtbot.addWidget(p._view)
    return p


def test_init_view_is_data_file_view(presenter):
    assert isinstance(presenter._view, DataFileView)


def test_init_registers_clear_focus_and_sync_stage(presenter):
    broker = EventBroker()
    assert presenter.handle_clear_focus in broker.registry[ClearFocusEvent]
    assert presenter.handle_sync_stage in broker.registry[SyncStageEvent]


# ---------------------------------------------------------------------------
# handle_sync_stage
# ---------------------------------------------------------------------------


def test_sync_stage_populates_columns_from_the_lead_scan(presenter):
    scan = make_scan(data={"qh": [1.0, 2.0], "en": [3.0, 4.0]})
    presenter._view.populate_columns = MagicMock()

    presenter.handle_sync_stage(make_stage_event(scan))

    presenter._view.populate_columns.assert_called_once_with(scan.data.data)


def test_sync_stage_populates_variables_with_column_names(presenter):
    scan = make_scan(data={"qh": [1.0], "en": [2.0]})
    presenter._view.populate_variables = MagicMock()

    presenter.handle_sync_stage(make_stage_event(scan))

    args = presenter._view.populate_variables.call_args.args
    assert set(args[0]) == {"qh", "en"}


def test_sync_stage_populates_metadata_by_category(presenter):
    metadata = ScanMetadata(
        data={"scan": "1", "proposal": "9865"},
        categories={"ORNL Metadata": ["scan", "proposal"]},
    )
    scan = make_scan(metadata=metadata)
    presenter._view.populate_metadata = MagicMock()

    presenter.handle_sync_stage(make_stage_event(scan))

    presenter._view.populate_metadata.assert_called_once_with(metadata.by_category())


def test_sync_stage_shows_only_the_lead_scan(presenter):
    scan1 = make_scan(uuid_val="scan-001", data={"qh": [1.0]})
    scan2 = make_scan(uuid_val="scan-002", data={"qh": [2.0]})
    presenter._view.populate_columns = MagicMock()

    presenter.handle_sync_stage(make_stage_event(scan1, scan2))

    presenter._view.populate_columns.assert_called_once_with(scan1.data.data)


def test_sync_stage_sets_title_from_friendly_name(presenter):
    received = []
    presenter._view.title_changed.connect(received.append)

    presenter.handle_sync_stage(make_stage_event(make_scan()))

    assert received == ["Data File (test_scan)"]


def test_sync_stage_with_nothing_staged_clears_view(presenter):
    presenter._view.clear_data = MagicMock()

    presenter.handle_sync_stage(SyncStageEvent(series=[]))

    presenter._view.clear_data.assert_called_once()


def test_sync_stage_via_event_broker(presenter):
    presenter._view.populate_columns = MagicMock()

    EventBroker().publish(make_stage_event(make_scan()))

    presenter._view.populate_columns.assert_called_once()


# ---------------------------------------------------------------------------
# handle_clear_focus
# ---------------------------------------------------------------------------


def test_clear_focus_clears_view_and_resets_title(presenter):
    presenter._view.clear_data = MagicMock()
    received = []
    presenter._view.title_changed.connect(received.append)

    EventBroker().publish(ClearFocusEvent())

    presenter._view.clear_data.assert_called_once()
    assert received == ["Data File"]


# ---------------------------------------------------------------------------
# Group fit summaries
# ---------------------------------------------------------------------------


def make_fit_summary(uuid_val="summary-001") -> FitSummary:
    points = [
        FitSummaryPoint(source_scan_uuid=UUID(value="s0"), scan_name="s0", x=10.0, x_err=0.5, y=1.0, y_err=0.1),
        FitSummaryPoint(source_scan_uuid=UUID(value="s1"), scan_name="s1", x=20.0, x_err=0.4, y=1.5, y_err=None),
    ]
    return FitSummary(
        uuid=UUID(value=uuid_val), name="peak1 center vs temp", x_label="temp", y_label="peak1 center", points=points
    )


def test_fit_summary_focus_shows_the_first_summary(presenter, qtbot):
    with qtbot.waitSignal(presenter._view.fit_summary_focus_changed, timeout=1000) as blocker:
        EventBroker().publish(FocusFitSummaryEvent(summaries=[make_fit_summary(), make_fit_summary("summary-002")]))

    assert blocker.args[0].uuid == UUID(value="summary-001")
    assert presenter._view.data_table.horizontalHeaderItem(1).text() == "temp"


def test_removing_the_shown_summary_empties_the_tab(presenter, qtbot):
    EventBroker().publish(FocusFitSummaryEvent(summaries=[make_fit_summary()]))

    with qtbot.waitSignal(presenter._view.scan_focus_changed, timeout=1000) as blocker:
        EventBroker().publish(RemoveFitEvent(uuid=UUID(value="summary-001")))

    assert blocker.args[0] is None
    assert presenter._view.data_table.columnCount() == 0


def test_removing_another_fit_keeps_the_summary(presenter, qtbot):
    EventBroker().publish(FocusFitSummaryEvent(summaries=[make_fit_summary()]))

    with qtbot.assertNotEmitted(presenter._view.scan_focus_changed):
        EventBroker().publish(RemoveFitEvent(uuid=UUID(value="fit-001")))


def test_clear_focus_forgets_the_shown_summary(presenter, qtbot):
    EventBroker().publish(FocusFitSummaryEvent(summaries=[make_fit_summary()]))
    EventBroker().publish(ClearFocusEvent())

    with qtbot.assertNotEmitted(presenter._view.scan_focus_changed):
        EventBroker().publish(RemoveFitEvent(uuid=UUID(value="summary-001")))


# ---------------------------------------------------------------------------
# Combined scans and 2D maps
# ---------------------------------------------------------------------------

SOURCE_A = UUID(value="scan-001")
SOURCE_B = UUID(value="scan-002")
NAMES = {SOURCE_A: "HB1A_scan0001", SOURCE_B: "HB1A_scan0002"}


def make_recipe(settings=None, columns=("qh", "detector", "monitor")) -> CombineRecipe:
    if settings is None:
        settings = ToleranceSettings(tol=0.05)
    return CombineRecipe(sources=sources_in_order([SOURCE_A, SOURCE_B]), columns=list(columns), settings=settings)


def make_combined_scan(uuid_val="combined-001", recipe=None) -> ProcessedScan:
    return ProcessedScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0], "detector": [3.0, 4.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "detector"),
            friendly_name="scan1+scan2",
            friendly_path="",
            normalization=Normalization(column="monitor", value=10000),
        ),
        prov=Provenance(raw_file="", contributing_scans={SOURCE_A: 1, SOURCE_B: 1}),
        recipe=make_recipe() if recipe is None else recipe,
    )


def make_histogram(uuid_val="hist-001") -> HistogramData:
    return HistogramData(
        uuid=UUID(value=uuid_val),
        data=ScanData(),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "en"),
            friendly_name="scan1+scan2_hist",
            friendly_path="",
            normalization=Normalization(column="monitor"),
        ),
        prov=Provenance(raw_file="", contributing_scans={SOURCE_A: 1, SOURCE_B: 1}),
        intensity_name="detector",
        x_edges=np.array([0.5, 1.5, 2.5]),
        y_edges=np.array([-0.5, 0.5, 1.5]),
        x_centers=np.array([1.0, 2.0]),
        y_centers=np.array([0.0, 1.0]),
        intensity=np.array([[4.0, np.nan], [np.nan, 9.0]]),
        error=np.array([[2.0, np.nan], [np.nan, 3.0]]),
        counts=np.array([[1, 0], [0, 1]]),
        norm_sums=np.ones((2, 2)),
        recipe=make_recipe(
            HistogramSettings(x_edges=[0.5, 1.5, 2.5], y_edges=[-0.5, 0.5, 1.5]),
            columns=("qh", "en", "detector", "monitor"),
        ),
    )


def metadata_tabs(view) -> list[str]:
    return [view.meta_tabs.tabText(i) for i in range(view.meta_tabs.count())]


def test_combine_summary_lists_mode_settings_normalization_columns_and_sources():
    assert combine_summary(make_combined_scan(), NAMES) == {
        "mode": "Tolerance rebin",
        "tolerance": 0.05,
        "normalization": "per 10000 monitor",
        "columns": "qh, detector, monitor",
        "source 1": "HB1A_scan0001",
        "source 2": "HB1A_scan0002",
    }


def test_combine_summary_of_an_append_has_no_weighting():
    scan = make_combined_scan(recipe=make_recipe(AppendSettings(), columns=("qh", "detector")))

    summary = combine_summary(scan, NAMES)

    assert summary["mode"] == "Append"
    assert "normalization" not in summary


def test_combine_summary_says_an_edge_left_out_is_read_off_the_data():
    scan = make_combined_scan(recipe=make_recipe(EqualStepSettings(step=0.1, start=0.0)))

    summary = combine_summary(scan, NAMES)

    assert (summary["step"], summary["start"], summary["stop"]) == (0.1, 0.0, "from data")


def test_combine_summary_describes_a_histograms_grid():
    summary = combine_summary(make_histogram(), NAMES)

    assert summary["mode"] == "2D histogram"
    assert summary["x bins"] == "2 bins, 0.5 to 2.5"


def test_combine_summary_shows_a_removed_source_by_uuid():
    summary = combine_summary(make_combined_scan(), {SOURCE_A: "HB1A_scan0001"})

    assert summary["source 2"] == "scan-002 (removed)"


def test_sync_stage_of_a_combined_scan_shows_its_values_and_a_combine_tab(presenter):
    scan = make_combined_scan()

    presenter.handle_sync_stage(
        SyncStageEvent(series=[make_series(scan.uuid.value)], scans={scan.uuid: scan}, origin_names=NAMES)
    )

    view = presenter._view
    assert [view.data_table.horizontalHeaderItem(i).text() for i in range(2)] == ["qh", "detector"]
    assert metadata_tabs(view) == ["Combine"]
    combine_tab = view.meta_tabs.widget(0)
    rows = {combine_tab.item(r, 0).text(): combine_tab.item(r, 1).text() for r in range(combine_tab.rowCount())}
    assert rows["source 1"] == "HB1A_scan0001"
    assert rows["tolerance"] == "0.05"


def test_histogram_focus_shows_one_row_per_bin_and_a_combine_tab(presenter, qtbot):
    with qtbot.waitSignal(presenter._view.histogram_focus_changed, timeout=1000):
        EventBroker().publish(FocusHistogramEvent(histograms=[make_histogram()], origin_names=NAMES))

    view = presenter._view
    assert view.data_table.rowCount() == 4
    assert view.data_table.horizontalHeaderItem(2).text() == "detector"
    assert metadata_tabs(view) == ["Combine"]


def test_removing_the_shown_histogram_empties_the_tab(presenter, qtbot):
    EventBroker().publish(FocusHistogramEvent(histograms=[make_histogram()]))

    with qtbot.waitSignal(presenter._view.scan_focus_changed, timeout=1000) as blocker:
        EventBroker().publish(RemoveProcessedScanEvent(uuid=UUID(value="hist-001")))

    assert blocker.args[0] is None
    assert presenter._view.data_table.columnCount() == 0


def test_removing_another_combined_scan_keeps_the_histogram(presenter, qtbot):
    EventBroker().publish(FocusHistogramEvent(histograms=[make_histogram()]))

    with qtbot.assertNotEmitted(presenter._view.scan_focus_changed):
        EventBroker().publish(RemoveProcessedScanEvent(uuid=UUID(value="combined-001")))
