"""Tests for DataFilePresenter."""

from unittest.mock import MagicMock

import numpy as np
import pytest

from tavi.frontend.presenter.data_file_presenter import DataFilePresenter
from tavi.frontend.view.data_file_view import DataFileView
from tavi.library.data.combine_recipe import CombineRecipe, HistogramSettings, ToleranceSettings, sources_in_order
from tavi.library.data.combine_request import (
    REQUEST_CATEGORY,
    AxisGrid,
    CombineRequest,
    HistogramGridRequest,
    ToleranceRequest,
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
NAMES = ["HB1A_scan0001", "HB1A_scan0002"]
TOLERANCE = ToleranceRequest(tol=0.05, normalization=Normalization(column="monitor", value=10000))


def make_request_metadata(settings=TOLERANCE, x_axis="qh", y_axis="detector") -> ScanMetadata:
    """The metadata CombineModel files on a result: the request it ran, with its sources' names."""
    request = CombineRequest(source_scan_uuids=[SOURCE_A, SOURCE_B], x_axis=x_axis, y_axis=y_axis, settings=settings)
    return request.as_metadata(NAMES)


def make_recipe(settings=None, columns=("qh", "detector", "monitor")) -> CombineRecipe:
    if settings is None:
        settings = ToleranceSettings(tol=0.05)
    return CombineRecipe(sources=sources_in_order([SOURCE_A, SOURCE_B]), columns=list(columns), settings=settings)


def make_combined_scan(uuid_val="combined-001", recipe=None) -> ProcessedScan:
    return ProcessedScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0], "detector": [3.0, 4.0]}),
        metadata=make_request_metadata(),
        tavimeta=TaviMetadata(default_axis=("qh", "detector"), friendly_name="scan1+scan2", friendly_path=""),
        prov=Provenance(raw_file="", contributing_scans={SOURCE_A: 1, SOURCE_B: 1}),
        recipe=make_recipe() if recipe is None else recipe,
    )


def make_histogram(uuid_val="hist-001") -> HistogramData:
    return HistogramData(
        uuid=UUID(value=uuid_val),
        data=ScanData(),
        metadata=make_request_metadata(
            HistogramGridRequest(
                z_axis="detector", normalization=Normalization(column="monitor"), x=AxisGrid(step=1.0)
            ),
            y_axis="en",
        ),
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


def metadata_rows(view, tab=0) -> dict[str, str]:
    table = view.meta_tabs.widget(tab)
    return {table.item(row, 0).text(): table.item(row, 1).text() for row in range(table.rowCount())}


def test_sync_stage_of_a_combined_scan_shows_its_values_and_its_request(presenter):
    scan = make_combined_scan()

    presenter.handle_sync_stage(SyncStageEvent(series=[make_series(scan.uuid.value)], scans={scan.uuid: scan}))

    view = presenter._view
    assert [view.data_table.horizontalHeaderItem(i).text() for i in range(2)] == ["qh", "detector"]
    assert metadata_tabs(view) == [REQUEST_CATEGORY]
    rows = metadata_rows(view)
    assert rows["source_scan_names"] == str(NAMES)
    assert rows["tol"] == "0.05"


def test_histogram_focus_shows_one_row_per_bin_and_its_request(presenter, qtbot):
    with qtbot.waitSignal(presenter._view.histogram_focus_changed, timeout=1000):
        EventBroker().publish(FocusHistogramEvent(histograms=[make_histogram()]))

    view = presenter._view
    assert view.data_table.rowCount() == 4
    assert view.data_table.horizontalHeaderItem(2).text() == "detector"
    assert metadata_tabs(view) == [REQUEST_CATEGORY]
    assert metadata_rows(view)["x.step"] == "1.0"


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
