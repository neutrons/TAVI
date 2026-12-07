import unittest

from tavi.backend.model.plot_model import PlotModel
from tavi.library.data.combine_recipe import AppendSettings, CombineRecipe, sources_in_order
from tavi.library.data.normalization import Normalization
from tavi.library.data.plot import Plot, PlotFields, PlotSeries
from tavi.library.data.scan import UUID, ProcessedScan, Provenance, RawScan, ScanData, ScanMetadata, TaviMetadata
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.exception_event import ReportErrorEvent
from tavi.meta.event.type.model_event import RemoveProcessedScanEvent, RemoveRawScanEvent
from tavi.meta.event.type.presenter_event import (
    ClearFocusEvent,
    ClearStageEvent,
    FocusFitEvent,
    FocusPlotEvent,
    FocusProcessedScanEvent,
    FocusRawScanEvent,
    SavePlotEvent,
    StageSeriesEvent,
    SyncPlotEvent,
    SyncStageEvent,
)


def make_plot_fields(**overrides) -> PlotFields:
    defaults = dict(
        y_axis="",
        x_axis="",
        rebin_mode="none",
        rebin_start="0",
        rebin_stop="2",
        rebin_step="0.02",
        preset_type="none",
        preset_channel="",
        preset_value="1",
    )
    defaults.update(overrides)
    return PlotFields(**defaults)


def make_raw_scan(
    x_col="qh",
    x_vals=None,
    y_col="en",
    y_vals=None,
    norm=Normalization(column="monitor", value=1.0),
    uuid_val="scan-001",
) -> RawScan:
    if x_vals is None:
        x_vals = [1.0, 2.0, 3.0]
    if y_vals is None:
        y_vals = [1.0, 2.0, 3.0]
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={x_col: x_vals, y_col: y_vals}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=(x_col, y_col),
            normalization=norm,
            friendly_name="test_scan",
            friendly_path="/test_path",
        ),
        prov=Provenance(raw_file="scan0001.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_series(scan: RawScan) -> PlotSeries:
    return PlotSeries(
        source_scan_uuid=scan.uuid,
        scan_name=scan.tavimeta.friendly_name,
        normalized_by=None,
        x_name="qh",
        y_name="en",
        error_name="error",
    )


class TestPlotModel(unittest.TestCase):
    def setUp(self):
        self.broker = EventBroker()
        self.raw_scans = {}
        self.model = PlotModel(plots=[], raw_scans=self.raw_scans)

    def tearDown(self):
        pass

    def _stage(self, *uuids):
        self.broker.publish(StageSeriesEvent(source_scan_uuids=list(uuids)))

    def _stage_all(self):
        self._stage(*self.model._focused_uuids())

    def test_registers_raw_scan_focus_event_handler(self):
        assert FocusRawScanEvent in self.broker.registry
        assert len(self.broker.registry[FocusRawScanEvent]) == 1

    def test_raw_scan_focus_event_empty_scans_is_noop(self):
        """No scan selected: must not IndexError, and must not publish a FocusPlotEvent."""
        received_events: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received_events.append)

        self.broker.publish(FocusRawScanEvent(scans=[]))

        assert len(received_events) == 0
        assert self.model._last_plots == []

    def test_raw_scan_focus_event_publishes_focus_plot_event(self):
        received_events: list[FocusPlotEvent] = []

        self.broker.register(FocusPlotEvent, received_events.append)
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert len(received_events) == 1
        assert isinstance(received_events[0], FocusPlotEvent)

    def test_plot_has_single_series_with_correct_scan_name(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert len(received[0].plots[0].series) == 1
        assert received[0].plots[0].series[0].scan_name == "test_scan"

    def test_plot_series_points_at_source_scan(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan(x_col="qh")
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        series = received[0].plots[0].series[0]
        assert series.source_scan_uuid == scan.uuid
        assert series.x_name == "qh"

    def test_plot_normalized_by_not_applied_by_default_even_when_tavimeta_has_normalization(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan(norm=Normalization(column="detector", value=1.0))
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert received[0].plots[0].series[0].normalized_by is None

    def test_plot_normalized_by_none_when_no_normalization(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan(norm=None)
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert received[0].plots[0].series[0].normalized_by is None

    def test_all_focused_scans_processed(self):
        """Multiple focused runs each get their own single-series preview plot."""
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan1 = make_raw_scan(x_col="qh", x_vals=[1.0], uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qh", x_vals=[99.0], uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.broker.publish(FocusRawScanEvent(scans=[scan1, scan2]))

        assert len(received[0].plots) == 2
        assert [p.series[0].source_scan_uuid for p in received[0].plots] == [scan1.uuid, scan2.uuid]
        assert all(len(p.series) == 1 for p in received[0].plots)

    def test_all_focused_scans_referenced_in_scan_snapshot(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan1 = make_raw_scan(uuid_val="scan-001")
        scan2 = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.broker.publish(FocusRawScanEvent(scans=[scan1, scan2]))

        assert set(received[0].scans.keys()) == {scan1.uuid, scan2.uuid}

    def test_update_fields_applies_to_every_focused_run(self):
        scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan1, scan2]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        assert response.code.name == "OK"
        assert len(received[0].plots) == 2
        assert all(p.series[0].x_name == "en" and p.series[0].y_name == "qh" for p in received[0].plots)

    def test_update_fields_rejects_whole_batch_when_one_run_lacks_the_column(self):
        """Runs with different column vocabularies: an invalid edit must not partially apply."""
        scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qk", y_col="ei", uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan1, scan2]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="en"))

        assert response.code.name == "OK"
        assert len(received) == 0

    def test_update_fields_with_one_staged_series_only_updates_that_series(self):
        scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan1, scan2]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage(scan1.uuid)

        response = self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        assert response.code.name == "OK"
        updated_series = {s.source_scan_uuid: s for p in received[0].plots for s in p.series}
        assert updated_series[scan1.uuid].x_name == "en"
        assert updated_series[scan1.uuid].y_name == "qh"

    def test_update_fields_with_one_staged_series_leaves_other_plots_untouched(self):
        scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan1, scan2]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage(scan1.uuid)

        self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        updated_series = {s.source_scan_uuid: s for p in received[0].plots for s in p.series}
        assert updated_series[scan2.uuid].x_name == "qh"
        assert updated_series[scan2.uuid].y_name == "en"

    def test_update_fields_with_one_staged_series_leaves_sibling_series_in_the_same_plot_untouched(self):
        """A single saved plot's series can be edited individually - its siblings must stay as-is."""
        scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        fused = self.model._preview_plot_for_scan(scan1).model_copy(
            update={
                "series": [
                    self.model._preview_plot_for_scan(scan1).series[0],
                    self.model._preview_plot_for_scan(scan2).series[0],
                ]
            }
        )
        self.model._last_plots = [fused]

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage(scan1.uuid)

        self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        updated_series = {s.source_scan_uuid: s for p in received[0].plots for s in p.series}
        assert updated_series[scan1.uuid].x_name == "en"
        assert updated_series[scan2.uuid].x_name == "qh"

    def test_update_fields_with_one_staged_series_invalid_column_only_blocks_that_series(self):
        """An invalid edit targeted at one series must not silently fall back to the other run's columns."""
        scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-001")
        scan2 = make_raw_scan(x_col="qk", y_col="ei", uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan1, scan2]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage(scan2.uuid)

        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="en"))

        assert response.code.name == "OK"
        assert len(received) == 0

    def test_focus_plot_event_carries_the_referenced_scan(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert received[0].scans[scan.uuid].uuid == scan.uuid

    def test_update_fields_updates_axis_names_on_series(self):
        scan = make_raw_scan(x_col="qh", y_col="en")
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        assert response.code.name == "OK"
        series = received[0].plots[0].series[0]
        assert series.x_name == "en"
        assert series.y_name == "qh"

    def test_a_new_selection_replaces_the_focused_plots(self):
        """A plot focused after a ClearFocusEvent replaces the old selection, so a later edit can't rewrite it."""
        raw_scan = make_raw_scan(uuid_val="scan-001")
        self.raw_scans[raw_scan.uuid] = raw_scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[raw_scan]))

        saved_scan1 = make_raw_scan(x_col="qh", y_col="en", uuid_val="saved-001")
        saved_scan2 = make_raw_scan(x_col="qh", y_col="en", uuid_val="saved-002")
        self.raw_scans[saved_scan1.uuid] = saved_scan1
        self.raw_scans[saved_scan2.uuid] = saved_scan2
        saved_plot = Plot(series=[make_series(saved_scan1), make_series(saved_scan2)])
        self.broker.publish(ClearFocusEvent())
        self.broker.publish(
            FocusPlotEvent(plots=[saved_plot], scans={saved_scan1.uuid: saved_scan1, saved_scan2.uuid: saved_scan2})
        )

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)
        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        assert response.code.name == "OK"
        assert len(received[0].plots) == 1
        updated_uuids = {s.source_scan_uuid for s in received[0].plots[0].series}
        assert updated_uuids == {saved_scan1.uuid, saved_scan2.uuid}

    def test_focus_plot_adds_to_what_is_already_focused(self):
        first = make_raw_scan(uuid_val="scan-001")
        second = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[first.uuid] = first
        self.raw_scans[second.uuid] = second
        self.broker.publish(FocusRawScanEvent(scans=[first]))

        self.broker.publish(FocusPlotEvent(plots=[Plot(series=[make_series(second)])], scans={second.uuid: second}))

        assert self.model._focused_uuids() == [first.uuid, second.uuid]

    def test_a_series_already_focused_is_kept_once(self):
        """A scan picked alongside a saved plot that contains it must not be edited or saved twice."""
        scan = make_raw_scan(uuid_val="scan-001")
        other = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[scan.uuid] = scan
        self.raw_scans[other.uuid] = other
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        saved = Plot(series=[make_series(scan), make_series(other)])
        self.broker.publish(FocusPlotEvent(plots=[saved], scans=dict(self.raw_scans)))

        assert self.model._focused_uuids() == [scan.uuid, other.uuid]

    def test_update_fields_with_nothing_staged_is_noop(self):
        scan = make_raw_scan(x_col="qh", y_col="en")
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))
        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        assert received == []

    def test_update_fields_syncs_the_edited_stage(self):
        scan = make_raw_scan(x_col="qh", y_col="en")
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))
        self._stage(scan.uuid)
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        self.model.update_fields(make_plot_fields(x_axis="en", y_axis="qh"))

        assert received[-1].series[0].x_name == "en"

    def test_update_fields_no_focused_plot_is_noop(self):
        self._stage_all()
        response = self.model.update_fields(make_plot_fields())

        assert response.code.name == "OK"

    def test_update_fields_unknown_column_is_noop(self):
        scan = make_raw_scan(x_col="qh", y_col="en")
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="nonexistent", y_axis="en"))

        assert response.code.name == "OK"
        assert len(received) == 0

    def test_raw_scan_focus_normalized_by_value_not_applied_by_default(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan(norm=Normalization(column="monitor", value=2.5))
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        series = received[0].plots[0].series[0]
        assert series.normalized_by is None
        assert series.normalized_by_value is None

    def test_raw_scan_focus_normalized_by_value_none_when_no_normalization(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        scan = make_raw_scan(norm=None)
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert received[0].plots[0].series[0].normalized_by_value is None

    def test_update_fields_normalize_sets_channel_and_value(self):
        scan = make_raw_scan(x_col="qh", y_col="en", norm=None)
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(
            make_plot_fields(x_axis="qh", y_axis="en", preset_type="normalize", preset_channel="qh", preset_value="3.5")
        )

        assert response.code.name == "OK"
        series = received[0].plots[0].series[0]
        assert series.normalized_by == "qh"
        assert series.normalized_by_value == 3.5

    def test_update_fields_normalize_unknown_channel_is_noop(self):
        scan = make_raw_scan(x_col="qh", y_col="en", norm=None)
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(
            make_plot_fields(
                x_axis="qh", y_axis="en", preset_type="normalize", preset_channel="nonexistent", preset_value="1"
            )
        )

        assert response.code.name == "OK"
        assert len(received) == 0

    def test_update_fields_normalize_invalid_value_is_noop(self):
        scan = make_raw_scan(x_col="qh", y_col="en", norm=None)
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(
            make_plot_fields(
                x_axis="qh", y_axis="en", preset_type="normalize", preset_channel="qh", preset_value="not_a_number"
            )
        )

        assert response.code.name == "OK"
        assert len(received) == 0

    def test_stage_series_syncs_the_staged_series_and_their_scans(self):
        first = make_raw_scan(uuid_val="scan-001")
        second = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[first.uuid] = first
        self.raw_scans[second.uuid] = second
        self.broker.publish(FocusRawScanEvent(scans=[first, second]))
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        self._stage(second.uuid, first.uuid)

        assert [s.source_scan_uuid for s in received[0].series] == [second.uuid, first.uuid]
        assert set(received[0].scans) == {first.uuid, second.uuid}

    def test_stage_series_adds_to_the_stage(self):
        first = make_raw_scan(uuid_val="scan-001")
        second = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[first.uuid] = first
        self.raw_scans[second.uuid] = second
        self.broker.publish(FocusRawScanEvent(scans=[first, second]))
        self._stage(first.uuid)
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        self._stage(second.uuid)

        assert [s.source_scan_uuid for s in received[0].series] == [first.uuid, second.uuid]

    def test_clear_stage_empties_the_stage(self):
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))
        self._stage(scan.uuid)

        self.broker.publish(ClearStageEvent())

        assert self.model._staged_uuids == []

    def test_clear_focus_empties_focus_and_stage(self):
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=[scan]))
        self._stage(scan.uuid)

        self.broker.publish(ClearFocusEvent())

        assert self.model._last_plots == []
        assert self.model._staged_uuids == []

    def test_staging_before_the_plot_arrives_syncs_once_it_does(self):
        """PlotterPresenter stages from its own FocusPlotEvent handler, which may run before this model's."""
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self._stage(scan.uuid)
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        self.broker.publish(FocusRawScanEvent(scans=[scan]))

        assert [s.source_scan_uuid for s in received[-1].series] == [scan.uuid]

    def test_removing_a_staged_scan_syncs_the_smaller_stage(self):
        gone = make_raw_scan(uuid_val="scan-gone")
        kept = make_raw_scan(uuid_val="scan-kept")
        self.raw_scans[gone.uuid] = gone
        self.raw_scans[kept.uuid] = kept
        self.broker.publish(FocusRawScanEvent(scans=[gone, kept]))
        self._stage(gone.uuid, kept.uuid)
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        del self.raw_scans[gone.uuid]
        self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=gone.uuid, raw_scan=gone))

        assert [s.source_scan_uuid for s in received[0].series] == [kept.uuid]

    def test_focus_fit_focuses_its_series_not_already_focused(self):
        from tavi.library.data.fit_entry import FitEntry, FitMember, ParamField, PeakField

        focused = make_raw_scan(uuid_val="scan-001")
        fitted = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[focused.uuid] = focused
        self.raw_scans[fitted.uuid] = fitted
        self.broker.publish(FocusRawScanEvent(scans=[focused]))
        param = ParamField(value="1", fixed=False, minimum="", maximum="")
        members = [
            FitMember(
                series=make_series(scan),
                range_min="0",
                range_max="1",
                background="None",
                background_constant=param,
                peaks=[PeakField(shape="Gaussian", amplitude=param, center=param, fwhm=param)],
            )
            for scan in (focused, fitted)
        ]
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        self.broker.publish(FocusFitEvent(fits=[FitEntry(members=members)], scans=dict(self.raw_scans)))

        assert [s.source_scan_uuid for p in received[0].plots for s in p.series] == [fitted.uuid]
        assert self.model._focused_uuids() == [focused.uuid, fitted.uuid]

    def test_save_focused_plots_no_focused_plot_is_noop(self):
        received: list[SavePlotEvent] = []
        self.broker.register(SavePlotEvent, received.append)

        response = self.model.save_focused_plots()

        assert response.code.name == "OK"
        assert received == []

    def test_save_focused_plots_publishes_save_plot_event(self):
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SavePlotEvent] = []
        self.broker.register(SavePlotEvent, received.append)

        response = self.model.save_focused_plots()

        assert response.code.name == "OK"
        assert len(received) == 1

    def test_save_focused_plots_gets_a_fresh_uuid(self):
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))
        original_uuid = self.model._last_plots[0].uuid

        received: list[SavePlotEvent] = []
        self.broker.register(SavePlotEvent, received.append)

        self.model.save_focused_plots()

        assert received[0].plot.uuid != original_uuid

    def test_save_focused_plots_combines_series_from_every_focused_run(self):
        """
        Multiselect focus (one preview plot per selected scan) must save one plot with all their
        series together - the plotter's "Current Plot" dropdown offers each series individually
        regardless of whether they live in one fused plot or several single-series ones.
        """
        scan1 = make_raw_scan(uuid_val="scan-001")
        scan2 = make_raw_scan(uuid_val="scan-002")
        self.raw_scans[scan1.uuid] = scan1
        self.raw_scans[scan2.uuid] = scan2
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan1, scan2]))

        received: list[SavePlotEvent] = []
        self.broker.register(SavePlotEvent, received.append)

        self.model.save_focused_plots()

        assert len(received) == 1
        saved_sources = [series.source_scan_uuid for series in received[0].plot.series]
        assert saved_sources == [scan1.uuid, scan2.uuid]

    def test_save_focused_plots_two_calls_produce_different_uuids(self):
        scan = make_raw_scan()
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SavePlotEvent] = []
        self.broker.register(SavePlotEvent, received.append)

        self.model.save_focused_plots()
        self.model.save_focused_plots()

        assert received[0].plot.uuid != received[1].plot.uuid

    def test_update_fields_none_preset_type_clears_normalization(self):
        scan = make_raw_scan(x_col="qh", y_col="en", norm=Normalization(column="monitor", value=1.0))
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="en", preset_type="none"))

        assert response.code.name == "OK"
        series = received[0].plots[0].series[0]
        assert series.normalized_by is None
        assert series.normalized_by_value is None

    def test_raw_scan_remove_event_drops_preview_of_removed_scan(self):
        scan = make_raw_scan(uuid_val="scan-gone")
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        del self.raw_scans[scan.uuid]
        self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        assert self.model._last_plots == []

    def test_raw_scan_remove_event_keeps_other_focused_scans(self):
        gone = make_raw_scan(uuid_val="scan-gone")
        kept = make_raw_scan(uuid_val="scan-kept")
        self.raw_scans[gone.uuid] = gone
        self.raw_scans[kept.uuid] = kept
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[gone, kept]))

        del self.raw_scans[gone.uuid]
        self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=gone.uuid, raw_scan=gone))

        sources = [s.source_scan_uuid for p in self.model._last_plots for s in p.series]
        assert sources == [kept.uuid]

    def test_raw_scan_remove_event_syncs_the_remaining_plots(self):
        scan = make_raw_scan(uuid_val="scan-gone")
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        del self.raw_scans[scan.uuid]
        self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        assert len(received) == 1
        assert received[0].plots == []

    def test_raw_scan_remove_event_ignores_scan_not_on_screen(self):
        scan = make_raw_scan(uuid_val="scan-shown")
        self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[scan]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        other_scan = make_raw_scan(uuid_val="scan-elsewhere")
        self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=other_scan.uuid, raw_scan=other_scan))

        assert received == []
        assert len(self.model._last_plots) == 1

    def test_update_fields_after_removal_does_not_raise(self):
        """_last_plots outlives the scans it points at; a stale series would KeyError here."""
        gone = make_raw_scan(uuid_val="scan-gone")
        kept = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-kept")
        self.raw_scans[gone.uuid] = gone
        self.raw_scans[kept.uuid] = kept
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[gone, kept]))

        del self.raw_scans[gone.uuid]
        self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=gone.uuid, raw_scan=gone))

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="en"))

        assert response.code.name == "OK"

    def test_batch_removal_of_several_focused_scans_does_not_raise(self):
        """Removing a folder deletes the whole batch before publishing any per-scan event."""
        a = make_raw_scan(uuid_val="scan-a")
        b = make_raw_scan(uuid_val="scan-b")
        c = make_raw_scan(uuid_val="scan-c")
        for scan in (a, b, c):
            self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[a, b, c]))

        for scan in (a, b, c):
            del self.raw_scans[scan.uuid]
        for scan in (a, b, c):
            self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        assert self.model._last_plots == []

    def test_batch_removal_publishes_a_single_sync_plot_event(self):
        """The first event reconciles everything; the rest of the batch finds nothing to do."""
        a = make_raw_scan(uuid_val="scan-a")
        b = make_raw_scan(uuid_val="scan-b")
        for scan in (a, b):
            self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[a, b]))

        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        for scan in (a, b):
            del self.raw_scans[scan.uuid]
        for scan in (a, b):
            self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        assert len(received) == 1
        assert received[0].plots == []

    def test_batch_removal_keeps_focused_scan_outside_the_batch(self):
        gone_a = make_raw_scan(uuid_val="scan-gone-a")
        gone_b = make_raw_scan(uuid_val="scan-gone-b")
        kept = make_raw_scan(uuid_val="scan-kept")
        for scan in (gone_a, gone_b, kept):
            self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[gone_a, gone_b, kept]))

        for scan in (gone_a, gone_b):
            del self.raw_scans[scan.uuid]
        for scan in (gone_a, gone_b):
            self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        sources = [s.source_scan_uuid for p in self.model._last_plots for s in p.series]
        assert sources == [kept.uuid]

    def test_batch_removal_prunes_fused_plot_to_surviving_series(self):
        gone_a = make_raw_scan(uuid_val="scan-gone-a")
        gone_b = make_raw_scan(uuid_val="scan-gone-b")
        kept = make_raw_scan(uuid_val="scan-kept")
        for scan in (gone_a, gone_b, kept):
            self.raw_scans[scan.uuid] = scan
        fused = Plot(series=[make_series(s) for s in (gone_a, gone_b, kept)])
        self.model._handle_plot_focus_event(FocusPlotEvent(plots=[fused], scans=dict(self.raw_scans)))

        for scan in (gone_a, gone_b):
            del self.raw_scans[scan.uuid]
        for scan in (gone_a, gone_b):
            self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        assert len(self.model._last_plots) == 1
        assert [s.source_scan_uuid for s in self.model._last_plots[0].series] == [kept.uuid]

    def test_update_fields_after_batch_removal_does_not_raise(self):
        a = make_raw_scan(uuid_val="scan-a")
        b = make_raw_scan(uuid_val="scan-b")
        kept = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-kept")
        for scan in (a, b, kept):
            self.raw_scans[scan.uuid] = scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[a, b, kept]))

        for scan in (a, b):
            del self.raw_scans[scan.uuid]
        for scan in (a, b):
            self.model._handle_raw_scan_remove_event(RemoveRawScanEvent(uuid=scan.uuid, raw_scan=scan))

        self._stage_all()

        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="en"))

        assert response.code.name == "OK"


def make_titled_scan(uuid_val="scan-001", friendly_name="scan0001", metadata=None) -> RawScan:
    return make_raw_scan(uuid_val=uuid_val).model_copy(
        update={
            "metadata": ScanMetadata(data=metadata or {}),
            "tavimeta": TaviMetadata(
                default_axis=("qh", "en"), friendly_name=friendly_name, friendly_path="/test_path"
            ),
        }
    )


class TestSetTitle(unittest.TestCase):
    """The "Set Title" key: a metadata field's value as the label, or the key itself when no scan has it."""

    def setUp(self):
        self.broker = EventBroker()
        self.raw_scans = {}
        self.model = PlotModel(plots=[], raw_scans=self.raw_scans)

    def _focus(self, *scans):
        for scan in scans:
            self.raw_scans[scan.uuid] = scan
        self.broker.publish(FocusRawScanEvent(scans=list(scans)))

    def _labels(self):
        return [series.display_label for plot in self.model._last_plots for series in plot.series]

    def test_staged_series_are_relabelled_with_the_metadata_value(self):
        self._focus(make_titled_scan(metadata={"samplename": "MnO"}))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[UUID(value="scan-001")]))

        self.model.set_title("samplename")

        assert self._labels() == ["MnO"]

    def test_a_key_no_scan_carries_is_shown_as_typed(self):
        self._focus(make_titled_scan(metadata={"samplename": "MnO"}))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[UUID(value="scan-001")]))

        self.model.set_title("my run")

        assert self._labels() == ["my run"]

    def test_each_scan_gets_its_own_value_and_unstaged_series_are_left_alone(self):
        a = make_titled_scan("scan-a", "scan0001", {"temp": "1.5"})
        b = make_titled_scan("scan-b", "scan0002", {"temp": "300"})
        c = make_titled_scan("scan-c", "scan0003", {"temp": "10"})
        self._focus(a, b, c)
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[a.uuid, b.uuid]))

        self.model.set_title("temp")

        assert self._labels() == ["1.5", "300", "scan0003"]  # make_titled_scan carries no scan_title

    def test_relabel_publishes_sync_plot_and_sync_stage(self):
        self._focus(make_titled_scan(metadata={"samplename": "MnO"}))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[UUID(value="scan-001")]))
        plots: list[SyncPlotEvent] = []
        stages: list[SyncStageEvent] = []
        self.broker.register(SyncPlotEvent, plots.append)
        self.broker.register(SyncStageEvent, stages.append)

        self.model.set_title("samplename")

        assert plots[-1].plots[0].series[0].title == "MnO"
        assert stages[-1].series[0].title == "MnO"

    def test_nothing_staged_publishes_nothing(self):
        self._focus(make_titled_scan(metadata={"samplename": "MnO"}))
        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        self.model.set_title("samplename")

        assert received == []

    def test_scans_focused_afterwards_are_labelled_by_the_key_too(self):
        self.model.set_title("samplename")

        self._focus(make_titled_scan(metadata={"samplename": "MnO"}))

        assert self._labels() == ["MnO"]

    def test_scans_are_labelled_by_their_run_name_without_a_title(self):
        self._focus(make_titled_scan(metadata={"scan_title": "alignment"}))

        assert self._labels() == ["scan0001"]

    def test_scan_title_is_just_another_metadata_key(self):
        self._focus(make_titled_scan(metadata={"scan_title": "alignment"}))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[UUID(value="scan-001")]))

        self.model.set_title("scan_title")

        assert self._labels() == ["alignment"]

    def test_a_blank_metadata_value_falls_back_to_the_run_name(self):
        """SPICE files often carry an empty scan_title; a blank legend entry would name nothing."""
        self._focus(make_titled_scan(metadata={"scan_title": ""}))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[UUID(value="scan-001")]))

        self.model.set_title("scan_title")

        assert self._labels() == ["scan0001"]

    def test_an_empty_title_falls_back_to_the_run_name(self):
        self._focus(make_titled_scan(metadata={"samplename": "MnO", "scan_title": "alignment"}))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[UUID(value="scan-001")]))
        self.model.set_title("samplename")

        self.model.set_title("  ")

        assert self._labels() == ["scan0001"]


def make_multichannel_scan(uuid_val="scan-001") -> RawScan:
    """A scan with a numbered detector bank and its monitors, the shape a wildcard name is for."""
    scan = make_raw_scan(x_col="qh", y_col="en", uuid_val=uuid_val)
    scan.data.data.update(
        {
            "detector_1": [1.0, 2.0, 3.0],
            "detector_2": [4.0, 5.0, 6.0],
            "monitor_1": [1.0, 1.0, 1.0],
            "monitor_2": [2.0, 2.0, 2.0],
        }
    )
    return scan


class TestPlotModelWildcards(unittest.TestCase):
    """update_fields validates a wildcard against each staged scan, and stores it as typed."""

    def setUp(self):
        self.broker = EventBroker()
        self.raw_scans = {}
        self.model = PlotModel(plots=[], raw_scans=self.raw_scans)
        self.scan = make_multichannel_scan()
        self.raw_scans[self.scan.uuid] = self.scan
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[self.scan]))
        self.received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, self.received.append)
        self.broker.publish(StageSeriesEvent(source_scan_uuids=self.model._focused_uuids()))

    def test_update_fields_stores_a_wildcard_y_axis_as_typed(self):
        """The pattern is the user's intent - it is kept, and expanded per scan at draw time."""
        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="detector*"))

        assert response.code.name == "OK"
        assert self.received[-1].plots[0].series[0].y_name == "detector*"

    def test_update_fields_stores_a_wildcard_preset_channel_as_typed(self):
        self.model.update_fields(
            make_plot_fields(
                x_axis="qh",
                y_axis="detector*",
                preset_type="normalize",
                preset_channel="monitor*",
                preset_value="1",
            )
        )

        series = self.received[-1].plots[0].series[0]
        assert (series.normalized_by, series.normalized_by_value) == ("monitor*", 1.0)

    def test_update_fields_rejects_a_wildcard_matching_no_column(self):
        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="nonexistent*"))

        assert response.code.name == "OK"
        assert len(self.received) == 0

    def test_update_fields_rejects_wildcards_that_cannot_be_paired_up(self):
        self.scan.data.data["detector_3"] = [7.0, 8.0, 9.0]

        response = self.model.update_fields(
            make_plot_fields(
                x_axis="qh",
                y_axis="detector*",
                preset_type="normalize",
                preset_channel="monitor*",
                preset_value="1",
            )
        )

        assert response.code.name == "OK"
        assert len(self.received) == 0

    def test_update_fields_rejects_a_wildcard_one_staged_run_cannot_match(self):
        """Runs with different detector banks: a pattern that matches only one must not half-apply."""
        other = make_raw_scan(x_col="qh", y_col="en", uuid_val="scan-002")
        self.raw_scans[other.uuid] = other
        self.model._handle_scan_focus_event(FocusRawScanEvent(scans=[other]))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=self.model._focused_uuids()))
        self.received.clear()

        response = self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="detector*"))

        assert response.code.name == "OK"
        assert len(self.received) == 0

    def test_update_fields_reports_why_a_wildcard_was_rejected(self):
        errors: list = []
        self.broker.register(ReportErrorEvent, errors.append)

        self.model.update_fields(make_plot_fields(x_axis="qh", y_axis="nonexistent*"))

        assert len(errors) == 1
        assert "nonexistent*" in str(errors[0].error)


def make_processed_scan(uuid_val="combined-001", origins=("scan-001", "scan-002")) -> ProcessedScan:
    return ProcessedScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0, 3.0, 4.0], "en": [5.0, 6.0, 7.0, 8.0], "mcu": [1.0, 1.0, 2.0, 2.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(default_axis=("qh", "en"), friendly_name="scan1+scan2", friendly_path=""),
        prov=Provenance(raw_file="", contributing_scans={UUID(value=origin): 1 for origin in origins}),
        recipe=CombineRecipe(sources=[], columns=[], settings=AppendSettings()),
    )


class TestPlotModelProcessedScans(unittest.TestCase):
    """A processed scan is focused, staged, edited and saved exactly like a raw one."""

    def setUp(self):
        self.broker = EventBroker()
        self.raw_scans = {}
        self.processed_scans = {}
        self.model = PlotModel(plots=[], raw_scans=self.raw_scans, processed_scans=self.processed_scans)
        self.scan = make_processed_scan()
        self.processed_scans[self.scan.uuid] = self.scan

    def test_focus_publishes_a_preview_plot_of_the_scans_default_axis(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))

        assert len(received) == 1
        series = received[0].plots[0].series[0]
        assert series.source_scan_uuid == self.scan.uuid
        assert (series.x_name, series.y_name) == ("qh", "en")
        assert received[0].scans[self.scan.uuid].data.qh == [1.0, 2.0, 3.0, 4.0]

    def test_removing_the_combined_scan_drops_its_focused_series(self):
        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))

        del self.processed_scans[self.scan.uuid]
        self.broker.publish(RemoveProcessedScanEvent(uuid=self.scan.uuid))

        assert self.model._last_plots == []

    def test_focus_labels_the_series_with_the_friendly_name(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))

        assert received[0].plots[0].series[0].scan_name == "scan1+scan2"

    def test_sync_stage_names_the_origins_still_in_the_project(self):
        kept = make_raw_scan(uuid_val="scan-001")
        self.raw_scans[kept.uuid] = kept
        recipe = CombineRecipe(
            sources=sources_in_order([kept.uuid, UUID(value="scan-002")]),
            columns=["qh", "en"],
            settings=AppendSettings(),
        )
        self.processed_scans[self.scan.uuid] = self.scan.model_copy(update={"recipe": recipe})
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        self.broker.publish(FocusProcessedScanEvent(scans=[self.processed_scans[self.scan.uuid]]))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[self.scan.uuid]))

        assert received[-1].origin_names == {kept.uuid: "test_scan"}

    def test_empty_focus_is_noop(self):
        received: list[FocusPlotEvent] = []
        self.broker.register(FocusPlotEvent, received.append)

        self.broker.publish(FocusProcessedScanEvent(scans=[]))

        assert received == []
        assert self.model._last_plots == []

    def test_staging_syncs_the_processed_scan_for_the_data_panel(self):
        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))
        received: list[SyncStageEvent] = []
        self.broker.register(SyncStageEvent, received.append)

        self.broker.publish(StageSeriesEvent(source_scan_uuids=[self.scan.uuid]))

        assert received[-1].series[0].source_scan_uuid == self.scan.uuid
        assert received[-1].scans[self.scan.uuid].tavimeta.friendly_name == "scan1+scan2"

    def test_update_fields_applies_to_a_staged_processed_series(self):
        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))
        self.broker.publish(StageSeriesEvent(source_scan_uuids=[self.scan.uuid]))
        received: list[SyncPlotEvent] = []
        self.broker.register(SyncPlotEvent, received.append)

        response = self.model.update_fields(make_plot_fields(x_axis="en", y_axis="mcu"))

        assert response.code.name == "OK"
        series = received[0].plots[0].series[0]
        assert (series.x_name, series.y_name) == ("en", "mcu")
        assert self.scan.uuid in received[0].scans

    def test_raw_and_processed_focused_together_are_both_kept(self):
        raw = make_raw_scan(uuid_val="scan-001")
        self.raw_scans[raw.uuid] = raw

        self.broker.publish(FocusRawScanEvent(scans=[raw]))
        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))

        assert self.model._focused_uuids() == [raw.uuid, self.scan.uuid]

    def test_removing_an_origin_raw_scan_keeps_the_processed_scan_focused(self):
        """A processed scan holds its own data, so its origins leaving does not unresolve it."""
        raw = make_raw_scan(uuid_val="scan-001")
        self.raw_scans[raw.uuid] = raw
        self.broker.publish(FocusRawScanEvent(scans=[raw]))
        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))

        del self.raw_scans[raw.uuid]
        self.broker.publish(RemoveRawScanEvent(uuid=raw.uuid, raw_scan=raw))

        assert self.model._focused_uuids() == [self.scan.uuid]

    def test_save_focused_plots_keeps_the_processed_series(self):
        self.broker.publish(FocusProcessedScanEvent(scans=[self.scan]))
        received: list[SavePlotEvent] = []
        self.broker.register(SavePlotEvent, received.append)

        self.model.save_focused_plots()

        assert [s.source_scan_uuid for s in received[0].plot.series] == [self.scan.uuid]
