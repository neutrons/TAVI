"""Tavi Project."""

import dataclasses
import logging
from collections.abc import Callable
from typing import Optional

from neutrons_standard.config import Resource
from neutrons_standard.decorators.singleton import Singleton
from ruamel.yaml import YAML

from tavi.backend.model.fit_history import FitHistory
from tavi.backend.model.interface.tavi_project_interface import TaviProjectInterface
from tavi.backend.model.plot_resolver import scans_for_plots
from tavi.library.data.filter import ScanFilter
from tavi.library.data.fit_entry import FitEntry, FitMember, FitSummary
from tavi.library.data.model_response import ModelResponse, ResponseCode
from tavi.library.data.plot import Plot
from tavi.library.data.scan import UUID, HistogramData, ProcessedScan, RawScan, origin_names
from tavi.library.data.tavi_data import TaviData
from tavi.library.storage.controller.raw_scan_load_controller import RawScanLoadController
from tavi.library.storage.interface.filestore_interface import Filestore
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.model_event import (
    AddFitEvent,
    AddPlotEvent,
    AddProcessedScanEvent,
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
    SaveProcessedScanEvent,
    StartApplicationEvent,
)

logger = logging.getLogger(__name__)


@Singleton
class TaviProjectModel(TaviProjectInterface):
    """Tavi project class."""

    def __init__(self, filestore: Filestore) -> None:
        """Init tavi data."""
        self.filestore = filestore
        self.tavi_data: TaviData = TaviData(raw_scans={}, plots={}, fits={}, filters={})
        self._event_broker: EventBroker = EventBroker()
        self.raw_scan_load_controller: RawScanLoadController = RawScanLoadController()
        # Session-only: earlier states of each fit member, for undo/redo. Kept beside TaviData
        # rather than in it, so dialing a fit in never grows the saved project.
        self._fit_history = FitHistory()
        # Every filter FilterModel has applied since it last cleared, as announced. What the project
        # lists is decided here, so the tree only ever mirrors AddRawScanEvent/ClearRawScansEvent.
        self._applied_filters: list[ScanFilter] = []
        # Retain last focused items for regeneration on filtering
        self._last_focused_items: list[UUID] = list()

        self._event_broker.register(StartApplicationEvent, self.sync_on_ready)
        self._event_broker.register(FocusEvent, self._handle_focus_event)
        self._event_broker.register(SavePlotEvent, self._handle_save_plot_event)
        self._event_broker.register(SaveFitEvent, self._handle_save_fit_event)
        self._event_broker.register(SaveFitSummaryEvent, self._handle_save_fit_summary_event)
        self._event_broker.register(SaveProcessedScanEvent, self._handle_save_processed_scan)
        self._event_broker.register(ApplyFilterEvent, self._handle_apply_filter_event)
        self._event_broker.register(ClearFilterEvent, self._handle_clear_filter_event)

    def get_tavi_data_handle(self) -> TaviData:
        """Return the whole project store, for the models whose ops resolve uuids across every one of them."""
        return self.tavi_data

    def get_plots_handle(self) -> dict:
        """Return reference to the plots dict."""
        return self.tavi_data.plots

    def get_raw_scans_handle(self) -> dict:
        """Return reference to the raw_scans dict."""
        return self.tavi_data.raw_scans

    def get_processed_scans_handle(self) -> dict:
        """Return reference to the processed_scans dict."""
        return self.tavi_data.processed_scans

    def get_fits_handle(self) -> dict:
        """Return reference to the fits dict."""
        return self.tavi_data.fits

    def get_filters_handle(self) -> dict:
        """Return reference to the filters dict."""
        return self.tavi_data.filters

    def load_raw_scan_from_folder(self, folder: str) -> ModelResponse:
        """
        Load a folder containing raw scans, skipping any whose file content is already in the project.

        Every new scan is stored, but only those passing the applied filters are announced: the rest are
        listed once the filters that hide them are cleared.
        """
        raw_scans: list[RawScan] = self.raw_scan_load_controller.load_folder(folder)
        new_scans: list[RawScan] = []
        for scan in raw_scans:
            # A raw scan's uuid is the md5 of its file text: an identical uuid is an unchanged
            # file, so the stored copy is kept (preserving edits to its writable tavimeta). A
            # file grown since the last load hashes differently and comes in as a new scan.
            if scan.uuid in self.tavi_data.raw_scans:
                logger.info(f"Skipping already-loaded scan {scan.tavimeta.friendly_name!r} ({scan.uuid.value}).")
                continue
            self.tavi_data.raw_scans[scan.uuid] = scan
            new_scans.append(scan)

        passing = set(self.tavi_data.filter_raw_scans(self._applied_filters))
        for scan in new_scans:
            if scan.uuid in passing:
                self._publish_add_raw_scan(scan)

        return ModelResponse(code=ResponseCode.OK)

    def remove_items(self, uuids: list[UUID]) -> ModelResponse:
        """Drop the named items, and whatever they orphan, from the project and announce each removal."""
        purged = self.tavi_data.purge(uuids)
        self._fit_history.forget(
            fit_uuids=set(purged.fits), scan_uuids=set(purged.raw_scans) | set(purged.processed_scans)
        )

        for uuid, scan in zip(purged.raw_scans, purged.raw_scans_objects):
            self._event_broker.publish(RemoveRawScanEvent(uuid=uuid, raw_scan=scan))
        for uuid in purged.processed_scans:
            self._event_broker.publish(RemoveProcessedScanEvent(uuid=uuid))
        for uuid in purged.plots:
            self._event_broker.publish(RemovePlotEvent(uuid=uuid))
        for uuid in purged.fits:
            self._event_broker.publish(RemoveFitEvent(uuid=uuid))

        return ModelResponse(code=ResponseCode.OK)

    def sync_on_ready(self, _: StartApplicationEvent) -> None:
        """Sync with downstream when its ready."""
        self.emit_sync_recent_projects()

    def emit_sync_recent_projects(self) -> None:
        """Notify consumers of latest recent projects."""
        recent_projects = self._get_recent_projects()
        e = SyncRecentProjectsEvent(recent_projects=recent_projects)
        self._event_broker.publish(e)

    def _get_recent_projects(self) -> list[str]:
        # TODO: Demo purposes only. Remove this line when settings.yaml is actually used.
        self.filestore.write_user_data_file("settings.yaml", Resource.read("default_settings.yml"))
        raw_settings_yml = self.filestore.read_user_data_file("settings.yaml")
        yaml = YAML()
        settings = yaml.load(raw_settings_yml)
        settings_dict = dict(settings)
        return settings_dict["TAVI"]["recent"]["projects"]

    def _handle_apply_filter_event(self, e: ApplyFilterEvent) -> None:
        """Narrow the project's scan list by one more filter and relist what still passes."""
        self._applied_filters.append(e.filter)
        self._relist_raw_scans()

    def _handle_clear_filter_event(self, _: ClearFilterEvent) -> None:
        """Stop narrowing the project's scan list and relist every raw scan."""
        self._applied_filters = []
        self._relist_raw_scans()

    def _relist_raw_scans(self) -> None:
        """
        Resets the focus and clear the listed raw scans, then list each raw scan that passes the applied filters.

        The focus goes first because it may hold scans that no longer pass - a user who filters wants
        to stop looking at what the filter excludes - and the tree's selection is lost with its rows.
        """
        filtered_uuid_list = self.tavi_data.filter_raw_scans(self._applied_filters)
        filtered_excluded_uuid_list = self.tavi_data.filter_excluded_raw_scans(self._applied_filters)
        self._refocus_items(except_=filtered_excluded_uuid_list)
        self._event_broker.publish(ClearRawScansEvent())
        for uuid in filtered_uuid_list:
            self._publish_add_raw_scan(self.tavi_data.raw_scans[uuid])

    def _publish_add_raw_scan(self, scan: RawScan) -> None:
        self._event_broker.publish(
            AddRawScanEvent(
                uuid=scan.uuid, friendly_name=scan.tavimeta.friendly_name, friendly_path=scan.tavimeta.friendly_path
            )
        )

    def _handle_save_plot_event(self, e: SavePlotEvent) -> None:
        """Record a presenter-submitted plot in ``tavi_data`` and announce it."""
        self.tavi_data.plots[e.plot.uuid] = e.plot
        self._event_broker.publish(AddPlotEvent(uuid=e.plot.uuid, friendly_name=e.plot.display_name, friendly_path=""))

    def rename_item(self, uuid: UUID, name: str) -> ModelResponse:
        """Give a plot, fit or combined scan a name of the user's choosing, and announce what it is now called."""
        name = name.strip()
        # A blank name would read as "go back to the derived name", which renaming does not offer.
        if not name:
            return ModelResponse(code=ResponseCode.ERROR, message="A name cannot be blank.")

        # Only TaviData knows what type a tree uuid is, which is why the tree asks to rename an
        # item and this model narrows it - the same split as FocusEvent.
        # A combined scan is named by the scans it joined, which only the user can improve on, so
        # unlike a raw scan it has no file whose name it would disagree with.
        for store in (self.tavi_data.processed_scans, self.tavi_data.plots, self.tavi_data.fits):
            item = store.get(uuid)
            if item is not None:
                store[uuid] = _with_name(item, name)
                self._event_broker.publish(SyncItemNameEvent(uuid=uuid, friendly_name=name))
                return ModelResponse(code=ResponseCode.OK)

        return ModelResponse(code=ResponseCode.ERROR, message=f"No plot, fit or combined scan {uuid.value} to rename.")

    def _handle_save_fit_event(self, e: SaveFitEvent) -> None:
        """
        Merge a fit's members into ``tavi_data`` and announce it, mirroring ``_handle_save_plot_event``.

        Each member replaces the stored member for the same scan, so refitting one series of a
        multi-scan fit leaves its other members as they were. The state each one replaces becomes
        an undo step for that member. Only a new fit is announced to the project tree - refitting an
        existing one would otherwise add its uuid to the tree twice.
        """
        existing = self.tavi_data.fits.get(e.fit_uuid)
        if isinstance(existing, FitEntry):
            for member in e.members:
                previous = existing.member_for(member.source_scan_uuid)
                # A failed fit has nothing on screen worth going back to.
                if previous is not None and previous.result is not None:
                    self._fit_history.record(e.fit_uuid, previous)
            self.tavi_data.fits[e.fit_uuid] = existing.with_members(e.members)
        else:
            fit = FitEntry(uuid=e.fit_uuid, name=self._fit_name(e.members), members=e.members)
            self.tavi_data.fits[fit.uuid] = fit
            self._event_broker.publish(AddFitEvent(uuid=fit.uuid, friendly_name=fit.name, friendly_path=""))
        for member in e.members:
            self._publish_fit_history(e.fit_uuid, member.source_scan_uuid)

    def _handle_save_fit_summary_event(self, e: SaveFitSummaryEvent) -> None:
        """Store a group fit's summary beside the fits and list it under Fits; it has no members to merge."""
        self.tavi_data.fits[e.summary.uuid] = e.summary
        self._event_broker.publish(AddFitEvent(uuid=e.summary.uuid, friendly_name=e.summary.name, friendly_path=""))

    def _handle_save_processed_scan(self, e: SaveProcessedScanEvent) -> None:
        """Store a processed scan with no secondary processing required on save."""
        self.tavi_data.processed_scans[e.processed_scan.uuid] = e.processed_scan
        self._event_broker.publish(
            AddProcessedScanEvent(
                uuid=e.processed_scan.uuid,
                friendly_name=e.processed_scan.tavimeta.friendly_name,
                friendly_path=e.processed_scan.tavimeta.friendly_path,
            )
        )

    def undo_fit_member(self, fit_uuid: UUID, source_scan_uuid: UUID) -> ModelResponse:
        """Roll one member of a fit back to the state before its last save."""
        self._step_fit_history(fit_uuid, source_scan_uuid, self._fit_history.undo)
        return ModelResponse(code=ResponseCode.OK)

    def redo_fit_member(self, fit_uuid: UUID, source_scan_uuid: UUID) -> ModelResponse:
        """Reapply the member state the last undo rolled back."""
        self._step_fit_history(fit_uuid, source_scan_uuid, self._fit_history.redo)
        return ModelResponse(code=ResponseCode.OK)

    def _step_fit_history(
        self, fit_uuid: UUID, source_scan_uuid: UUID, step: Callable[[UUID, FitMember], Optional[FitMember]]
    ) -> None:
        """
        Swap one member for the state ``step`` returns, then redraw just that member.

        The restored member is recomputed from its spec rather than replayed, the same as selecting
        a saved fit in the tree - TAVI never caches fitted curves.
        """
        fit = self.tavi_data.fits.get(fit_uuid)
        current = fit.member_for(source_scan_uuid) if isinstance(fit, FitEntry) else None
        if current is None:
            return
        restored = step(fit_uuid, current)
        if restored is None:
            return
        fit = fit.with_members([restored])
        self.tavi_data.fits[fit_uuid] = fit
        self._publish_fit_history(fit_uuid, source_scan_uuid)
        self._event_broker.publish(RestoreFitMemberEvent(fit_uuid=fit_uuid, source_scan_uuid=source_scan_uuid))
        self._event_broker.publish(RecomputeFitEvent(fits=[fit.model_copy(update={"members": [restored]})]))

    def _publish_fit_history(self, fit_uuid: UUID, source_scan_uuid: UUID) -> None:
        key = (fit_uuid, source_scan_uuid)
        self._event_broker.publish(
            SyncFitHistoryEvent(
                fit_uuid=fit_uuid,
                source_scan_uuid=source_scan_uuid,
                can_undo=self._fit_history.can_undo(key),
                can_redo=self._fit_history.can_redo(key),
            )
        )

    def _fit_name(self, members: list[FitMember]) -> str:
        """Name a new fit after the run it covers, or the first and last runs of a multi-scan one."""
        first, last = members[0].series.run_name, members[-1].series.run_name
        if len(members) == 1:
            return f"{first}_Fit"
        return f"{first}-{last}_Fit"

    def _refocus_items(self, except_: list[UUID] | None = None) -> None:
        """
        Re-publish the last list of focused UUID's except any in a provided list.

        Some operations only change focus if the current focus is affected; however,
        initially clearing focus is typical. This method returns focus to the last seen
        focus list except any UUID's provided in a list and only clears if all excepted.
        """
        if except_ is None:
            except_ = list()
        items = [uuid for uuid in self._last_focused_items if uuid not in except_]
        if items and items == self._last_focused_items:
            return
        if items:
            self._event_broker.publish(FocusEvent(ids=items))
            return
        self._event_broker.publish(ClearFocusEvent())

    def _handle_focus_event(self, e: FocusEvent) -> None:
        """
        Clear the old focus, then route a ``FocusEvent``'s ids to one additive ``Focus*`` event per item type.

        Only ``TaviData`` knows what type each tree uuid is, which is why the tree publishes one
        generic ``FocusEvent`` and this model narrows it.
        """
        # First, so every subscriber has let go of the old selection before this one's chain reaches it.
        self._event_broker.publish(ClearFocusEvent())
        self._last_focused_items = e.ids
        ids = e.ids
        raw_scans: list[RawScan] = []
        processed_scans: list[ProcessedScan] = []
        histograms: list[HistogramData] = []
        plots: list[Plot] = []
        fits: list[FitEntry] = []
        summaries: list[FitSummary] = []
        for uuid in ids:
            # FocusEvent ids come from the project tree, which only ever lists uuids
            # TaviData actually owns — fetch_by_uuid raising here means tree/TaviData are
            # out of sync, a bug worth surfacing loudly rather than silently dropping the item.
            inst = self.tavi_data.fetch_by_uuid(uuid)
            if isinstance(inst, RawScan):
                raw_scans.append(inst)
            # HistogramData is a ProcessedScan, so it is tested first or a 2D map would be staged as a 1D scan.
            if isinstance(inst, HistogramData):
                histograms.append(inst)
            elif isinstance(inst, ProcessedScan):
                processed_scans.append(inst)
            if isinstance(inst, Plot):
                plots.append(inst)
            if isinstance(inst, FitEntry):
                fits.append(inst)
            if isinstance(inst, FitSummary):
                summaries.append(inst)

        # A focused Plot's own attached fits (stamped on it by PlotModel.save_focused_plots when
        # it was saved) are re-focused too, even though the user only selected the Plot itself -
        # this is how re-selecting a saved plot brings its fit curves back, not just its data.
        attached_fits = {fit.uuid: fit for fit in fits}
        for plot in plots:
            for fit_uuid in plot.fits:
                attached = self.tavi_data.fits.get(fit_uuid)
                if fit_uuid not in attached_fits and isinstance(attached, FitEntry):
                    attached_fits[fit_uuid] = attached
        fits = list(attached_fits.values())

        if raw_scans:
            self._event_broker.publish(FocusRawScanEvent(scans=raw_scans))
        if processed_scans:
            self._event_broker.publish(FocusProcessedScanEvent(scans=processed_scans))
        if histograms:
            names = origin_names(histograms, self.tavi_data.all_scans())
            self._event_broker.publish(FocusHistogramEvent(histograms=histograms, origin_names=names))
        if plots:
            # A saved plot may hold a series focused from a processed scan, so resolve against both stores.
            scans = scans_for_plots(plots, self.tavi_data.all_scans())
            self._event_broker.publish(FocusPlotEvent(plots=plots, scans=scans))
        if fits:
            # FocusFitEvent (UI state) is published fully - every subscriber done - before
            # RecomputeFitEvent (backend trigger), so PlotterPresenter/FittingPresenter have
            # already marked these uuids pending by the time FitModel's resulting
            # SyncFitEvent arrives - see FocusFitEvent's docstring.
            # Carry each fit's own source scan along, so the presenter can redraw the data the
            # fit was made against without reaching into this model's storage.
            fit_scans = {
                member.source_scan_uuid: self.tavi_data.raw_scans[member.source_scan_uuid]
                for fit in fits
                for member in fit.members
                if member.source_scan_uuid in self.tavi_data.raw_scans
            }
            self._event_broker.publish(FocusFitEvent(fits=fits, scans=fit_scans))
            self._event_broker.publish(RecomputeFitEvent(fits=fits))
        if summaries:
            self._event_broker.publish(FocusFitSummaryEvent(summaries=summaries))


def _with_name(
    item: ProcessedScan | HistogramData | Plot | FitEntry | FitSummary, name: str
) -> ProcessedScan | HistogramData | Plot | FitEntry | FitSummary:
    """Return a copy of a renameable item carrying ``name``, leaving the stored one untouched."""
    # A scan keeps its name in tavimeta, like every scan, rather than in a name field.
    if isinstance(item, ProcessedScan):
        return item.model_copy(update={"tavimeta": dataclasses.replace(item.tavimeta, friendly_name=name)})
    return item.model_copy(update={"name": name})
