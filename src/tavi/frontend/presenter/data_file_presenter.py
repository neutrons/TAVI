"""Presenter for the data file panel."""

from typing import Any, Optional

from tavi.frontend.presenter.abstract_presenter import AbstractPresenter
from tavi.frontend.view.data_file_view import DataFileView
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.scan import UUID, ProcessedScan
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.model_event import RemoveFitEvent, RemoveProcessedScanEvent
from tavi.meta.event.type.presenter_event import (
    ClearFocusEvent,
    FocusFitSummaryEvent,
    FocusHistogramEvent,
    SyncStageEvent,
)

_MODE_LABELS = {
    RebinMode.NONE: "Append",
    RebinMode.TOLERANCE: "Tolerance rebin",
    RebinMode.EQUAL_STEP: "Equal-step rebin",
    RebinMode.HISTOGRAM: "2D histogram",
}


def _edges(edges: list[float]) -> str:
    """Describe a histogram axis by its bin count and extent."""
    return f"{len(edges) - 1} bins, {edges[0]:g} to {edges[-1]:g}"


def combine_summary(scan: ProcessedScan, origin_names: dict[UUID, str]) -> dict[str, Any]:
    """
    What a combined scan was made from, as label/value rows: mode, its settings, normalization, columns and sources.

    Origins are named as ``origin_names`` has them now; one missing from it has left the project,
    and is shown by uuid so the user can still tell which scan it was.
    """

    def name_of(uuid: UUID) -> str:
        return origin_names.get(uuid, f"{uuid.value} (removed)")

    recipe = scan.recipe
    settings = recipe.settings
    summary: dict[str, Any] = {"mode": _MODE_LABELS[recipe.mode]}
    if recipe.mode is RebinMode.TOLERANCE:
        summary["tolerance"] = settings.tol
    elif recipe.mode is RebinMode.EQUAL_STEP:
        summary["step"] = settings.step
        summary["start"] = "from data" if settings.start is None else settings.start
        summary["stop"] = "from data" if settings.finish is None else settings.finish
    elif recipe.mode is RebinMode.HISTOGRAM:
        summary["x bins"] = _edges(settings.x_edges)
        summary["y bins"] = _edges(settings.y_edges)
    # The rebin records its normalization on the result rather than in the recipe; an append does not weight.
    normalization = scan.tavimeta.normalization
    if recipe.mode is not RebinMode.NONE and normalization is not None:
        summary["normalization"] = f"per {normalization.value:g} {normalization.column}"
    summary["columns"] = ", ".join(recipe.columns)
    for source in recipe.sources:
        summary[f"source {source.order + 1}"] = name_of(source.uuid)
    return summary


class DataFilePresenter(AbstractPresenter):
    """Mediates between the staged series, a focused 2D map or group fit summary, and the DataFileView. Holds no data."""

    def __init__(self) -> None:
        """Create the view and subscribe to the focus, stage and fit-removal events it shows or clears."""
        super().__init__()
        # The unstaged item on show - a fit summary or a 2D map - if any, kept so removing it from
        # the project can clear the tab. A staged scan's removal reaches the tab as a SyncStageEvent.
        self._shown_uuid: Optional[UUID] = None

        self._event_broker = EventBroker()
        self._event_broker.register(ClearFocusEvent, self.handle_clear_focus)
        self._event_broker.register(SyncStageEvent, self.handle_sync_stage)
        self._event_broker.register(FocusHistogramEvent, self.handle_histogram_focus)
        self._event_broker.register(FocusFitSummaryEvent, self.handle_fit_summary_focus)
        self._event_broker.register(RemoveFitEvent, self.handle_shown_item_removed)
        self._event_broker.register(RemoveProcessedScanEvent, self.handle_shown_item_removed)

    def init_view(self) -> None:
        """Create the data file view."""
        self._view = DataFileView()

    def handle_clear_focus(self, _: ClearFocusEvent) -> None:
        """Empty the data widget - nothing is focused until the new selection arrives."""
        # Emitted rather than called directly: this may run on a model's worker thread (via its
        # Proxy), and view widgets may only be touched from the GUI thread.
        self._view.scan_focus_changed.emit(None)
        self._shown_uuid = None

    def handle_sync_stage(self, e: SyncStageEvent) -> None:
        """Show the lead staged series' scan - a combined one with what it was made from - or nothing if none is staged."""
        lead = e.series[0] if e.series else None
        scan = e.scans.get(lead.source_scan_uuid) if lead is not None else None
        if isinstance(scan, ProcessedScan):
            self._view.combined_scan_focus_changed.emit(scan, combine_summary(scan, e.origin_names))
        else:
            self._view.scan_focus_changed.emit(scan)

    def handle_histogram_focus(self, e: FocusHistogramEvent) -> None:
        """Show the first focused 2D map, one row per bin - the plotter draws the first one too."""
        if e.histograms:
            histogram = e.histograms[0]
            self._shown_uuid = histogram.uuid
            self._view.histogram_focus_changed.emit(histogram, combine_summary(histogram, e.origin_names))

    def handle_fit_summary_focus(self, e: FocusFitSummaryEvent) -> None:
        """Show the first focused summary's points as columns - the tab holds one table, as it shows one scan."""
        if e.summaries:
            self._shown_uuid = e.summaries[0].uuid
            self._view.fit_summary_focus_changed.emit(e.summaries[0])

    def handle_shown_item_removed(self, e: RemoveFitEvent | RemoveProcessedScanEvent) -> None:
        """Empty the tab once the fit summary or 2D map it shows has left the project."""
        if e.uuid == self._shown_uuid:
            self._shown_uuid = None
            self._view.scan_focus_changed.emit(None)
