"""TaviData module."""

from typing import ClassVar

from pydantic import BaseModel, ConfigDict, Field

from tavi.library.data.filter import ScanFilter
from tavi.library.data.fit_entry import FitEntry, FitSummary
from tavi.library.data.plot import Plot
from tavi.library.data.scan import UUID, HistogramData, ProcessedScan, RawScan, Scan, StoredProcessedScan


class PurgeResult(BaseModel):
    """What a ``TaviData.purge`` actually deleted, per store, for callers that announce removals."""

    raw_scans: list[UUID] = Field(default_factory=list)
    raw_scans_objects: list[RawScan] = Field(default_factory=list)
    processed_scans: list[UUID] = Field(default_factory=list)
    plots: list[UUID] = Field(default_factory=list)
    fits: list[UUID] = Field(default_factory=list)

    model_config = ConfigDict(arbitrary_types_allowed=True)


class TaviData(BaseModel):
    """High level data object tracking loaded state."""

    #: The names of the uuid-keyed stores below, every one of the project's countable contents.
    STORES: ClassVar[tuple[str, ...]] = ("raw_scans", "processed_scans", "plots", "fits", "filters")

    raw_scans: dict[UUID, RawScan] = Field(default_factory=dict)
    plots: dict[UUID, Plot] = Field(default_factory=dict)
    # A histogram is a processed scan too, so it is stored, named and focused alongside the 1D ones;
    # each entry's ``dimension`` says which it is.
    processed_scans: dict[UUID, StoredProcessedScan] = Field(default_factory=dict)
    # A FitSummary is listed under Fits too, though it holds its own values rather than pointing at scans.
    fits: dict[UUID, FitEntry | FitSummary] = Field(default_factory=dict)
    # Saved filters only; the built-in Sample filter is never stored, so it can't be removed or saved over.
    filters: dict[UUID, ScanFilter] = Field(default_factory=dict)

    def all_scans(self) -> dict[UUID, Scan]:
        """Return every scan, raw and derived, in one lookup - what ``ProcessOps`` resolves uuids against."""
        return {**self.raw_scans, **self.processed_scans}

    def fetch_by_uuid(self, uuid: UUID) -> RawScan | ProcessedScan | HistogramData | Plot | FitEntry | FitSummary:
        """Return the scan, plot, or fit matching uuid, or raise KeyError."""
        for store in (self.raw_scans, self.processed_scans, self.plots, self.fits):
            if uuid in store:
                return store[uuid]

        raise KeyError(f"No such UUID {uuid} available in TaviData for any type.")

    def filter_raw_scans(self, filters: list[ScanFilter]) -> list[UUID]:
        """Return the uuids of the raw scans that pass every filter, in load order; no filters passes them all."""
        return [uuid for uuid, scan in self.raw_scans.items() if all(f.matches(scan) for f in filters)]

    def filter_excluded_raw_scans(self, filters: list[ScanFilter]) -> list[UUID]:
        """Return the uuids of the raw scans that pass every filter, in load order; no filters passes them all."""
        return [uuid for uuid, scan in self.raw_scans.items() if not all(f.matches(scan) for f in filters)]

    def purge(self, uuids: list[UUID]) -> PurgeResult:
        """
        Delete the named items and everything left dangling by them, and report what went.

        A plot or fit holds no data of its own, only a ``source_scan_uuid`` per series, so a
        series whose scan is going can no longer be resolved and goes with it. A plot or fit
        survives as long as it has a series left - removing one run should not destroy the rest
        of a fused, multi-series plot, or of a multi-scan fit. Unknown uuids are ignored: the tree
        may ask twice for the same item (e.g. a folder and a scan inside it both selected).

        Every store is mutated in place rather than rebound, because the models hold these same
        dicts by reference.
        """
        requested = list(dict.fromkeys(uuids))
        scans = [uuid for uuid in requested if uuid in self.raw_scans]
        processed = [uuid for uuid in requested if uuid in self.processed_scans]
        plots = [uuid for uuid in requested if uuid in self.plots]
        fits = [uuid for uuid in requested if uuid in self.fits]

        # A series can be focused from a combined scan as well as a raw one, so either kind
        # leaving orphans the plots and fits that point at it. A combined scan holds its own copy
        # of its origins' data, so removing a raw scan never takes a combination with it.
        orphaned = set(scans) | set(processed)
        pruned: dict[UUID, Plot] = {}
        for plot_uuid, plot in self.plots.items():
            if plot_uuid in plots:
                continue
            surviving = plot.without_scans(orphaned)
            if surviving is None:
                plots.append(plot_uuid)
            elif surviving is not plot:
                pruned[plot_uuid] = surviving

        pruned_fits: dict[UUID, FitEntry] = {}
        for fit_uuid, fit in self.fits.items():
            # A summary keeps its own copy of the values, so like a combined scan it outlives its scans.
            if fit_uuid in fits or not isinstance(fit, FitEntry):
                continue
            surviving_fit = fit.without_scans(orphaned)
            if surviving_fit is None:
                fits.append(fit_uuid)
            elif surviving_fit is not fit:
                pruned_fits[fit_uuid] = surviving_fit

        self.plots.update(pruned)
        self.fits.update(pruned_fits)
        raw_scans_objects = list()
        for uuid in scans:
            raw_scans_objects.append(self.raw_scans.pop(uuid))
        for uuid in processed:
            del self.processed_scans[uuid]
        for uuid in plots:
            del self.plots[uuid]
        for uuid in fits:
            del self.fits[uuid]

        return PurgeResult(
            raw_scans=scans, raw_scans_objects=raw_scans_objects, processed_scans=processed, plots=plots, fits=fits
        )
