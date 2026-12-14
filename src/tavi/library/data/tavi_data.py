"""TaviData module."""

import os
from collections.abc import Callable
from datetime import datetime
from pathlib import Path
from typing import Any, ClassVar, Self

import h5py
from pydantic import BaseModel, ConfigDict, Field, ValidationError

from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.filter import ScanFilter
from tavi.library.data.fit_entry import FitEntry, FitSummary
from tavi.library.data.nexus_io import escape_name, make_group
from tavi.library.data.plot import Plot
from tavi.library.data.scan import UUID, HistogramData, ProcessedScan, RawScan, Scan, StoredProcessedScan
from tavi.meta.exception.nonrecoverable.project_file_error import ProjectFileError

#: The extension of a TAVI project file.
NXSTAS_SUFFIX = ".nxstas"
#: The project file layout this TAVI writes; a file of a later version is refused rather than misread.
FORMAT_VERSION = 1
#: The value of the root ``tavi_format`` attribute that marks an HDF5 file as a TAVI project.
FORMAT_NAME = "nxstas"
#: The root entry holding the stores that only point at scans; every other root entry is a scan.
PROJECT_ENTRY = "tavi_project"
#: The stores saved under ``PROJECT_ENTRY``, in the order they are written.
PROJECT_STORES: tuple[str, ...] = ("plots", "fits", "filters")

_PROCESSED_BY_DIMENSION: dict[str, type[ProcessedScan]] = {
    ScanDimension.ONE_D: ProcessedScan,
    ScanDimension.TWO_D: HistogramData,
}
_FIT_BY_CLASS: dict[str, type[FitEntry | FitSummary]] = {cls.__name__: cls for cls in (FitEntry, FitSummary)}
_PROJECT_READERS: dict[str, Callable[["h5py.Group"], Any]] = {
    "plots": Plot.from_nexus,
    "fits": lambda group: _FIT_BY_CLASS[group.attrs["tavi_class"]].from_nexus(group),
    "filters": ScanFilter.from_nexus,
}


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

    def save_nexus(self, path: str | os.PathLike) -> None:
        """
        Save the whole project to ``path`` as a NeXus ``.nxstas`` file, each item writing its own group.

        The file is written beside ``path`` and moved over it only once complete, so a save that fails
        partway leaves the previous project untouched.
        """
        path = Path(path)
        partial = path.with_name(path.name + ".tmp")
        try:
            with h5py.File(partial, "w", track_order=True) as root:
                self._write_nexus(root, path)
            os.replace(partial, path)
        except BaseException:
            partial.unlink(missing_ok=True)
            raise

    def _write_nexus(self, root: "h5py.File", path: Path) -> None:
        """Write the root attributes, an NXentry per scan, and the project entry holding the rest."""
        # Imported here: the tavi package initializes the library, this module included, before it sets __version__.
        from tavi import __version__

        root.attrs["tavi_format"] = FORMAT_NAME
        root.attrs["tavi_format_version"] = FORMAT_VERSION
        root.attrs["creator"] = "TAVI"
        root.attrs["creator_version"] = __version__
        root.attrs["file_name"] = path.name
        root.attrs["file_time"] = datetime.now().astimezone().isoformat()
        root.attrs["HDF5_Version"] = h5py.version.hdf5_version
        root.attrs["h5py_version"] = h5py.version.version

        stores: tuple[tuple[str, dict[UUID, Scan]], ...] = (
            ("raw_scans", self.raw_scans),
            ("processed_scans", self.processed_scans),
        )
        for store, scans in stores:
            for uuid, scan in scans.items():
                scan.to_nexus(make_group(root, escape_name(str(uuid)), "NXentry", tavi_store=store))
        if self.raw_scans or self.processed_scans:
            root.attrs["default"] = escape_name(str(next(iter({**self.raw_scans, **self.processed_scans}))))

        project = make_group(root, PROJECT_ENTRY, "NXentry", tavi_store="project")
        for store in PROJECT_STORES:
            collection = make_group(project, store, "NXcollection")
            for uuid, item in getattr(self, store).items():
                item.to_nexus(make_group(collection, escape_name(str(uuid)), "NXcollection"))

    @classmethod
    def load_nexus(cls, path: str | os.PathLike) -> Self:
        """Load a project that ``save_nexus`` wrote, or raise ``ProjectFileError`` if ``path`` holds none."""
        try:
            root = h5py.File(path, "r")
        except OSError as error:
            raise ProjectFileError(f"Cannot open {str(path)!r} as a TAVI project: {error}") from error
        with root:
            file_format = root.attrs.get("tavi_format")
            if file_format != FORMAT_NAME:
                raise ProjectFileError(f"{str(path)!r} is an HDF5 file but not a TAVI project ({FORMAT_NAME}).")
            version = int(root.attrs.get("tavi_format_version", 0))
            if version > FORMAT_VERSION:
                raise ProjectFileError(
                    f"{str(path)!r} was saved as project format {version} by a newer TAVI; "
                    f"this TAVI reads up to format {FORMAT_VERSION}."
                )
            return cls._read_nexus(root)

    @classmethod
    def _read_nexus(cls, root: "h5py.File") -> Self:
        """Read every scan entry, then each store of the project entry, keyed by each item's own uuid."""
        stores: dict[str, dict[UUID, Any]] = {store: {} for store in cls.STORES}
        for entry in root.values():
            store = entry.attrs.get("tavi_store")
            if store == "raw_scans":
                scan = _read_item(entry, RawScan.from_nexus)
            elif store == "processed_scans":
                reader = _PROCESSED_BY_DIMENSION.get(entry.attrs.get("dimension"))
                if reader is None:
                    raise ProjectFileError(f"Processed scan at {entry.name} has unknown dimension.")
                scan = _read_item(entry, reader.from_nexus)
            else:
                continue
            stores[store][scan.uuid] = scan

        if PROJECT_ENTRY in root:
            for store in PROJECT_STORES:
                for group in root[PROJECT_ENTRY].get(store, {}).values():
                    item = _read_item(group, _PROJECT_READERS[store])
                    stores[store][item.uuid] = item

        return cls(**stores)


def _read_item(group: "h5py.Group", reader: Callable[["h5py.Group"], Any]) -> Any:
    """Read one item with ``reader``, reporting a broken one by where it sits in the file."""
    try:
        return reader(group)
    except (KeyError, ValueError, TypeError, ValidationError) as error:
        raise ProjectFileError(f"Cannot read the project item at {group.name}: {error}") from error
