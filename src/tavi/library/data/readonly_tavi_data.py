"""Read-only view onto a TaviData, for handing the project's state to code that must not own it."""

from collections.abc import Callable, Iterator, Mapping
from copy import deepcopy
from typing import Any, Generic, NoReturn, TypeVar

from tavi.library.data.filter import ScanFilter
from tavi.library.data.fit_entry import FitEntry, FitSummary
from tavi.library.data.plot import Plot
from tavi.library.data.scan import UUID, HistogramData, ProcessedScan, RawScan, Scan
from tavi.library.data.tavi_data import TaviData

T = TypeVar("T")


_ROOT_ONLY = "State is managed at the application root, not here."


class ReadOnlyError(AttributeError):
    """Raised when a consumer of a read-only view tries to change or reach past it."""


def _refuse_mutation(view: object, name: str) -> NoReturn:
    raise ReadOnlyError(f"Cannot set or delete {name!r}: {type(view).__name__} is read-only. {_ROOT_ONLY}")


def _is_private(name: str) -> bool:
    """Return whether ``name`` is internal state: a leading underscore that is not a dunder."""
    return name.startswith("_") and not (name.startswith("__") and name.endswith("__"))


def _guarded_getattribute(view: object, name: str) -> Any:
    """Resolve ``name`` on ``view`` as usual, refusing private names so the wrapped state stays out of reach."""
    if _is_private(name):
        raise ReadOnlyError(f"{type(view).__name__} does not expose {name!r}. {_ROOT_ONLY}")
    return object.__getattribute__(view, name)


def _internal(view: object, name: str) -> Any:
    """Read a private slot from inside the module, past the guard that refuses it to callers."""
    return object.__getattribute__(view, name)


class ReadOnlyBucket(Mapping[UUID, T], Generic[T]):
    """
    Live, read-only mapping over one TaviData store that hands out deep copies of its items.

    The store is resolved on every access rather than captured once, so the view keeps tracking
    the owner's data even if the owner rebinds the dict. Keys are copied too: a ``UUID`` is a
    mutable dataclass, and a caller editing one in place would corrupt the owner's dict hashing.
    """

    __slots__ = ("_resolve", "_name")

    def __init__(self, resolve: Callable[[], Mapping[UUID, T]], name: str) -> None:
        """Wrap ``resolve``, a zero-argument callable returning the live store, under a display ``name``."""
        object.__setattr__(self, "_resolve", resolve)
        object.__setattr__(self, "_name", name)

    __getattribute__ = _guarded_getattribute

    def __getitem__(self, uuid: UUID) -> T:
        """Return a deep copy of the item stored under ``uuid``, or raise KeyError."""
        return deepcopy(_internal(self, "_resolve")()[uuid])

    def __iter__(self) -> Iterator[UUID]:
        """Iterate over copies of the uuids, in store order, snapshotted so the owner may mutate meanwhile."""
        return iter([deepcopy(uuid) for uuid in _internal(self, "_resolve")()])

    def __len__(self) -> int:
        """Return how many items the store holds."""
        return len(_internal(self, "_resolve")())

    def __contains__(self, uuid: object) -> bool:
        """Return whether the store holds ``uuid``, without copying anything."""
        return uuid in _internal(self, "_resolve")()

    def __setattr__(self, name: str, value: Any) -> NoReturn:
        """Refuse every attribute assignment."""
        _refuse_mutation(self, name)

    def __delattr__(self, name: str) -> NoReturn:
        """Refuse every attribute deletion."""
        _refuse_mutation(self, name)

    def __repr__(self) -> str:
        """Describe the bucket by name and size, never by contents."""
        return f"{type(self).__name__}({_internal(self, '_name')}, {len(self)} items)"


class ReadOnlyTaviData:
    """
    Read-only proxy over a TaviData: exposes its stores and queries, never the object itself.

    Every item handed out is a deep copy, so a consumer can inspect and transform what it gets
    without changing the project's state. Assigning or deleting attributes raises, as does
    reaching for anything outside the API below - including ``purge``, which only the owner may run.

    Reading any private name (a leading underscore) raises too, so the wrapped TaviData can't be
    reached through the view. This guards against misuse, not a determined caller: Python has no
    truly private state, and ``object.__getattribute__`` or the slot descriptor still reach it.
    """

    __slots__ = ("_data",)

    def __init__(self, data: TaviData) -> None:
        """Wrap ``data`` without copying it, so the view stays live as the owner changes it."""
        if not isinstance(data, TaviData):
            raise TypeError(f"ReadOnlyTaviData wraps a TaviData, not {type(data).__name__}.")
        object.__setattr__(self, "_data", data)

    __getattribute__ = _guarded_getattribute

    @property
    def raw_scans(self) -> ReadOnlyBucket[RawScan]:
        """Return a read-only view of the raw scans."""
        return ReadOnlyBucket(lambda: _internal(self, "_data").raw_scans, "raw_scans")

    @property
    def plots(self) -> ReadOnlyBucket[Plot]:
        """Return a read-only view of the plots."""
        return ReadOnlyBucket(lambda: _internal(self, "_data").plots, "plots")

    @property
    def processed_scans(self) -> ReadOnlyBucket[ProcessedScan | HistogramData]:
        """Return a read-only view of the processed scans and histograms."""
        return ReadOnlyBucket(lambda: _internal(self, "_data").processed_scans, "processed_scans")

    @property
    def fits(self) -> ReadOnlyBucket[FitEntry | FitSummary]:
        """Return a read-only view of the fits and fit summaries."""
        return ReadOnlyBucket(lambda: _internal(self, "_data").fits, "fits")

    @property
    def filters(self) -> ReadOnlyBucket[ScanFilter]:
        """Return a read-only view of the saved scan filters."""
        return ReadOnlyBucket(lambda: _internal(self, "_data").filters, "filters")

    def all_scans(self) -> ReadOnlyBucket[Scan]:
        """Return a read-only view of every scan, raw and derived, in one lookup."""
        return ReadOnlyBucket(_internal(self, "_data").all_scans, "all_scans")

    def fetch_by_uuid(self, uuid: UUID) -> RawScan | ProcessedScan | HistogramData | Plot | FitEntry | FitSummary:
        """Return a deep copy of the scan, plot, or fit matching uuid, or raise KeyError."""
        return deepcopy(_internal(self, "_data").fetch_by_uuid(uuid))

    def filter_raw_scans(self, filters: list[ScanFilter]) -> list[UUID]:
        """Return copies of the uuids of the raw scans that pass every filter, in load order."""
        return deepcopy(_internal(self, "_data").filter_raw_scans(filters))

    def snapshot(self) -> TaviData:
        """Return a detached deep copy of the whole TaviData, free to mutate."""
        return _internal(self, "_data").model_copy(deep=True)

    def __getattr__(self, name: str) -> NoReturn:
        """Refuse any attribute outside the read-only API, naming the one asked for."""
        raise ReadOnlyError(f"{type(self).__name__} has no attribute {name!r}. {_ROOT_ONLY}")

    def __setattr__(self, name: str, value: Any) -> NoReturn:
        """Refuse every attribute assignment."""
        _refuse_mutation(self, name)

    def __delattr__(self, name: str) -> NoReturn:
        """Refuse every attribute deletion."""
        _refuse_mutation(self, name)

    def __repr__(self) -> str:
        """Describe the view by the size of each store, never by contents."""
        d = _internal(self, "_data")
        sizes = ", ".join(
            f"{name}={len(getattr(d, name))}" for name in ("raw_scans", "processed_scans", "plots", "fits", "filters")
        )
        return f"{type(self).__name__}({sizes})"


def as_read_only(data: TaviData | ReadOnlyTaviData) -> ReadOnlyTaviData:
    """Return ``data`` as a read-only view, wrapping a TaviData and passing an existing view through."""
    return data if isinstance(data, ReadOnlyTaviData) else ReadOnlyTaviData(data)
