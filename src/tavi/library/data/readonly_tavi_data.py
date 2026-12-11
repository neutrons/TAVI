"""Read-only wrapper around a TaviData, for handing the project's state to code that must not own it."""

from copy import deepcopy
from typing import Any, NoReturn

from tavi.library.data.fit_entry import FitEntry, FitSummary
from tavi.library.data.plot import Plot
from tavi.library.data.scan import UUID, HistogramData, ProcessedScan, RawScan
from tavi.library.data.tavi_data import TaviData

_ROOT_ONLY = "State is managed at the application root, not here."


class ReadOnlyError(AttributeError):
    """Raised when a consumer of a read-only wrapper tries to change or reach past it."""


def _refuse_mutation(wrapper: object, name: str) -> NoReturn:
    raise ReadOnlyError(f"Cannot set or delete {name!r}: {type(wrapper).__name__} is read-only. {_ROOT_ONLY}")


def _is_private(name: str) -> bool:
    """Return whether ``name`` is internal state: a leading underscore that is not a dunder."""
    return name.startswith("_") and not (name.startswith("__") and name.endswith("__"))


def _internal(wrapper: object, name: str) -> Any:
    """Read a private slot from inside the module, past the guard that refuses it to callers."""
    return object.__getattribute__(wrapper, name)


class ReadOnlyTaviData:
    """
    Read-only wrapper around a TaviData that answers lookups by uuid and nothing else.

    Every item handed out is a deep copy, so a consumer can inspect and transform what it gets
    without changing the project's state. Anything outside ``fetch_by_uuid`` raises
    ``ReadOnlyError`` - the stores, ``all_scans`` and ``purge`` included - as does assigning,
    deleting or reading a private name. A consumer that needs more asks for a named query here,
    rather than being handed a store to walk.

    This guards against misuse, not a determined caller: Python has no truly private state, and
    ``object.__getattribute__`` or the slot descriptor still reach the wrapped TaviData.
    """

    __slots__ = ("_data",)

    def __init__(self, data: TaviData) -> None:
        """Wrap ``data`` without copying it, so the wrapper stays live as the owner changes it."""
        if not isinstance(data, TaviData):
            raise TypeError(f"ReadOnlyTaviData wraps a TaviData, not {type(data).__name__}.")
        object.__setattr__(self, "_data", data)

    def __getattribute__(self, name: str) -> Any:
        """Resolve ``name`` as usual, refusing private names so the wrapped TaviData stays out of reach."""
        if _is_private(name):
            raise ReadOnlyError(f"{type(self).__name__} does not expose {name!r}. {_ROOT_ONLY}")
        return object.__getattribute__(self, name)

    def fetch_by_uuid(self, uuid: UUID) -> RawScan | ProcessedScan | HistogramData | Plot | FitEntry | FitSummary:
        """Return a deep copy of the scan, plot, or fit matching uuid, or raise KeyError."""
        return deepcopy(_internal(self, "_data").fetch_by_uuid(uuid))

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
        """Describe the wrapper by the size of each store, never by contents."""
        d = _internal(self, "_data")
        sizes = ", ".join(
            f"{name}={len(getattr(d, name))}" for name in ("raw_scans", "processed_scans", "plots", "fits", "filters")
        )
        return f"{type(self).__name__}({sizes})"


def as_read_only(data: TaviData | ReadOnlyTaviData) -> ReadOnlyTaviData:
    """Return ``data`` read-only, wrapping a TaviData and passing an existing wrapper through."""
    return data if isinstance(data, ReadOnlyTaviData) else ReadOnlyTaviData(data)
