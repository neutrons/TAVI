"""The inputs a combination was run with, recorded on its result so it can be reproduced."""

from typing import Annotated, Literal, Optional, Sequence

from pydantic import BaseModel, Field, StringConstraints, field_validator, model_validator

from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.identifier import UUID

#: A number that has to be usable as a bin coordinate.
FiniteFloat = Annotated[float, Field(allow_inf_nan=False)]
#: A bin width, tolerance or scale: NaN would pass a bare positivity check and poison every bin.
PositiveFloat = Annotated[float, Field(gt=0, allow_inf_nan=False)]
#: A column name as typed, with surrounding whitespace dropped and blank refused.
ColumnName = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1)]


def check_ordered(start: Optional[float], stop: Optional[float], start_label: str, stop_label: str) -> None:
    """Refuse a pair of outer edges whose upper does not lie above its lower; either left out is fine."""
    if start is not None and stop is not None and stop <= start:
        raise ValueError(
            f"{stop_label} must be greater than {start_label}, got {start_label.lower()}={start!r}, "
            f"{stop_label.lower()}={stop!r}."
        )


class ModeSettings(BaseModel):
    """
    A combination mode's settings, each class tagged with its own ``mode``.

    Each subclass types ``mode`` as a ``Literal`` of its own member, so pydantic refuses any
    other member and can pick the class out of a union by it.
    """


class AppendSettings(ModeSettings):
    """Lay the origins end to end, unweighted."""

    mode: Literal[RebinMode.NONE] = Field(default=RebinMode.NONE, frozen=True)


class ToleranceSettings(ModeSettings):
    """Merge the appended points that agree along the first column to within ``tol``."""

    mode: Literal[RebinMode.TOLERANCE] = Field(default=RebinMode.TOLERANCE, frozen=True)
    tol: PositiveFloat


class EqualStepSettings(ModeSettings):
    """
    Bin the appended points along the first column into bins of width ``step``.

    ``start`` and ``finish`` are the outer edges as given; ``None`` reads that edge off the
    origins' data, which raw scans never change, so rerunning lays the same grid.
    """

    mode: Literal[RebinMode.EQUAL_STEP] = Field(default=RebinMode.EQUAL_STEP, frozen=True)
    step: PositiveFloat
    start: Optional[FiniteFloat] = None
    finish: Optional[FiniteFloat] = None

    @model_validator(mode="after")
    def _edges_are_ordered(self) -> "EqualStepSettings":
        check_ordered(self.start, self.finish, "Start", "Stop")
        return self


class HistogramSettings(ModeSettings):
    """
    Bin the appended points over the first two columns into a 2D map.

    The edges are the grid the map was actually laid on, however it was asked for - a bin
    count, Start/Stop/Step, one bin per measured position - so rerunning needs no rule to replay.
    """

    mode: Literal[RebinMode.HISTOGRAM] = Field(default=RebinMode.HISTOGRAM, frozen=True)
    x_edges: list[FiniteFloat]
    y_edges: list[FiniteFloat]

    @field_validator("x_edges", "y_edges")
    @classmethod
    def _edges_bound_bins(cls, edges: list[float]) -> list[float]:
        """Refuse edges that bound no bin, or bins of no width."""
        if len(edges) < 2 or any(high <= low for low, high in zip(edges, edges[1:])):
            raise ValueError(f"Histogram edges must be at least two strictly increasing values, got {edges}.")
        return edges


CombineSettings = Annotated[
    AppendSettings | ToleranceSettings | EqualStepSettings | HistogramSettings, Field(discriminator="mode")
]


class CombineSource(BaseModel):
    """One origin of a combination and its place in it: ``order`` 0 is laid down first, then 1, and so on."""

    order: int
    uuid: UUID


def sources_in_order(uuids: Sequence[UUID]) -> list[CombineSource]:
    """Number ``uuids`` in the order given, which is the order a combination appends them."""
    return [CombineSource(order=order, uuid=uuid) for order, uuid in enumerate(uuids)]


class CombineRecipe(BaseModel):
    """
    Everything a combination read: its origins, the columns it carried, and the mode with that mode's settings.

    Each origin states its ``order`` rather than leaving it to its place in a list, because
    the order is part of the result - the append lays rows down in it, and the friendly name
    joins names in it - so a saved recipe says so outright.

    ``columns`` are exactly the ones the operation was given, in order - ``[x, y, ...]`` for
    a 1D combination and ``[x, y, z, norm]`` for a histogram.

    A rebin's normalization is not part of the recipe: the result records it in
    ``tavimeta.normalization``, and a rerun reads it from there.
    """

    sources: list[CombineSource]
    columns: list[ColumnName]
    settings: CombineSettings

    @field_validator("sources")
    @classmethod
    def _orders_are_a_sequence(cls, sources: list[CombineSource]) -> list[CombineSource]:
        """Refuse gaps and repeats in the orders, and keep the sources sorted by them."""
        ordered = sorted(sources, key=lambda source: source.order)
        orders = [source.order for source in ordered]
        if orders != list(range(len(ordered))):
            raise ValueError(f"Combine source orders must be 0 to {len(ordered) - 1}, each once, got {orders}.")
        return ordered

    @property
    def source_scan_uuids(self) -> list[UUID]:
        """The origins' uuids in the order they were combined."""
        return [source.uuid for source in self.sources]

    @property
    def mode(self) -> RebinMode:
        """Which combination this was."""
        return self.settings.mode

    @property
    def dimension(self) -> ScanDimension:
        """Whether the combination produces a 2D map or a 1D scan - the result's own ``dimension``."""
        if self.mode in (RebinMode.NONE, RebinMode.TOLERANCE, RebinMode.EQUAL_STEP):
            return ScanDimension.ONE_D
        if self.mode is RebinMode.HISTOGRAM:
            return ScanDimension.TWO_D
        raise ValueError(f"Combine mode not recognized: {self.mode=}")

    @property
    def is_2d(self) -> bool:
        """Whether the combination produced a 2D map rather than a 1D scan."""
        return self.dimension is ScanDimension.TWO_D
