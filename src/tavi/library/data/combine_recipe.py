"""The inputs a combination was run with, recorded on its result so it can be reproduced."""

import math
from typing import Annotated, Optional, Sequence

from pydantic import AfterValidator, BaseModel, Field, StringConstraints, field_validator, model_validator

from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.enum_union import check_own_tag, enum_tagged_union
from tavi.library.data.identifier import UUID
from tavi.library.data.normalization import Normalization

#: A number that has to be usable as a bin coordinate.
FiniteFloat = Annotated[float, Field(allow_inf_nan=False)]
#: A bin width, tolerance or scale: NaN would pass a bare positivity check and poison every bin.
PositiveFloat = Annotated[float, Field(gt=0, allow_inf_nan=False)]
#: A column name as typed, with surrounding whitespace dropped and blank refused.
ColumnName = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1)]


def _weighting(normalization: Normalization) -> Normalization:
    """A rebin's normalization: a column to weigh by and a positive, finite scale."""
    column = normalization.column.strip()
    if not column:
        raise ValueError("Binning data require a normalization column, either mcu or time.")
    if not math.isfinite(normalization.value) or normalization.value <= 0:
        raise ValueError(f"Multiplication must be a positive, finite number, got {normalization.value!r}.")
    return normalization.model_copy(update={"column": column})


#: The ``Normalization`` a rebin weighs by. A raw scan's preset may be blank or zero; a rebin's may not.
Weighting = Annotated[Normalization, AfterValidator(_weighting)]


def check_ordered(start: Optional[float], stop: Optional[float], start_label: str, stop_label: str) -> None:
    """Refuse a pair of outer edges whose upper does not lie above its lower; either left out is fine."""
    if start is not None and stop is not None and stop <= start:
        raise ValueError(
            f"{stop_label} must be greater than {start_label}, got {start_label.lower()}={start!r}, "
            f"{stop_label.lower()}={stop!r}."
        )


class ModeSettings(BaseModel):
    """A combination mode's settings, each class fixed to its own ``mode``."""

    @model_validator(mode="after")
    def _mode_is_own(self) -> "ModeSettings":
        check_own_tag(self, "mode")
        return self


class AppendSettings(ModeSettings):
    """Lay the origins end to end, unweighted."""

    mode: RebinMode = Field(default=RebinMode.NONE, frozen=True)


class ToleranceSettings(ModeSettings):
    """Merge the appended points that agree along the first column to within ``tol``, weighted by ``normalization``."""

    mode: RebinMode = Field(default=RebinMode.TOLERANCE, frozen=True)
    tol: PositiveFloat
    normalization: Weighting


class EqualStepSettings(ModeSettings):
    """
    Bin the appended points along the first column into bins of width ``step``, weighted by ``normalization``.

    ``start`` and ``finish`` are the outer edges as given; ``None`` reads that edge off the
    origins' data, which raw scans never change, so rerunning lays the same grid.
    """

    mode: RebinMode = Field(default=RebinMode.EQUAL_STEP, frozen=True)
    step: PositiveFloat
    start: Optional[FiniteFloat] = None
    finish: Optional[FiniteFloat] = None
    normalization: Weighting

    @model_validator(mode="after")
    def _edges_are_ordered(self) -> "EqualStepSettings":
        check_ordered(self.start, self.finish, "Start", "Stop")
        return self


class HistogramSettings(ModeSettings):
    """
    Bin the appended points over the first two columns into a 2D map, weighted by ``normalization``.

    The edges are the grid the map was actually laid on, however it was asked for - a bin
    count, Start/Stop/Step, one bin per measured position - so rerunning needs no rule to replay.
    """

    mode: RebinMode = Field(default=RebinMode.HISTOGRAM, frozen=True)
    x_edges: list[FiniteFloat]
    y_edges: list[FiniteFloat]
    normalization: Weighting

    @field_validator("x_edges", "y_edges")
    @classmethod
    def _edges_bound_bins(cls, edges: list[float]) -> list[float]:
        """Refuse edges that bound no bin, or bins of no width."""
        if len(edges) < 2 or any(high <= low for low, high in zip(edges, edges[1:])):
            raise ValueError(f"Histogram edges must be at least two strictly increasing values, got {edges}.")
        return edges


CombineSettings = enum_tagged_union(
    "mode",
    {
        RebinMode.NONE: AppendSettings,
        RebinMode.TOLERANCE: ToleranceSettings,
        RebinMode.EQUAL_STEP: EqualStepSettings,
        RebinMode.HISTOGRAM: HistogramSettings,
    },
)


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
    a 1D combination and ``[x, y, z, norm]`` for a histogram - so the normalization column of
    a rebin appears both here and in its settings.
    """

    sources: list[CombineSource]
    columns: list[ColumnName]
    settings: CombineSettings
    # Background subtraction is not implemented yet; until it is, this is always None.
    background: Optional[UUID] = None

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
        return ScanDimension.TWO_D if self.mode is RebinMode.HISTOGRAM else ScanDimension.ONE_D

    @property
    def is_2d(self) -> bool:
        """Whether the combination produced a 2D map rather than a 1D scan."""
        return self.dimension is ScanDimension.TWO_D
