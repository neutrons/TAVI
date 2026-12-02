"""The inputs a combination was run with, recorded on its result so it can be reproduced."""

from typing import Optional, Sequence

from pydantic import BaseModel, Field, field_validator, model_validator

from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.enum_union import check_own_tag, enum_tagged_union
from tavi.library.data.identifier import UUID
from tavi.library.data.normalization import Normalization


class _Settings(BaseModel):
    """A combination mode's settings, each class fixed to its own ``mode``."""

    @model_validator(mode="after")
    def _mode_is_own(self) -> "_Settings":
        check_own_tag(self, "mode")
        return self


class AppendSettings(_Settings):
    """Lay the origins end to end, unweighted."""

    mode: RebinMode = Field(default=RebinMode.NONE, frozen=True)


class ToleranceSettings(_Settings):
    """Merge the appended points that agree along the first column to within ``tol``, weighted by ``normalization``."""

    mode: RebinMode = Field(default=RebinMode.TOLERANCE, frozen=True)
    tol: float
    normalization: Normalization


class EqualStepSettings(_Settings):
    """
    Bin the appended points along the first column into bins of width ``step``, weighted by ``normalization``.

    ``start`` and ``finish`` are the outer edges as given; ``None`` reads that edge off the
    origins' data, which raw scans never change, so rerunning lays the same grid.
    """

    mode: RebinMode = Field(default=RebinMode.EQUAL_STEP, frozen=True)
    step: float
    start: Optional[float] = None
    finish: Optional[float] = None
    normalization: Normalization


class HistogramSettings(_Settings):
    """
    Bin the appended points over the first two columns into a 2D map, weighted by ``normalization``.

    The edges are the grid the map was actually laid on, however it was asked for - a bin
    count, Start/Stop/Step, one bin per measured position - so rerunning needs no rule to replay.
    """

    mode: RebinMode = Field(default=RebinMode.HISTOGRAM, frozen=True)
    x_edges: list[float]
    y_edges: list[float]
    normalization: Normalization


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
    columns: list[str]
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
