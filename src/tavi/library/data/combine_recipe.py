"""The inputs a combination was run with, recorded on its result so it can be reproduced."""

from typing import Optional

from pydantic import BaseModel, Field, model_validator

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


class CombineRecipe(BaseModel):
    """
    Everything a combination read: its origins, the columns it carried, and the mode with that mode's settings.

    ``columns`` are exactly the ones the operation was given, in order - ``[x, y, ...]`` for
    a 1D combination and ``[x, y, z, norm]`` for a histogram - so the normalization column of
    a rebin appears both here and in its settings.
    """

    source_scan_uuids: list[UUID]
    columns: list[str]
    settings: CombineSettings
    # Background subtraction is not implemented yet; until it is, this is always None.
    background: Optional[UUID] = None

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
