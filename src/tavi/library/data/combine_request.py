"""What a user asked a combination to be, validated as it is built."""

from typing import Optional

from pydantic import BaseModel, Field, model_validator

from tavi.library.data.combine_recipe import (
    AppendSettings,
    ColumnName,
    EqualStepSettings,
    FiniteFloat,
    ModeSettings,
    PositiveFloat,
    ToleranceSettings,
    Weighting,
    check_ordered,
)
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.enum_union import enum_tagged_union
from tavi.library.data.identifier import UUID


class AxisGrid(BaseModel):
    """
    One histogram map axis's Start/Stop/Step, as the panel asks for it; any of them may be left out.

    A blank Start or Stop is read off the data. A blank Step lays one bin per measured position.
    """

    start: Optional[FiniteFloat] = None
    stop: Optional[FiniteFloat] = None
    step: Optional[PositiveFloat] = None

    @model_validator(mode="after")
    def _edges_are_ordered(self) -> "AxisGrid":
        check_ordered(self.start, self.stop, "Start", "Stop")
        return self


class HistogramGridRequest(ModeSettings):
    """
    A histogram as asked for: the counts column, its normalization and a grid rule per map axis.

    Unlike the other modes, what is asked for is not what is recorded: ``CombineModel`` reads
    the data to resolve each axis's rule into the edges ``HistogramSettings`` keeps.
    """

    mode: RebinMode = Field(default=RebinMode.HISTOGRAM, frozen=True)
    z_axis: ColumnName
    normalization: Weighting
    x: AxisGrid = Field(default_factory=AxisGrid)
    y: AxisGrid = Field(default_factory=AxisGrid)


#: One mode's settings, as the visible tab of the Combine panel describes them. The 1D modes
#: are asked for exactly as they are recorded, so they share the recipe's settings models.
CombineRequestSettings = enum_tagged_union(
    "mode",
    {
        RebinMode.NONE: AppendSettings,
        RebinMode.TOLERANCE: ToleranceSettings,
        RebinMode.EQUAL_STEP: EqualStepSettings,
        RebinMode.HISTOGRAM: HistogramGridRequest,
    },
)


class CombineRequest(BaseModel):
    """
    What the user asked a combination to be: its origins, its axes and one mode's settings.

    Every value is typed and checked as the request is built, so one that cannot describe a
    combination is refused there. Only the chosen mode's settings are carried, so a value left
    in another tab of the panel never reaches the combination. What is left to the model is what
    needs the data: that the origins carry the columns, and a histogram grid read off the points.
    """

    source_scan_uuids: list[UUID] = Field(min_length=1)
    x_axis: ColumnName
    y_axis: ColumnName
    settings: CombineRequestSettings = Field(default_factory=AppendSettings)

    @property
    def rebin_mode(self) -> RebinMode:
        """Which combination is asked for."""
        return self.settings.mode
