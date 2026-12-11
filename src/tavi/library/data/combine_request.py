"""What a user asked a combination to be, validated as it is built."""

import math
from typing import Annotated, Any, Literal, Optional, Sequence

from pydantic import AfterValidator, BaseModel, Field, model_validator

from tavi.library.data.combine_recipe import (
    AppendSettings,
    ColumnName,
    EqualStepSettings,
    FiniteFloat,
    ModeSettings,
    PositiveFloat,
    ToleranceSettings,
    check_ordered,
)
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.identifier import UUID
from tavi.library.data.normalization import Normalization
from tavi.library.data.scan import ScanMetadata

#: The ``ScanMetadata`` category a combined scan files its request under.
REQUEST_CATEGORY = "Combine Request"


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


class ToleranceRequest(ToleranceSettings):
    """A tolerance rebin as asked for: the recipe's settings plus the normalization to weigh by."""

    normalization: Weighting


class EqualStepRequest(EqualStepSettings):
    """An equal-step rebin as asked for: the recipe's settings plus the normalization to weigh by."""

    normalization: Weighting


class HistogramGridRequest(ModeSettings):
    """
    A histogram as asked for: the counts column, its normalization and a grid rule per map axis.

    Unlike the other modes, the grid asked for is not what is recorded: ``CombineModel`` reads
    the data to resolve each axis's rule into the edges ``HistogramSettings`` keeps.
    """

    mode: Literal[RebinMode.HISTOGRAM] = Field(default=RebinMode.HISTOGRAM, frozen=True)
    z_axis: ColumnName
    normalization: Weighting
    x: AxisGrid = Field(default_factory=AxisGrid)
    y: AxisGrid = Field(default_factory=AxisGrid)


#: One mode's settings, as the visible tab of the Combine panel describes them. The 1D rebins
#: are asked for as they are recorded plus a normalization, which the result keeps in its
#: ``tavimeta`` rather than in its recipe.
CombineRequestSettings = Annotated[
    AppendSettings | ToleranceRequest | EqualStepRequest | HistogramGridRequest, Field(discriminator="mode")
]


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

    def as_metadata(self, source_scan_names: Sequence[str]) -> ScanMetadata:
        """
        Every value of this request as flat key/value metadata, filed under ``REQUEST_CATEGORY``.

        ``source_scan_names`` are the sources' friendly names, in request order, as they were when
        combined - a uuid alone tells the user nothing.
        Nested values are keyed by their path (``normalization.column``, ``x.step``); the settings'
        own fields drop the ``settings.`` prefix, there being only one mode's. A value left blank is
        kept as ``None``, so the metadata says it was left out rather than omitting it.
        """
        if len(source_scan_names) != len(self.source_scan_uuids):
            raise ValueError(
                f"Expected one name per source scan ({len(self.source_scan_uuids)}), got {len(source_scan_names)}."
            )
        dumped = self.model_dump(mode="json")
        settings = dumped.pop("settings")
        uuids = dumped.pop("source_scan_uuids")
        data = {
            "source_scan_uuids": uuids,
            "source_scan_names": list(source_scan_names),
            **_flatten(dumped),
            **_flatten(settings),
        }
        return ScanMetadata(data=data, categories={REQUEST_CATEGORY: list(data)})


def _flatten(values: dict[str, Any], prefix: str = "") -> dict[str, Any]:
    """Flatten nested dicts into one level, joining keys with ``.``."""
    flat: dict[str, Any] = {}
    for key, value in values.items():
        if isinstance(value, dict):
            flat.update(_flatten(value, f"{prefix}{key}."))
        else:
            flat[f"{prefix}{key}"] = value
    return flat
