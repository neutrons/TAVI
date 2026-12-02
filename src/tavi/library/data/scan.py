"""Scan object."""

from typing import Any, Dict, List, Optional, Tuple

from pydantic import BaseModel, Field, model_validator
from pydantic.dataclasses import dataclass

from tavi.library.data.combine_recipe import CombineRecipe
from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.enum_union import check_own_tag, enum_tagged_union
from tavi.library.data.identifier import UUID, UUIDFactory, new_uuid
from tavi.library.data.ndarray import FloatArray, IntArray
from tavi.library.data.normalization import Normalization

# re-exported: UUID lived here before it moved out so that CombineRecipe could use it.
__all__ = ["UUID", "UUIDFactory", "new_uuid"]


class ScanData(BaseModel):
    """
    Multicolumn data from triple-axis scans.

    Should contain {column_name: list[float,...]}.
    """

    data: Dict[str, list[float]] = Field(default_factory=dict)

    def __getattr__(self, key: str) -> list[float]:
        """Allow access as ScanData.h etc."""
        if key in self.data:
            return self.data[key]
        raise AttributeError(
            f"{self.__class__.__name__!s} has no attribute {key!r}. Valid columns are: {list(self.data.keys())}"
        )

    def __dir__(self) -> list[str]:
        """Allow tab suggestion."""
        return sorted(set(super().__dir__()) | set(self.data))


class ScanMetadata(BaseModel):
    """
    Meta data associated with a triple-axis scan.

    Should contain {name: metadata} and loader: loaderENUM. Each should be created as attributes during loading event.

    ``data`` stays a flat {field_name: value} mapping. ``categories`` maps a front end display name to the list
    of ``data`` keys that belong under it, e.g. {"ORNL Metadata": ["scan", "proposal", ...]}. This decouples how
    the frontend groups/labels metadata for display from the (flat) storage layout, without disturbing the
    single-level ``.`` access to fields.
    """

    data: Dict[str, Any] = Field(default_factory=dict)
    categories: Dict[str, List[str]] = Field(default_factory=dict)

    def __getattr__(self, key: str) -> Any:
        """Allow access as ScanData.h etc."""
        if key in self.data:
            return self.data[key]
        raise AttributeError(
            f"{self.__class__.__name__!s} has no attribute {key!r}. Valid columns are: {list(self.data.keys())}"
        )

    def __dir__(self) -> list[str]:
        """Allow tab suggestion."""
        return sorted(set(super().__dir__()) | set(self.data))

    def by_category(self) -> Dict[str, Any]:
        """Return data grouped by front end category display name, for display purposes."""
        return {
            display_name: {key: self.data[key] for key in keys if key in self.data}
            for display_name, keys in self.categories.items()
        }


def metadata_label(metadata: ScanMetadata, key: str) -> str:
    """
    A "Set Title" label: the value ``metadata`` holds under ``key``, or ``key`` itself when it holds none.

    A key no scan carries is the user's own text. A field the scan has but left blank (SPICE files
    often carry an empty ``scan_title``) gives ``""``, so the caller can fall back to the scan's name.
    """
    value = metadata.data.get(key)
    return key if value is None else str(value)


@dataclass
class TaviMetadata:
    """
    Tavi specific meta data.

    Args:
        default_axis:Tuple[str, str]
        normalization: what the intensity is counted against, ``None`` for an unweighted append.

    """

    default_axis: Tuple[str, str]
    friendly_name: str
    friendly_path: str
    normalization: Optional[Normalization] = None


@dataclass
class Provenance:
    """
    History of the Scan class..

    Args:
        raw_file: path of the raw scan file.
        contributing_scans: dict[uuid, weight]

    """

    raw_file: str
    contributing_scans: Dict[UUID, int]


@dataclass
class Scan:
    """
    Tavi scan data class.

    Represents a single scan within a Tavi project, containing both raw measurement
    data and associated metadata.

    Attributes:
        uuid: a string representing a universally unique identifier.
        data (Data): Numerical measurement arrays collected during the scan
            (e.g., motor positions, detector counts, temperatures).
        metadata (MetaData): Descriptive information about the scan
            (e.g., experiment details, instrument settings, sample information).
        tavimeta: tavi specific MetaData. Always have both read/write permission.
        prov (Provenance): History of the scan object.

    """

    uuid: UUID
    data: ScanData
    metadata: ScanMetadata
    tavimeta: TaviMetadata
    prov: Provenance


class RawScan(BaseModel, Scan):
    """
    Raw scan class.

    Inherit from Scan but set uuid, data, metadata, prov as read-only. tavimeta is still writable.
    """

    uuid: UUID = Field(frozen=True)
    data: ScanData = Field(frozen=True)
    metadata: ScanMetadata = Field(frozen=True)
    tavimeta: TaviMetadata = Field(frozen=False)
    prov: Provenance = Field(frozen=True)


class ProcessedScan(BaseModel, Scan):
    """
    A combined scan: appended or rebinned origins. Same as Scan, all fields read/write-able.

    ``recipe`` records what the combination read, so it can be rerun from the origins.
    ``dimension`` is always ``ScanDimension.ONE_D``; it is stored so a saved project says which kind of
    combined scan each entry is, rather than leaving a loader to infer it from the fields.
    """

    dimension: ScanDimension = Field(default=ScanDimension.ONE_D, frozen=True)
    recipe: CombineRecipe

    @model_validator(mode="after")
    def _recipe_matches_dimension(self) -> "ProcessedScan":
        check_own_tag(self, "dimension")
        _check_recipe_dimension(self.dimension, self.recipe)
        return self


class HistogramData(BaseModel, Scan):
    """
    A scan binned onto a regular 2D intensity map, every grid shaped ``(n_x, n_y)``. All fields read/write-able.

    Carries the ``Scan`` fields like any derived scan, plus the map: bin edges and centres per
    axis and the per-bin ``intensity``, ``error``, point ``counts`` and summed ``norm_sums``,
    with ``NaN`` intensity and error where no point fell. Every grid is the numpy array
    ``numpy.histogramdd`` produced, so its shape travels with it, and serializes to JSON as
    nested lists. The x and y column names live in ``tavimeta.default_axis``, where every scan
    keeps its axes; ``intensity_name`` names the column the intensity was binned from, and
    ``recipe`` what the map was binned from, so it can be rerun from the origins.
    ``dimension`` is always ``ScanDimension.TWO_D``, stored for the same reason as on ``ProcessedScan``.
    """

    dimension: ScanDimension = Field(default=ScanDimension.TWO_D, frozen=True)
    recipe: CombineRecipe
    intensity_name: str
    x_edges: FloatArray
    y_edges: FloatArray
    x_centers: FloatArray
    y_centers: FloatArray
    intensity: FloatArray
    error: FloatArray
    counts: IntArray
    norm_sums: FloatArray

    @model_validator(mode="after")
    def _recipe_matches_dimension(self) -> "HistogramData":
        check_own_tag(self, "dimension")
        _check_recipe_dimension(self.dimension, self.recipe)
        return self


def _check_recipe_dimension(dimension: ScanDimension, recipe: CombineRecipe) -> None:
    """Refuse a combined scan whose recipe would rerun into the other kind of scan."""
    if recipe.dimension is not dimension:
        raise ValueError(f"A {dimension} combined scan cannot carry a {recipe.dimension} ({recipe.mode}) recipe.")


# Either kind of combined scan, told apart by its stored ``dimension`` rather than by which fields it has.
CombinedScan = enum_tagged_union("dimension", {ScanDimension.ONE_D: ProcessedScan, ScanDimension.TWO_D: HistogramData})
