"""Scan object."""

import json
from typing import TYPE_CHECKING, Annotated, Any, Dict, List, Literal, Optional, Self, Tuple

import numpy as np
from pydantic import BaseModel, Field, model_validator
from pydantic.dataclasses import dataclass

from tavi.library.data.combine_recipe import CombineRecipe
from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.identifier import UUID, UUIDFactory, new_uuid
from tavi.library.data.nexus_io import (
    escape_name,
    make_group,
    read_array,
    read_columns,
    read_json,
    read_value,
    unescape_name,
    write_columns,
    write_json,
    write_value,
)
from tavi.library.data.normalization import Normalization
from tavi.meta.ndarray import FloatArray, IntArray

if TYPE_CHECKING:
    import h5py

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

    def to_nexus(self, group: "h5py.Group") -> None:
        """Make ``group`` an NXdata holding each column as a float64 dataset, in column order."""
        group.attrs["NX_class"] = "NXdata"
        write_columns(group, self.data)

    @classmethod
    def from_nexus(cls, group: "h5py.Group") -> Self:
        """Read the columns back from a group that ``to_nexus`` wrote."""
        return cls(data=read_columns(group))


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

    def to_nexus(self, group: "h5py.Group") -> None:
        """Make ``group`` an NXcollection of one dataset per field, with the categories as a JSON attribute."""
        group.attrs["NX_class"] = "NXcollection"
        group.attrs["categories"] = json.dumps(self.categories)
        for key, value in self.data.items():
            write_value(group, escape_name(key), value)

    @classmethod
    def from_nexus(cls, group: "h5py.Group") -> Self:
        """Read the fields and categories back from a group that ``to_nexus`` wrote."""
        data = {unescape_name(name): read_value(dataset) for name, dataset in group.items()}
        return cls(data=data, categories=json.loads(group.attrs["categories"]))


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

    def to_nexus(self, group: "h5py.Group") -> None:
        """
        Write this scan into ``group``, an empty group the caller created for it, as an NXentry.

        The columns go in an NXdata whose signal and axes are the scan's default axes, so a NeXus
        viewer plots the scan as TAVI does; the TAVI-only fields go in alongside as JSON.
        """
        group.attrs["NX_class"] = "NXentry"
        group.attrs["uuid"] = str(self.uuid)
        group.attrs["default"] = "data"
        group.create_dataset("title", data=self.tavimeta.friendly_name)

        data = make_group(group, "data")
        self.data.to_nexus(data)
        # NXdata names its signal and axes by dataset, so only columns the scan really has are named.
        x_name, y_name = self.tavimeta.default_axis
        if y_name in self.data.data:
            data.attrs["signal"] = escape_name(y_name)
        if x_name in self.data.data:
            data.attrs["axes"] = escape_name(x_name)

        self.metadata.to_nexus(make_group(group, "metadata"))

        tavi = make_group(group, "tavi", NX_class="NXcollection")
        write_json(tavi, "tavimeta", self.tavimeta)
        write_json(tavi, "prov", self.prov)

    @classmethod
    def _nexus_fields(cls, group: "h5py.Group") -> dict[str, Any]:
        """The fields ``to_nexus`` wrote, as a dict to validate; a subclass adds its own to them."""
        return {
            "uuid": group.attrs["uuid"],
            "data": ScanData.from_nexus(group["data"]),
            "metadata": ScanMetadata.from_nexus(group["metadata"]),
            "tavimeta": read_json(group["tavi"], "tavimeta"),
            "prov": read_json(group["tavi"], "prov"),
        }

    @classmethod
    def from_nexus(cls, group: "h5py.Group") -> Self:
        """Read a scan of this class back from the group ``to_nexus`` wrote; only the model subclasses can."""
        return cls.model_validate(cls._nexus_fields(group))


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
    A scan derived from raw scans: appended or rebinned origins. Same as Scan, all fields read/write-able.

    ``recipe`` records what produced it, so it can be rerun from the origins.
    ``dimension`` is stored so a saved project says which kind of processed scan each entry
    is, rather than leaving a loader to infer it from the fields; a plain ``ProcessedScan`` is
    always ``ScanDimension.ONE_D``.
    """

    dimension: Literal[ScanDimension.ONE_D] = Field(default=ScanDimension.ONE_D, frozen=True)
    recipe: CombineRecipe

    @model_validator(mode="after")
    def _recipe_matches_dimension(self) -> "ProcessedScan":
        if self.recipe.dimension is not self.dimension:
            raise ValueError(
                f"A {self.dimension} processed scan cannot carry a {self.recipe.dimension} ({self.recipe.mode}) recipe."
            )
        return self

    def to_nexus(self, group: "h5py.Group") -> None:
        """Write this scan as a raw one is written, plus its dimension and the recipe that produced it."""
        super().to_nexus(group)
        group.attrs["dimension"] = str(self.dimension)
        write_json(group["tavi"], "recipe", self.recipe)

    @classmethod
    def _nexus_fields(cls, group: "h5py.Group") -> dict[str, Any]:
        """The raw scan's fields, plus the dimension and recipe."""
        return super()._nexus_fields(group) | {
            "dimension": group.attrs["dimension"],
            "recipe": read_json(group["tavi"], "recipe"),
        }


class HistogramData(ProcessedScan):
    """
    A processed scan binned onto a regular 2D intensity map, every grid shaped ``(n_x, n_y)``.

    Carries the ``ProcessedScan`` fields, plus the map: bin edges and centres per axis and the
    per-bin ``intensity``, ``error``, point ``counts`` and summed ``norm_sums``, with ``NaN``
    intensity and error where no point fell. Every grid is the numpy array
    ``numpy.histogramdd`` produced, so its shape travels with it, and serializes to JSON as
    nested lists. The x and y column names live in ``tavimeta.default_axis``, where every scan
    keeps its axes; ``intensity_name`` names the column the intensity was binned from.
    ``dimension`` is always ``ScanDimension.TWO_D``.
    """

    # narrows the parent's tag to this class's own, which is what tells the two apart when a project is loaded.
    dimension: Literal[ScanDimension.TWO_D] = Field(default=ScanDimension.TWO_D, frozen=True)  # type: ignore[assignment]
    intensity_name: str
    x_edges: FloatArray
    y_edges: FloatArray
    x_centers: FloatArray
    y_centers: FloatArray
    intensity: FloatArray
    error: FloatArray
    counts: IntArray
    norm_sums: FloatArray

    # The Data File tab's grid takes named columns, as ``ScanData.data`` holds them; the map lives in
    # 2D numpy grids instead, so it is flattened here to be listed there like any scan's data.
    def columns(self) -> dict[str, list]:
        """
        The map as named columns, one row per bin: x and y centres, intensity, error, point count and summed norm.

        Bins run along y within x, the order ``numpy.histogramdd`` lays them out; empty bins keep their ``NaN``.
        """
        x_name, y_name = self.tavimeta.default_axis
        x_centers, y_centers = np.meshgrid(self.x_centers, self.y_centers, indexing="ij")
        norm_name = self.tavimeta.normalization.column if self.tavimeta.normalization is not None else "norm"
        return {
            x_name: x_centers.ravel().tolist(),
            y_name: y_centers.ravel().tolist(),
            self.intensity_name: self.intensity.ravel().tolist(),
            "error": self.error.ravel().tolist(),
            "counts": self.counts.ravel().tolist(),
            norm_name: self.norm_sums.ravel().tolist(),
        }

    def to_nexus(self, group: "h5py.Group") -> None:
        """
        Write this map as a processed scan is written, plus the map itself as the entry's default NXdata.

        The intensity is the signal over the bin centres, so a NeXus viewer shows the map; the
        errors follow NeXus's ``<signal>_errors`` naming, and the edges ride along for an exact reload.
        """
        super().to_nexus(group)
        group.attrs["default"] = "histogram"
        x_name, y_name = self.tavimeta.default_axis
        histogram = make_group(
            group,
            "histogram",
            NX_class="NXdata",
            signal="intensity",
            axes=["x_centers", "y_centers"],
            x_centers_indices=0,
            y_centers_indices=1,
            intensity_name=self.intensity_name,
        )
        histogram.create_dataset("intensity", data=self.intensity)
        histogram.create_dataset("intensity_errors", data=self.error)
        histogram.create_dataset("x_centers", data=self.x_centers).attrs["long_name"] = x_name
        histogram.create_dataset("y_centers", data=self.y_centers).attrs["long_name"] = y_name
        histogram.create_dataset("x_edges", data=self.x_edges)
        histogram.create_dataset("y_edges", data=self.y_edges)
        histogram.create_dataset("counts", data=self.counts)
        histogram.create_dataset("norm_sums", data=self.norm_sums)

    @classmethod
    def _nexus_fields(cls, group: "h5py.Group") -> dict[str, Any]:
        """The processed scan's fields, plus the map."""
        histogram = group["histogram"]
        return super()._nexus_fields(group) | {
            "intensity_name": histogram.attrs["intensity_name"],
            "intensity": read_array(histogram, "intensity"),
            "error": read_array(histogram, "intensity_errors"),
            "x_centers": read_array(histogram, "x_centers"),
            "y_centers": read_array(histogram, "y_centers"),
            "x_edges": read_array(histogram, "x_edges"),
            "y_edges": read_array(histogram, "y_edges"),
            "counts": read_array(histogram, "counts"),
            "norm_sums": read_array(histogram, "norm_sums"),
        }


#: A stored processed scan read back as the class its ``dimension`` names, so a saved histogram
#: does not load as a plain ``ProcessedScan`` and lose its map.
StoredProcessedScan = Annotated[ProcessedScan | HistogramData, Field(discriminator="dimension")]
