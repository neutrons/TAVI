"""
Helpers every TAVI model uses to write itself into, and read itself back from, an HDF5 group of a NeXus file.

Each model owns its own ``to_nexus``/``from_nexus``; this module holds only what they share, so that
naming, ordering and value encoding are the same in every corner of a ``.nxstas`` project file.
"""

import json
import re
from typing import TYPE_CHECKING, Any, Self

import numpy as np
from pydantic import TypeAdapter
from pydantic_core import to_jsonable_python

if TYPE_CHECKING:
    import h5py

#: The attribute a dataset carries when its text is JSON rather than the value itself.
ENCODING_ATTR = "encoding"
JSON_ENCODING = "json"

# A name HDF5 refuses: "" and "." (the group itself), and any containing the path separator "/".
# "%" is escaped too, so every escape is reversible; a lone "%" is free to stand for the empty name.
_EMPTY_NAME = "%"
_ESCAPES = {"%": "%25", "/": "%2F"}
_UNESCAPES = {"25": "%", "2F": "/", "2E": "."}
_UNESCAPE_PATTERN = re.compile(r"%(25|2F|2E)")


def escape_name(name: str) -> str:
    """Return ``name`` as a legal HDF5 link name, reversibly - see ``unescape_name``."""
    if name == "":
        return _EMPTY_NAME
    if name == ".":
        return "%2E"
    return "".join(_ESCAPES.get(char, char) for char in name)


def unescape_name(name: str) -> str:
    """Return the name ``escape_name`` was given to produce ``name``."""
    if name == _EMPTY_NAME:
        return ""
    return _UNESCAPE_PATTERN.sub(lambda match: _UNESCAPES[match.group(1)], name)


def make_group(parent: "h5py.Group", name: str, **attrs: Any) -> "h5py.Group":
    """
    Create the child group ``name`` of ``parent``, with ``attrs`` set on it.

    A group made for an item is given no ``NX_class``: the item's ``to_nexus`` sets its own. Only a
    group with no item behind it, such as a store's collection, is given its ``NX_class`` here.

    Order is tracked because HDF5 otherwise lists links alphabetically, and both a scan's
    column order and each project store's load order are part of what is saved.
    """
    group = parent.create_group(name, track_order=True)
    for key, value in attrs.items():
        group.attrs[key] = value
    return group


def _dumps(value: Any) -> str:
    # Python-mode dumping keeps NaN a float, which json.dumps writes as NaN; pydantic's own JSON
    # mode writes null, which a float field then refuses to load (e.g. a fit's NaN chi^2).
    return json.dumps(to_jsonable_python(TypeAdapter(type(value)).dump_python(value)))


def write_json(group: "h5py.Group", name: str, value: Any) -> None:
    """Write ``value`` - a model, dataclass or plain value - as a JSON string dataset ``name`` of ``group``."""
    dataset = group.create_dataset(name, data=_dumps(value))
    dataset.attrs[ENCODING_ATTR] = JSON_ENCODING


def read_json(group: "h5py.Group", name: str) -> Any:
    """Read back the plain value ``write_json`` stored under ``name``, ready to be validated."""
    return json.loads(group[name].asstr()[()])


def _is_native(value: Any) -> bool:
    """Whether HDF5 stores ``value`` as itself: text, a number, or a numeric numpy array such as a UB matrix."""
    if isinstance(value, (str, bool, float, np.bool_, np.number)):
        return True
    if isinstance(value, int):
        return -(2**63) <= value < 2**63
    return isinstance(value, np.ndarray) and value.dtype.kind in "biuf"


def _numpy_to_python(value: Any) -> Any:
    """Fallback for JSON-encoding numpy values nested inside a list or dict."""
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    raise TypeError(f"Cannot save a value of type {type(value).__name__} to a project file.")


def write_value(group: "h5py.Group", name: str, value: Any) -> None:
    """
    Write one metadata value as dataset ``name`` of ``group``: natively if HDF5 can hold it, else as JSON.

    Text, numbers and numeric arrays are stored as themselves so NeXus tools show them plainly;
    anything else (lists, dicts, ``None``, an int too wide for HDF5) is stored as JSON and marked so.
    """
    if _is_native(value):
        group.create_dataset(name, data=value)
        return
    dataset = group.create_dataset(name, data=json.dumps(to_jsonable_python(value, fallback=_numpy_to_python)))
    dataset.attrs[ENCODING_ATTR] = JSON_ENCODING


def read_value(dataset: "h5py.Dataset") -> Any:
    """
    Read back the value ``write_value`` stored in ``dataset``.

    Text and scalars come back as Python ``str``/``int``/``float``/``bool`` and arrays as numpy
    arrays; a numpy scalar therefore returns as the matching Python number, equal in value.
    """
    if dataset.attrs.get(ENCODING_ATTR) == JSON_ENCODING:
        return json.loads(dataset.asstr()[()])
    if dataset.dtype.kind in ("S", "O", "U"):
        return dataset.asstr()[()]
    value = dataset[()]
    return value.item() if dataset.shape == () else value


def write_columns(group: "h5py.Group", columns: dict[str, list[float]]) -> None:
    """Write each named column as a float64 dataset of ``group``, in order."""
    for name, values in columns.items():
        group.create_dataset(escape_name(name), data=np.asarray(values, dtype=float))


def read_columns(group: "h5py.Group") -> dict[str, list[float]]:
    """Read back the columns ``write_columns`` wrote, in the order it wrote them."""
    return {unescape_name(name): dataset[()].tolist() for name, dataset in group.items()}


def read_array(group: "h5py.Group", name: str) -> np.ndarray:
    """Read dataset ``name`` of ``group`` whole, as a numpy array."""
    return group[name][()]


class NexusJsonModel:
    """
    Mixin for a pydantic model saved whole as one JSON dataset, for models that only point at scans.

    A plot, fit or filter holds uuids and panel state rather than data, so it has nothing for a NeXus
    tool to plot; JSON keeps it exact without mapping every nested field to HDF5 by hand.
    """

    #: Name of the dataset holding the model's JSON.
    MODEL_DATASET = "model"

    def to_nexus(self, group: "h5py.Group") -> None:
        """Write this model into ``group``, an empty group the caller created for it."""
        group.attrs["NX_class"] = "NXcollection"
        group.attrs["uuid"] = str(self.uuid)  # type: ignore[attr-defined]
        group.attrs["tavi_class"] = type(self).__name__
        write_json(group, self.MODEL_DATASET, self)

    @classmethod
    def from_nexus(cls, group: "h5py.Group") -> Self:
        """Read a model back from a group that ``to_nexus`` wrote."""
        return cls.model_validate(read_json(group, cls.MODEL_DATASET))  # type: ignore[attr-defined]
