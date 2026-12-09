"""Numpy array field types that round-trip through JSON."""

from typing import Annotated

import numpy as np
from pydantic import PlainSerializer, PlainValidator, WithJsonSchema

# Python-mode dumps and deep copies keep the array; only JSON turns it into nested lists, and
# a NaN there becomes null - which ``np.asarray(..., dtype=float)`` reads back as NaN.
FloatArray = Annotated[
    np.ndarray,
    PlainValidator(lambda value: np.asarray(value, dtype=float)),
    PlainSerializer(lambda array: array.tolist(), when_used="json"),
    WithJsonSchema({"type": "array", "items": {}}),
]

IntArray = Annotated[
    np.ndarray,
    PlainValidator(lambda value: np.asarray(value, dtype=int)),
    PlainSerializer(lambda array: array.tolist(), when_used="json"),
    WithJsonSchema({"type": "array", "items": {}}),
]
