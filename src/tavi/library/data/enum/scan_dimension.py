"""Enumeration of the shapes a processed scan's data can take."""

from enum import StrEnum


class ScanDimension(StrEnum):
    """Whether a processed scan is a 1D scan of columns or a 2D intensity map."""

    ONE_D = "1d"
    TWO_D = "2d"
