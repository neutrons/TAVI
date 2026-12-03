"""Enumeration of the shapes a combined scan's data can take."""

from enum import StrEnum


class ScanDimension(StrEnum):
    """Whether a combined scan is a 1D scan of columns or a 2D intensity map."""

    ONE_D = "1d"
    TWO_D = "2d"
