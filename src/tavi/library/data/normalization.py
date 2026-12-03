"""What a scan's intensity is counted against."""

from pydantic import BaseModel


class Normalization(BaseModel):
    """
    Intensity is per ``value`` of ``column``: ``("time", 10)`` counted for 10 s, ``("monitor", 1e4)`` per 1e4 monitor.

    A raw scan's is the preset it was counted with; a rebinned scan's is the column it was
    weighted by and the ``multiplication`` it was scaled to.
    """

    column: str
    value: float = 1.0
