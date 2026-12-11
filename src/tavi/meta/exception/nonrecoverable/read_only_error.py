"""Error raised when code tries to change, or reach past, state it was handed read-only."""

from tavi.meta.exception.nonrecoverable.base import NonRecoverableError


class ReadOnlyError(NonRecoverableError, AttributeError):
    """
    Raised when a consumer of a read-only wrapper tries to change or reach past it.

    An ``AttributeError`` too, because the wrapper raises it from ``__getattr__``, where Python
    expects one: ``hasattr`` and ``getattr`` with a default then answer rather than crash. Frozen
    dataclasses refuse assignment the same way.
    """

    def __init__(self, message: str, stack_trace: str = "") -> None:
        """Initialize with ``message``; the stack trace defaults to empty, the error being raised in place."""
        super().__init__(message, stack_trace)
