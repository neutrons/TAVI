"""Error raised when a project file cannot be read back as a TAVI project."""

from tavi.meta.exception.nonrecoverable.base import NonRecoverableError


class ProjectFileError(NonRecoverableError):
    """Raised when a file is not a TAVI project, is from a newer TAVI, or holds an item that no longer validates."""

    def __init__(self, message: str, stack_trace: str = "") -> None:
        """Initialize with ``message``; the stack trace defaults to empty, the error being raised in place."""
        super().__init__(message, stack_trace)
