"""Tests for ReadOnlyError."""

import copy

from tavi.meta.exception.nonrecoverable.base import NonRecoverableError
from tavi.meta.exception.nonrecoverable.read_only_error import ReadOnlyError


def test_read_only_error_is_a_non_recoverable_attribute_error():
    error = ReadOnlyError("Cannot set 'x'.")

    assert isinstance(error, NonRecoverableError)
    assert isinstance(error, AttributeError)
    assert (str(error), error.message, error.stack_trace) == ("Cannot set 'x'.", "Cannot set 'x'.", "")


def test_read_only_error_deep_copies_as_a_tavi_error_does():
    error = ReadOnlyError("Cannot set 'x'.", "trace")

    copied = copy.deepcopy(error)

    assert type(copied) is ReadOnlyError
    assert (copied.message, copied.stack_trace) == ("Cannot set 'x'.", "trace")
