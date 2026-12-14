"""Tests for nested-dict helpers."""

from tavi.meta.mapping import flatten


def test_flatten_joins_nested_keys_with_dots() -> None:
    """Nested keys are joined by their path."""
    assert flatten({"a": 1, "b": {"c": 2, "d": {"e": None}}}) == {"a": 1, "b.c": 2, "b.d.e": None}


def test_flatten_applies_prefix() -> None:
    """A prefix leads every key."""
    assert flatten({"a": {"b": 1}}, "x.") == {"x.a.b": 1}


def test_flatten_keeps_non_dict_values_whole() -> None:
    """Lists are values, not levels, even when they hold dicts."""
    assert flatten({"a": [1, {"b": 2}]}) == {"a": [1, {"b": 2}]}


def test_flatten_drops_empty_nested_dict() -> None:
    """An empty nested dict contributes no keys."""
    assert flatten({"a": {}, "b": 1}) == {"b": 1}
