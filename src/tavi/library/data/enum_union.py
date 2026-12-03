"""Unions of pydantic models told apart by an enum each one stores, rather than by a ``Literal``."""

from enum import StrEnum
from typing import Annotated, Any, Union

from pydantic import BaseModel, Discriminator, Tag


def enum_tagged_union(field: str, members: dict[StrEnum, type[BaseModel]]) -> Any:
    """
    A union of ``members``, each chosen by the enum value it stores in ``field`` - in Python or read from JSON.

    Each member declares ``field`` as the enum with its own member as a frozen default, and
    calls ``check_own_tag`` so it cannot be built carrying another member's value.
    """

    def tag_of(value: Any) -> Any:
        tag = value.get(field) if isinstance(value, dict) else getattr(value, field, None)
        # str() of a StrEnum is its value, which is what each member is tagged with.
        return None if tag is None else str(tag)

    tagged = tuple(Annotated[model, Tag(tag.value)] for tag, model in members.items())
    return Annotated[Union[tagged], Discriminator(tag_of)]


def check_own_tag(model: BaseModel, field: str) -> None:
    """Refuse ``model`` if its ``field`` is not the enum member its class defaults it to."""
    own = type(model).model_fields[field].default
    if getattr(model, field) is not own:
        raise ValueError(f"{type(model).__name__}.{field} must be {own!s}, got {getattr(model, field)!s}.")
