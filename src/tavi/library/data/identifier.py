"""The UUID every TAVI project item is keyed by, and the one place fresh ones are minted."""

from typing import Any
from uuid import uuid4

from pydantic import Field, model_serializer, model_validator
from pydantic.dataclasses import dataclass
from pydantic.fields import FieldInfo


@dataclass
class UUID:
    """uuid class."""

    value: str

    def __hash__(self) -> int:
        """Generate hash."""
        return hash(self.value)

    def __str__(self) -> str:
        """The bare id, which is also how it serializes."""
        return self.value

    @model_validator(mode="before")
    @classmethod
    def _from_str(cls, data: Any) -> Any:
        """Accept the bare string a UUID serializes to, as well as its fields."""
        return {"value": data} if isinstance(data, str) else data

    # A bare string rather than {"value": ...}, because JSON object keys must be strings and
    # every TaviData store is a dict keyed by UUID - as an object it cannot be read back as one.
    @model_serializer
    def _to_str(self) -> str:
        return self.value


def new_uuid() -> UUID:
    """Mint a fresh, unique UUID - the one place TAVI generates them, so the scheme can be swapped here alone."""
    return UUID(value=str(uuid4()))


def UUIDFactory() -> FieldInfo:
    """Return a Pydantic Field that generates a fresh UUID on instantiation."""
    return Field(default_factory=new_uuid)
