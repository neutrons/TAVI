"""Event Broker Module."""

import logging
import traceback
from typing import Callable, Type, TypeVar

from neutrons_standard.decorators.singleton import Singleton

from tavi.meta.event.event_interface import Event
from tavi.meta.event.type.exception_event import ReportErrorEvent
from tavi.meta.exception.nonrecoverable.base import NonRecoverableError
from tavi.meta.exception.tavi_exception import TaviError

T = TypeVar("T", bound=Event)


logger = logging.getLogger(__name__)


@Singleton
class EventBroker:
    """Handles event communication between objects."""

    def __init__(self) -> None:
        """Initialize the EventBroker."""
        self.registry: dict[Type[T], list[Callable]] = {}
        self.call_depth = 0
        self.call_depth_max = 6

    def register(self, event_type: Type[T], callable: Callable) -> None:
        """Register a subscriber to receive published events."""
        subscribers = self.registry.get(event_type, [])
        subscribers.append(callable)
        self.registry[event_type] = subscribers

    def publish(self, event: Event) -> None:
        """Publish an event to subscribers; a subscriber that raises is reported, never propagated to the publisher."""
        logger.debug(f"Publishing {type(event)}...")
        if self.call_depth >= self.call_depth_max:
            raise RuntimeError(f"Event recursive depth of {self.call_depth_max} has been exceeded.")

        event_type = type(event)
        if callable_list := self.registry.get(event_type):
            for callable in callable_list:
                self.call_depth += 1
                try:
                    logger.debug(f"Calling {str(callable)}...")
                    callable(event.model_copy(deep=True))
                except Exception as error:  # noqa: BLE001
                    # Dispatch is synchronous, so a raise here would unwind into whoever published -
                    # on the GUI thread that is a Qt slot, and PyQt aborts the process on an exception
                    # escaping a slot. Every subscriber is independent, so the rest still run.
                    failure, stack_trace = error, traceback.format_exc()
                else:
                    failure = None
                finally:
                    self.call_depth -= 1
                if failure is not None:
                    # Reported after the depth is released, so the report is never what trips the limit.
                    self._report_subscriber_error(event, callable, failure, stack_trace)

    def _report_subscriber_error(self, event: Event, subscriber: Callable, error: Exception, stack_trace: str) -> None:
        """Route a subscriber's exception to the RecoveryService as a ReportErrorEvent."""
        logger.error(f"Subscriber {subscriber!r} raised handling {type(event).__name__}:\n{stack_trace}")
        if isinstance(event, ReportErrorEvent):
            # The error path itself failed; reporting again would loop, so the log is all there is.
            return
        # A TaviError already says how it should be recovered from, so its type is kept for the handler lookup.
        tavi_error = error if isinstance(error, TaviError) else NonRecoverableError(str(error), stack_trace)
        self.publish(ReportErrorEvent(error=tavi_error))
