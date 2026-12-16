

from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.event_interface import Event
from tavi.meta.event.type.exception_event import ReportErrorEvent
from tavi.meta.exception.nonrecoverable.base import NonRecoverableError

import pytest
import unittest


class DummyEvent(Event):
    pass

class SmartyEvent(Event):
    pass


class TestEventBroker(unittest.TestCase):
    def setUp(self):
        self.event_broker : EventBroker = EventBroker()
        pass

    def tearDown(self):
        pass
    
    def test_register(self):
        def dummy_method(_):
            pass
        self.event_broker.register(DummyEvent, dummy_method)
        
        assert len(self.event_broker.registry) == 1
        assert len(self.event_broker.registry[DummyEvent]) == 1
        assert self.event_broker.registry[DummyEvent][0] == dummy_method
        
    def test_publish(self):
        assert len(self.event_broker.registry) == 0, "singleton not cleared before start of test"
        e = DummyEvent()
        method_called = False
         
        def dummy_method(event:DummyEvent):
            nonlocal method_called, e
            method_called = True
            assert type(event) is DummyEvent, "wrong event type forwarded to subscriber"
            assert e is not event, "deep copy of event failed"
            
            
        self.event_broker.register(DummyEvent, dummy_method)
        self.event_broker.publish(e)
        
        assert method_called, "subscriber never called"
        
    def test_call_depth(self):
         
        def recurrent_method(_):
            self.event_broker.publish(DummyEvent())
            
        self.event_broker.register(DummyEvent, recurrent_method)
        reported = []
        self.event_broker.register(ReportErrorEvent, reported.append)

        self.event_broker.publish(DummyEvent())

        # The innermost publish refuses; the subscriber that called it is reported, once.
        assert len(reported) == 1
        assert f"Event recursive depth of {self.event_broker.call_depth_max} has been exceeded." in str(
            reported[0].error
        )
        assert self.event_broker.call_depth == 0

    def test_call_depth_does_not_leak_when_subscriber_raises(self):
        """A subscriber exception must not permanently inflate call_depth (it's a Singleton with no reset)."""

        def raises(_):
            raise ValueError("boom")

        self.event_broker.register(DummyEvent, raises)

        self.event_broker.publish(DummyEvent())

        assert self.event_broker.call_depth == 0

        # A subsequent, unrelated publish must still work rather than immediately
        # hitting the recursion-depth ceiling from the earlier leaked call_depth.
        method_called = False

        def dummy_method(_):
            nonlocal method_called
            method_called = True

        self.event_broker.register(SmartyEvent, dummy_method)
        self.event_broker.publish(SmartyEvent())
        assert method_called

    def test_multiple_subscribers(self):
        e = DummyEvent()
        
        method1_called = False
        def dummy_method_1(_):
            nonlocal method1_called
            method1_called = True
            
        method2_called = False
        def dummy_method_2(_):
            nonlocal method2_called
            method2_called = True
            
        method3_called = False
        def smarty_method(event :SmartyEvent):
            nonlocal method3_called
            method3_called = True
            assert type(event) is SmartyEvent, "wrong event type forwarded to subscriber"
            
        self.event_broker.register(DummyEvent, dummy_method_1)
        self.event_broker.register(DummyEvent, dummy_method_2)
        self.event_broker.register(SmartyEvent, smarty_method)
        
        self.event_broker.publish(e)
        
        assert not method3_called, "Incorrectly called different event"
        
        assert method1_called, "Failed to call subscriber 1"
        assert method2_called, "Failed to call subscriber 2"
        
        self.event_broker.publish(SmartyEvent())
        assert method3_called, "Failed to call subscriber 3"

def make_raising_subscriber(error: Exception):
    def raises(_):
        raise error

    return raises


def test_subscriber_exception_is_reported_not_raised():
    """A subscriber that raises must not unwind into the publisher - on the GUI thread that aborts the app."""
    broker = EventBroker()
    broker.register(DummyEvent, make_raising_subscriber(ZeroDivisionError("float division by zero")))
    reported = []
    broker.register(ReportErrorEvent, reported.append)

    broker.publish(DummyEvent())

    assert len(reported) == 1
    assert type(reported[0].error) is NonRecoverableError
    assert str(reported[0].error) == "float division by zero"
    assert "ZeroDivisionError" in reported[0].error.stack_trace


def test_subscribers_after_a_raising_one_still_run():
    broker = EventBroker()
    called = []
    broker.register(DummyEvent, make_raising_subscriber(ValueError("boom")))
    broker.register(DummyEvent, called.append)

    broker.publish(DummyEvent())

    assert len(called) == 1


def test_a_raised_tavi_error_is_reported_as_itself():
    """A TaviError subtype keeps its type, so the RecoveryService can route it to its own handler."""

    class CustomError(NonRecoverableError):
        pass

    broker = EventBroker()
    broker.register(DummyEvent, make_raising_subscriber(CustomError("custom", "trace")))
    reported = []
    broker.register(ReportErrorEvent, reported.append)

    broker.publish(DummyEvent())

    assert type(reported[0].error) is CustomError


def test_a_nested_failure_is_reported_once_and_the_outer_chain_completes():
    broker = EventBroker()
    outer_finished = []

    def outer(_):
        broker.publish(SmartyEvent())
        outer_finished.append(True)

    broker.register(DummyEvent, outer)
    broker.register(SmartyEvent, make_raising_subscriber(ValueError("inner")))
    reported = []
    broker.register(ReportErrorEvent, reported.append)

    broker.publish(DummyEvent())

    assert [str(r.error) for r in reported] == ["inner"]
    assert outer_finished == [True]


def test_a_failing_error_handler_is_logged_not_reported_again():
    """Reporting the error path's own failure through itself would loop."""
    broker = EventBroker()
    error_handler_calls = []

    def failing_error_handler(event):
        error_handler_calls.append(event)
        raise RuntimeError("no handler")

    broker.register(DummyEvent, make_raising_subscriber(ValueError("boom")))
    broker.register(ReportErrorEvent, failing_error_handler)

    broker.publish(DummyEvent())

    assert len(error_handler_calls) == 1
    assert broker.call_depth == 0
