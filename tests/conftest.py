

import os

if not os.environ.get("env"):
    os.environ["env"] = "test"

import pytest

import neutrons_standard

neutrons_standard.init("tavi")

from tavi.meta.logging import init_logging  # noqa: E402

init_logging()

from neutrons_standard.decorators.singleton import reset_Singletons


@pytest.fixture(autouse=True)
def _reset_Singletons(request):
    if not "integration" in request.keywords:
        reset_Singletons()
    yield

@pytest.fixture(autouse=True)
def _fail_on_assertion_swallowed_by_event_broker(monkeypatch):
    """The broker reports a subscriber's exception instead of raising it, which would hide an assert in a test's subscriber."""
    from tavi.meta.event.event_broker import EventBroker

    swallowed = []
    report = EventBroker._report_subscriber_error

    def record(self, event, subscriber, error, stack_trace):
        if isinstance(error, AssertionError):
            swallowed.append(stack_trace)
        report(self, event, subscriber, error, stack_trace)

    monkeypatch.setattr(EventBroker, "_report_subscriber_error", record)
    yield
    if swallowed:
        pytest.fail("An assertion failed inside an event subscriber:\n" + "\n".join(swallowed))


@pytest.fixture(scope="class", autouse=True)
def _reset_class_scope_Singletons(request):
    if not "integration" in request.keywords:
        reset_Singletons()
    yield

@pytest.fixture(scope="module", autouse=True)
def _reset_module_scope_Singletons(request):
    if not "integration" in request.keywords:
        reset_Singletons()
    yield



from util.Config_helpers import Config_override_fixture