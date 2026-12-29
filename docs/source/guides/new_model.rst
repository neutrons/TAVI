.. _how_to_new_model:

======================================
Add a model, a method or an event
======================================

Use this when a widget needs to change something that no model owns, or that a
model owns but offers no method for.

Prefer the smallest change that works:

1. An existing model owns the state: :ref:`add a method <how_to_new_method>`.
2. Nothing owns the state: :ref:`add a model <how_to_new_model_steps>`.
3. The change is something others must hear about, and no event says it:
   :ref:`add an event <how_to_new_event>`. A new model almost always needs one.


.. _how_to_new_method:

Add a method to an existing model
=================================

1. Declare it with ``@abc.abstractmethod`` on the model's interface in
   ``src/tavi/backend/model/interface/``. The proxy is generated from the
   abstract methods, so there is nothing else to write for it. A method that
   is missing from the interface cannot be called through the proxy.
2. Implement it on the model. Change the state, publish what changed, then
   return a ``ModelResponse``.
3. Test it in ``tests/unit/backend/model/``.

.. important::

   Nothing displays the ``ModelResponse``. The worker that ran the method
   discards it, so returning ``ResponseCode.ERROR`` alone fails silently. To
   tell the user, publish a ``ReportErrorEvent`` as well, as the example below
   does. An exception raised through the proxy is reported for you.


.. _how_to_new_event:

Add an event
============

1. Pick a verb from the :ref:`event lexicon <event_lexicon>` and name the event
   ``VerbNounEvent``. Name the thing in the domain, not the widget:
   ``SyncNoteEvent``, not ``RefreshNotePanelEvent``.
2. Add the class to ``src/tavi/meta/event/type/model_event.py`` if it announces
   the project's contents, or ``presenter_event.py`` if it is about what the
   user is working with.
3. Carry everything a presenter needs to draw, so that it never has to ask a
   model. Each subscriber gets its own deep copy.
4. Add it to the lexicon table in ``docs/source/guides/event_broker.rst``.

Keep each event to one operation. If you want a flag that changes what the
event means, you want two events.


.. _how_to_new_model_steps:

Add a model
===========

The example keeps a short note for each scan. It is small so that the wiring is
easy to see. A real note is something the user made, so it would belong in the
:term:`project`, which holds everything the user has loaded or made; see
:doc:`new_stored_item`. A model of its own suits state about how the user is
working, such as the :term:`focus` and :term:`stage` that ``PlotModel`` owns.

**1. Event.** Notes change one at a time, so the event carries one note.

.. code-block:: python
   :caption: src/tavi/meta/event/type/model_event.py (append)

   class SyncNoteEvent(Event):
       """Sync the UI to one scan's note as it now stands; blank means the scan has none."""

       scan_uuid: UUID
       text: str

**2. Interface and proxy.**

.. code-block:: python
   :caption: src/tavi/backend/model/interface/note_model_interface.py

   """Note model interface."""

   import abc

   from tavi.backend.model.interface.model_interface import Model
   from tavi.library.data.model_response import ModelResponse
   from tavi.library.data.scan import UUID
   from tavi.meta.multithreading.proxy import Proxy


   class NoteModelInterface(Model, metaclass=abc.ABCMeta):
       """Keeps the user's note on each scan."""

       @abc.abstractmethod
       def write_note(self, scan_uuid: UUID, text: str) -> ModelResponse:
           """Replace a scan's note and publish it as a SyncNoteEvent; blank text removes it."""


   NoteModelProxy = Proxy(NoteModelInterface)

**3. Model.**

.. code-block:: python
   :caption: src/tavi/backend/model/note_model.py

   """Note model module."""

   from tavi.backend.model.interface.note_model_interface import NoteModelInterface
   from tavi.library.data.model_response import ModelResponse, ResponseCode
   from tavi.library.data.scan import UUID, RawScan
   from tavi.meta.event.event_broker import EventBroker
   from tavi.meta.event.type.exception_event import ReportErrorEvent
   from tavi.meta.event.type.model_event import SyncNoteEvent
   from tavi.meta.exception.nonrecoverable.base import NonRecoverableError


   class NoteModel(NoteModelInterface):
       """Owns the notes. An example only: a real note would be stored in the project."""

       def __init__(self, raw_scans: dict[UUID, RawScan]) -> None:
           """Initialize with a handle into TaviData's raw scans, which this model only reads."""
           super().__init__()
           self._raw_scans = raw_scans
           self._notes: dict[UUID, str] = {}
           self._event_broker = EventBroker()

       def write_note(self, scan_uuid: UUID, text: str) -> ModelResponse:
           """Replace a scan's note and publish it as a SyncNoteEvent; blank text removes it."""
           if scan_uuid not in self._raw_scans:
               message = "Only a loaded raw scan can have a note."
               self._event_broker.publish(ReportErrorEvent(error=NonRecoverableError(message, "")))
               return ModelResponse(code=ResponseCode.ERROR, message=message)
           text = text.strip()
           if text:
               self._notes[scan_uuid] = text
           else:
               self._notes.pop(scan_uuid, None)
           self._event_broker.publish(SyncNoteEvent(scan_uuid=scan_uuid, text=text))
           return ModelResponse(code=ResponseCode.OK)

**4. Wiring.** Build the model in ``execute`` in ``src/tavi/__main__.py``, and
add its proxy to ``dict_of_model``:

.. code-block:: python

   note_model = NoteModel(tavi_project_model.get_raw_scans_handle())

   dict_of_model = {
       # ... the existing models ...
       NoteModelInterface.__name__: NoteModelProxy(note_model),
   }

``MainPresenter`` then passes ``model_dict[NoteModelInterface.__name__]`` to
your presenter.

**5. Test.** Register a list as the subscriber and check what was published:

.. code-block:: python
   :caption: tests/unit/backend/model/test_note_model.py

   """Tests for NoteModel."""

   from unittest.mock import MagicMock

   from tavi.backend.model.note_model import NoteModel
   from tavi.library.data.model_response import ResponseCode
   from tavi.library.data.scan import UUID
   from tavi.meta.event.event_broker import EventBroker
   from tavi.meta.event.type.exception_event import ReportErrorEvent
   from tavi.meta.event.type.model_event import SyncNoteEvent

   SCAN = UUID(value="scan-001")


   def make_model() -> NoteModel:
       return NoteModel(raw_scans={SCAN: MagicMock()})


   def test_writing_a_note_publishes_it():
       received = []
       EventBroker().register(SyncNoteEvent, received.append)

       response = make_model().write_note(SCAN, " check the monitor ")

       assert response.code == ResponseCode.OK
       assert [(e.scan_uuid, e.text) for e in received] == [(SCAN, "check the monitor")]


   def test_a_note_on_an_unknown_scan_is_reported():
       notes, errors = [], []
       EventBroker().register(SyncNoteEvent, notes.append)
       EventBroker().register(ReportErrorEvent, errors.append)

       response = make_model().write_note(UUID(value="gone"), "text")

       assert response.code == ResponseCode.ERROR
       assert notes == []
       assert len(errors) == 1


What a model should get right
=============================

- **Take handles, not other models.** ``TaviProjectModel`` hands out its stores
  through ``get_*_handle()``. They are the project's own dictionaries, so do
  not replace or rebind them.
- **Write to the project through a** ``Save*Event``. ``TaviProjectModel`` stores
  the item and announces it. ``FilterModel`` writes its own store directly only
  because no other model uses it.
- **Change the state before publishing.** Subscribers run inside ``publish``.
- **Drop state for removed items.** Subscribe to the matching ``Remove*Event``
  if your model keys anything by uuid. A finished ``NoteModel`` would subscribe
  to ``RemoveRawScanEvent``.
- **Expect to run on a worker thread.** Never touch a ``QWidget`` from a model.
