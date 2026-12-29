.. _how_to_new_widget:

=================================================
Add a widget that shows A and changes B
=================================================

In TAVI a widget is a view together with its presenter. The view is what the
user sees. The presenter listens for events about A and turns clicks into
requests about B.

.. mermaid::

   flowchart LR
     A["Model that owns A"] -- "event about A" --> P["Your presenter"]
     P -- "Qt signal" --> V["Your view"]
     V -- "Qt signal" --> P
     P -- "proxy call" --> B["Model that owns B"]
     B -- "event about B" --> O["Every presenter that shows B"]

The example is a **Match** tab. It lists the metadata of the lead staged scan
(A). The user picks an entry and presses a button, and the project tree then
lists only the scans that share that value (B, the applied filter).


Step 1: Find A and B
====================

Answer these before writing code:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Question
     - In the example
   * - Which event says how A stands now?
     - ``SyncStageEvent``. It carries the staged series and their scans, and
       the first series leads.
   * - Which model owns B, and does it have a method for my change?
     - ``FilterModel``, with ``apply_filter`` and ``clear_filter``.
   * - Who else shows B, and how will they find out?
     - The tree and the filter panel. ``FilterModel`` publishes
       ``ApplyFilterEvent``, which reaches them without any work here.

Find events in the :ref:`event lexicon <event_lexicon>` and the classes in
``src/tavi/meta/event/type/``. Model methods are declared in
``src/tavi/backend/model/interface/``. If nothing owns B yet, see
:doc:`new_model`.


Step 2: Write the view
======================

The view has one Qt signal for each thing the presenter tells it, and one for
each thing the user can ask. It holds display text, not scans.

.. code-block:: python
   :caption: src/tavi/frontend/view/match_view.py

   """View for the Match tab."""

   from typing import Any

   from qtpy.QtCore import Signal
   from qtpy.QtWidgets import QComboBox, QFormLayout, QLabel, QPushButton

   from tavi.frontend.view.view_interface import ViewInterface


   class MatchView(ViewInterface):
       """Shows the lead scan's metadata entries and lets the user pick one for other scans to match."""

       # From the presenter: the scan's name, and its {key: value} entries.
       lead_scan_changed = Signal(str, object)

       # From the user: the key and value picked.
       match_requested = Signal(str, str)
       clear_requested = Signal()

       def __init__(self, parent: Any = None) -> None:
           """Build the controls and connect the signals."""
           super().__init__(parent)
           self.scan_label = QLabel()
           self.entry_combo = QComboBox()
           self.match_button = QPushButton("Show matching scans")
           self.clear_button = QPushButton("Show all scans")

           layout = QFormLayout(self)
           layout.addRow("Scan:", self.scan_label)
           layout.addRow("Match on:", self.entry_combo)
           layout.addRow(self.match_button)
           layout.addRow(self.clear_button)

           self.lead_scan_changed.connect(self._show_lead_scan)
           self.match_button.clicked.connect(self._request_match)
           self.clear_button.clicked.connect(self.clear_requested)
           self._show_lead_scan("", {})

       def _show_lead_scan(self, name: str, entries: dict[str, str]) -> None:
           """List ``entries``; with none, there is nothing to match."""
           self.scan_label.setText(name)
           self.entry_combo.clear()
           for key, value in entries.items():
               self.entry_combo.addItem(f"{key} = {value}", (key, value))
           self.match_button.setEnabled(bool(entries))

       def _request_match(self) -> None:
           """Announce the picked entry."""
           key, value = self.entry_combo.currentData()
           self.match_requested.emit(key, value)


Step 3: Write the presenter
===========================

``AbstractPresenter.__init__`` calls ``init_view``, so call
``super().__init__()`` before using ``self._view``.

.. code-block:: python
   :caption: src/tavi/frontend/presenter/match_presenter.py

   """Presenter for the Match tab."""

   from tavi.backend.model.interface.filter_model_interface import FilterModelInterface
   from tavi.frontend.presenter.abstract_presenter import AbstractPresenter
   from tavi.frontend.view.match_view import MatchView
   from tavi.library.data.enum.filter_operator import FilterOperator
   from tavi.library.data.enum.filter_scope import FilterScope
   from tavi.library.data.filter import FilterCriterion, ScanFilter
   from tavi.library.data.scan import new_uuid
   from tavi.meta.event.event_broker import EventBroker
   from tavi.meta.event.type.presenter_event import ClearFocusEvent, SyncStageEvent


   class MatchPresenter(AbstractPresenter):
       """Shows the lead staged scan's metadata, and filters the project to the scans that share an entry."""

       def __init__(self, model: FilterModelInterface) -> None:
           """Create the view, subscribe to the stage and hook up the buttons."""
           super().__init__()
           self._model = model
           # One uuid for every match, so each replaces the last instead of filling the filter list.
           self._filter_uuid = new_uuid()

           self._event_broker = EventBroker()
           self._event_broker.register(ClearFocusEvent, self.handle_clear_focus)
           self._event_broker.register(SyncStageEvent, self.handle_sync_stage)

           self._view.match_requested.connect(self.handle_match_requested)
           self._view.clear_requested.connect(self.handle_clear_requested)

       def init_view(self) -> None:
           """Create the match view."""
           self._view = MatchView()

       def handle_clear_focus(self, _: ClearFocusEvent) -> None:
           """Empty the tab, since nothing is staged until the next selection arrives."""
           self._view.lead_scan_changed.emit("", {})

       def handle_sync_stage(self, e: SyncStageEvent) -> None:
           """List the lead scan's metadata, leaving out blank values because a filter cannot match them."""
           scan = e.scans.get(e.series[0].source_scan_uuid) if e.series else None
           if scan is None:
               self._view.lead_scan_changed.emit("", {})
               return
           entries = {key: str(value) for key, value in scan.metadata.data.items() if str(value).strip()}
           self._view.lead_scan_changed.emit(scan.tavimeta.friendly_name, entries)

       def handle_match_requested(self, key: str, value: str) -> None:
           """Ask the model to list only the scans whose ``key`` is ``value``."""
           criterion = FilterCriterion(scope=FilterScope.META, key=key, operator=FilterOperator.IS, value=value)
           self._model.apply_filter(ScanFilter(uuid=self._filter_uuid, name=f"Match {key}", criteria=[criterion]))

       def handle_clear_requested(self) -> None:
           """Ask the model to list every scan again."""
           self._model.clear_filter()

Rules this follows, which are easy to miss:

- **Emit a Qt signal to change the view; never call it directly from an event
  handler.** A handler runs on whichever thread published the event, often a
  worker, and only the GUI thread may touch a ``QWidget``. A signal crosses
  over safely.
- **Do not publish from a** ``SyncStageEvent`` **handler.** After a tree
  selection it already runs near the broker's depth limit. See *Recursion
  Guard* in :doc:`../guides/event_broker`.
- **Do not wait for a proxy call or read its result.** It returns ``None``.
  To show the outcome, subscribe to the event the model publishes.
- **Make one call for one user action.** Two proxy calls may run at the same
  time or out of order, so put steps that belong together in one model method.


Step 4: Wire it in
==================

**Presenter.** Build it in ``MainPresenter.__init__``, in
``src/tavi/frontend/presenter/main_presenter.py``, and pass its view to
``build_ui``:

.. code-block:: python

   self.match_presenter = MatchPresenter(model_dict[FilterModelInterface.__name__])

   self._view.build_ui(
       # ... the existing views ...
       match_view=self.match_presenter.view(),
   )

**Layout.** In ``src/tavi/frontend/view/main_view.py``, add
``match_view: QWidget`` to ``TaviView.build_ui``, pass it on to
``_build_right_panel``, and add the tab there:

.. code-block:: python

   self.match_view = match_view
   tabs.addTab(self._scrollable(self.match_view), "Match")

``tests/unit/view_test/test_main_view.py`` calls ``build_ui`` with every view and
checks the list of tabs, so add yours in both places.


Step 5: Test it
===============

Publish the real event and check what the view shows. Pass a ``MagicMock`` as
the model and check the request it received.

.. code-block:: python
   :caption: tests/unit/presenter/test_match_presenter.py

   """Tests for MatchPresenter."""

   from unittest.mock import MagicMock

   import pytest

   from tavi.frontend.presenter.match_presenter import MatchPresenter
   from tavi.library.data.plot import PlotSeries
   from tavi.library.data.scan import UUID, Provenance, RawScan, ScanData, ScanMetadata, TaviMetadata
   from tavi.meta.event.event_broker import EventBroker
   from tavi.meta.event.type.presenter_event import ClearFocusEvent, SyncStageEvent


   def make_scan(**metadata) -> RawScan:
       uuid = UUID(value="scan-001")
       return RawScan(
           uuid=uuid,
           data=ScanData(data={"qh": [1.0], "detector": [3.0]}),
           metadata=ScanMetadata(data=metadata),
           tavimeta=TaviMetadata(default_axis=("qh", "detector"), friendly_name="scan1", friendly_path=""),
           prov=Provenance(raw_file="scan.dat", contributing_scans={uuid: 1}),
       )


   def make_stage_event(scan: RawScan) -> SyncStageEvent:
       series = PlotSeries(
           source_scan_uuid=scan.uuid,
           scan_name="scan1",
           normalized_by=None,
           x_name="qh",
           y_name="detector",
           error_name="err",
       )
       return SyncStageEvent(series=[series], scans={scan.uuid: scan})


   @pytest.fixture()
   def presenter(qtbot):
       presenter = MatchPresenter(MagicMock())
       qtbot.addWidget(presenter.view())
       return presenter


   def test_lists_the_lead_scans_metadata_without_blank_values(presenter):
       EventBroker().publish(make_stage_event(make_scan(sample="Ni", comment="")))

       combo = presenter.view().entry_combo
       assert [combo.itemText(i) for i in range(combo.count())] == ["sample = Ni"]


   def test_match_applies_a_filter_on_the_picked_entry(presenter):
       EventBroker().publish(make_stage_event(make_scan(sample="Ni")))

       presenter.view().match_button.click()

       applied = presenter._model.apply_filter.call_args.args[0]
       assert applied.matches(make_scan(sample="Ni"))
       assert not applied.matches(make_scan(sample="Cu"))


   def test_clearing_the_focus_leaves_nothing_to_match(presenter):
       EventBroker().publish(make_stage_event(make_scan(sample="Ni")))
       EventBroker().publish(ClearFocusEvent())

       assert presenter.view().entry_combo.count() == 0
       assert not presenter.view().match_button.isEnabled()

Then run ``pixi run tavi``, load a folder and select a scan. Unit tests with a
mocked model do not exercise the worker threads.


Checklist
=========

- View in ``frontend/view/``, with signals in both directions.
- Presenter in ``frontend/presenter/``, holding no domain objects.
- ``MainPresenter``, ``TaviView.build_ui`` and ``test_main_view.py`` updated.
- Presenter test, and a view test in ``tests/unit/view_test/`` if the view has
  logic of its own.
- User-facing behavior described in :doc:`../gui`.
