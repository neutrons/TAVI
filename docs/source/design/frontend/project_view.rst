Project View ↔ AddRawScanEvent Integration
==============================================

Overview
--------

The Project View is updated reactively when new raw scans are loaded into the
project model. This interaction is mediated through an event-driven architecture
centered on the ``AddRawScanEvent``.

The flow is:

1. Backend loads raw scans
2. Model emits ``AddRawScanEvent``
3. Presenter listens and transforms the event
4. View updates the Project Tree

This decouples data ingestion from UI concerns.

Architecture
------------

The interaction spans three layers:

- **Model**: Owns raw scan data and emits events
- **Presenter**: Subscribes to events and updates the view
- **View (Project Tree)**: Displays scans hierarchically

Data Flow
---------

Loading raw scans triggers the following sequence:

.. code-block:: text

    FileMenuPresenter
        ↓
    TaviProjectModel.load_raw_scan_from_folder
        ↓
    RawScanLoadController.load_folder
        ↓
    (returns List[RawScan])
        ↓
    TaviProjectModel
        - stores scans in TaviData
        - emits AddRawScanEvent per scan
        ↓
    EventBroker
        ↓
    ProjectPresenter.update_treeview_data
        ↓
    ProjectView.add_raw_scan
        ↓
    TreeViewWidget.add_raw_scan

Model Responsibilities
----------------------

The ``TaviProjectModel`` is responsible for:

- Persisting scans in ``TaviData.raw_scans``
- Emitting a ``AddRawScanEvent`` per scan

Each event contains:

- ``uuid``: Unique identifier
- ``friendly_name``: Display name
- ``friendly_path``: Logical grouping path

Implementation detail:

- Events are emitted *after* scans are stored
- One event is emitted per scan (not batched)

Event Definition
----------------

``AddRawScanEvent`` is a typed model event:

.. code-block:: python

    class AddRawScanEvent(Event):
        uuid: UUID
        friendly_name: str
        friendly_path: str

This event is the sole contract between backend data loading and UI updates.

Presenter Responsibilities
--------------------------

The ``ProjectPresenter``:

- Registers with the ``EventBroker`` for the project's add, remove and clear events
- Holds no project data of its own: the tree is a view of what ``TaviProjectModel`` lists
- Translates events into view updates

On event:

.. code-block:: python

    self._view.add_raw_scan(event.uuid,
                            event.friendly_name,
                            event.friendly_path)

The presenter does **no transformation** beyond forwarding metadata.

View Responsibilities (Project Tree)
------------------------------------

The Project View is implemented via ``TreeViewWidget`` and is responsible for:

- Maintaining hierarchical structure via ``path_map``
- Tracking nodes via ``uuid_map``
- Rendering scan entries under a ``/Raw`` root

Four roots are created up front by ``_init_path`` in ``TreeViewWidget.__init__``
— ``/Raw``, ``/Combined``, ``/Fits`` and ``/Plots``. A combined scan or histogram is
added under ``/Combined`` on ``AddProcessedScanEvent`` (see :doc:`../process_data`).
A fit is added under ``/Fits`` on ``AddFitEvent`` (see :doc:`fit_data_model`).

Adding a Scan
~~~~~~~~~~~~~

All raw scans are inserted under a fixed root:

.. code-block:: text

    /Raw/<friendly_path>/<friendly_name>

The method:

.. code-block:: python

    add_raw_scan(uuid, name, path)

normalizes input by:

- Stripping a leading ``/`` from ``path``
- Prefixing with ``Raw/``, then delegating to ``add_item_at_path``

``add_plot`` is the same method with a ``Plots/`` prefix.

Tree Construction
~~~~~~~~~~~~~~~~~

Tree nodes are created incrementally:

- Each path segment becomes a node if not already present
- Leaf nodes represent scans
- Duplicate names are allowed (UUID enforces uniqueness)

Key constraints:

- Duplicate UUID insertion raises an error
- Path structure is cached in ``path_map`` for O(1) lookup

Example
-------

Given:

- ``friendly_name = "scan1"``
- ``friendly_path = "/experiment/runA"``

The resulting tree:

.. code-block:: text

    /Raw
      └── experiment
            └── runA
                  └── scan1

Key Design Decisions
--------------------

Event-driven UI updates
~~~~~~~~~~~~~~~~~~~~~~~

The UI does not poll or directly query the model. Instead:

- The model *pushes* updates via events
- The presenter reacts asynchronously

This ensures:

- Loose coupling
- Easier extensibility (e.g., progress events, deletion events)

Per-scan event emission
~~~~~~~~~~~~~~~~~~~~~~~

Each scan generates its own event rather than batching.

Pros:

- Simpler UI updates
- Incremental rendering possible

Cons:

- Higher event volume for large loads

Strict UUID ownership
~~~~~~~~~~~~~~~~~~~~~

The view enforces uniqueness via ``uuid_map``:

- Prevents duplicate insertion bugs
- Enables future direct lookup (e.g., selection sync)

Summary
-------

The Project View does not directly depend on the loading mechanism. Instead, it
subscribes to ``AddRawScanEvent`` and incrementally builds a hierarchical
representation of scans under the ``/Raw`` namespace.

This pattern cleanly separates:

- **Data ingestion** (controller + model)
- **Event propagation** (event broker)
- **Presentation logic** (presenter)
- **Rendering** (view)

----

Project View ↔ Plot Integration
================================

Overview
--------

Plots are added to the Project View the same way raw scans are: reactively,
through a typed event. The event here is ``AddPlotEvent``, published by
``TaviProjectModel`` once a plot has been saved (see
:doc:`visualization_flow`'s "Add Plot" section for how a plot gets saved in
the first place).

The flow is:

1. ``PlotterPresenter`` publishes ``SavePlotEvent`` with the plot to save
2. ``TaviProjectModel`` stores it in ``TaviData.plots`` and emits
   ``AddPlotEvent``
3. ``ProjectPresenter`` listens and forwards to the view
4. View updates the Project Tree

Data Flow
---------

.. code-block:: text

    PlotterPresenter.handle_plot_clicked
        ↓ (SavePlotEvent)
    EventBroker
        ↓
    TaviProjectModel._handle_save_plot_event
        - stores plot in TaviData.plots
        - emits AddPlotEvent
        ↓
    EventBroker
        ↓
    ProjectPresenter.update_plot_treeview_data
        ↓
    ProjectView.add_plot
        ↓
    TreeViewWidget.add_plot

Event Definition
----------------

``AddPlotEvent`` mirrors ``AddRawScanEvent`` field-for-field:

.. code-block:: python

    class AddPlotEvent(Event):
        uuid: UUID
        friendly_name: str
        friendly_path: str

``friendly_path`` is always ``""`` today — plots have no folder/grouping
requirement yet. ``friendly_name`` is ``Plot.display_name``, not something the
caller supplies: the name the user gave the plot, or — while ``Plot.name`` is
still ``None`` — one derived from the plot's own series (each line's run name,
joined with ``_``, plus a ``_Plot`` suffix).

Deriving the name in the ``Plot`` rather than in the model means an unnamed
plot is named afresh every time it is asked for, so a plot that loses a series
(``Plot.without_scans``) is named after the runs it actually still covers. A
plot the user has renamed keeps that name regardless — see "Renaming" below.

Presenter Responsibilities
---------------------------

``ProjectPresenter`` registers a second handler alongside
``update_treeview_data``:

.. code-block:: python

    self.event_broker.register(AddPlotEvent, self.update_plot_treeview_data)

    def update_plot_treeview_data(self, event: AddPlotEvent) -> None:
        self._view.add_plot(event.uuid, event.friendly_name, event.friendly_path)

This only forwards to the view, the same as ``update_treeview_data``.

View Responsibilities
----------------------

``ProjectView.add_plot`` delegates to ``TreeViewWidget.add_plot``, which
inserts the entry under the ``Plots`` tree root the same way ``add_raw_scan``
inserts under ``Raw`` — same ``path_map``/``uuid_map`` machinery, same
duplicate-uuid guard.

----

Context Menu — Multi-Select Delete
===================================

Overview
--------

Right-clicking a scan node shows a context menu with a **Remove Item** action.
When multiple items are selected, the action removes all of them. When nothing
is selected, only the right-clicked item is removed.

Behaviour
---------

.. code-block:: text

    User selects one or more scan nodes (Ctrl+click / Shift+click)
        ↓
    User right-clicks any node
        ↓
    show_context_menu collects selected leaf indexes (column 0, has parent)
        ↓
    Falls back to right-clicked index if selection is empty
        ↓
    User clicks "Remove Item"
        ↓
    Each index converted to QPersistentModelIndex
        ↓
    remove_entry called per persistent index (invalid ones skipped)
        ↓
    uuid_map cleaned, tree rows removed

Selection Mode
--------------

``TreeViewWidget`` uses ``ExtendedSelection``, so users can multi-select with
``Ctrl+click`` or ``Shift+click`` before right-clicking.

Implementation Detail — Persistent Indexes
-------------------------------------------

Qt ``QModelIndex`` values are invalidated when rows are removed from the model.
Deleting item A shifts the row numbers of subsequent items, making previously
captured indexes stale.

To avoid this, every index is wrapped in a ``QPersistentModelIndex`` before the
deletion loop:

.. code-block:: python

    persistent = [QPersistentModelIndex(i) for i in to_delete]
    for pi in persistent:
        if pi.isValid():
            self.remove_entry(QModelIndex(pi))

``QPersistentModelIndex`` is kept valid by Qt as the model mutates. Any index
whose item was already deleted (e.g., a child whose parent was removed first)
returns ``isValid() == False`` and is silently skipped.

Recursive Delete
----------------

``remove_entry`` walks children depth-first before removing itself, guarding on
index validity at every level:

.. code-block:: python

    def remove_entry(self, index: QModelIndex) -> None:
        if not index.isValid():
            return

        for row in range(self.treeModel.rowCount(index)):
            for col in range(self.treeModel.columnCount(index)):
                child_index = self.treeModel.index(row, col, index)
                if child_index.isValid():
                    self.remove_entry(child_index)

        self._remove_index(index)

``_remove_index`` removes the row from the model and purges the UUID from
``uuid_map``.

Selecting a Parent and Child
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If a user selects a parent folder and a child scan, the parent's
``remove_entry`` call deletes all its children first. The child's persistent
index then becomes invalid and is skipped — no double-free or error.

Key Design Decisions
--------------------

Fallback to single-item delete
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Right-clicking an item that is not part of the current selection deletes only
that item. This matches standard file-manager UX: a right-click that targets
an unselected item acts on that item alone, leaving the existing selection
unchanged.

Visibility of the menu action
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The "Remove Item" action appears only when there is at least one deletable
item (a leaf node that has a parent row). Right-clicking an empty area or a
root folder shows an empty menu.

----

Context Menu — Renaming a Combined Scan, Plot or Fit
=====================================================

Overview
--------

The same context menu offers a **Rename...** action above "Remove Item". It
opens a ``QInputDialog`` seeded with the row's current name and, on accept,
asks the model to store it. Combined scans, plots and fits can be renamed; raw
scans cannot.

Data Flow
---------

.. code-block:: text

    User right-clicks a combined scan, plot or fit row, picks "Rename..."
        ↓
    TreeViewWidget._prompt_rename  (QInputDialog, seeded with the current name)
        ↓ (rename_requested signal)
    ProjectPresenter.handle_rename_request
        ↓
    TaviProjectModel.rename_item          ← a Proxy call, not an event
        - stores the name on the Plot or FitEntry, or in a ProcessedScan's
          tavimeta.friendly_name, in TaviData
        - emits SyncItemNameEvent
        ↓
    EventBroker
        ↓
    ProjectPresenter.rename_treeview_data
        ↓
    ProjectView.rename_item → TreeViewWidget.rename_item  (relabels the row)

Event Definition
----------------

.. code-block:: python

    class SyncItemNameEvent(Event):
        uuid: UUID
        friendly_name: str

Key Design Decisions
--------------------

One request, one carrier, for every type
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

There is a single ``rename_item`` call and a single ``SyncItemNameEvent``, not
a combined scan, a plot and a fit variant of each. The tree knows a uuid, not a type; only
``TaviData`` knows which store holds it, so the view asks to rename *an item*
and ``TaviProjectModel`` narrows it — the same split that makes the tree
publish one generic ``FocusEvent``. Downstream, a renamed row is relabelled
identically whichever it was, so a second event would carry nothing new.

The view waits for the model
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``_prompt_rename`` emits the typed name and stops; the row keeps its old label
until ``SyncItemNameEvent`` comes back. This mirrors removal, and for the same
reason: the tree must never show a name the project does not hold.

Which rows can be renamed
~~~~~~~~~~~~~~~~~~~~~~~~~~

``_rename_target`` offers the action only for a single row carrying a uuid and
sitting under one of ``RENAMEABLE_ROOTS`` (``/Combined``, ``/Plots``,
``/Fits``). A raw scan is named by the file it was loaded from, so renaming one
would only make its label disagree with its own metadata. A combined scan has
no file: its name is the ``+``-joined names of the scans it was made from,
which grows unreadable past a few, so it is the user's to replace. Being a
scan, it keeps that name in ``tavimeta.friendly_name`` rather than in a
``name`` field, and the model swaps in a copy of the scan carrying the new
one. A combined scan focused after the rename is labelled with the new name;
a series already on the canvas, or stored in a saved plot, keeps the name it
was given when it was made. Multi-row selections are excluded
because one dialog cannot name two rows.

Which root a row sits under *is* its type, so the tree reads that rather than
stamping a type onto each item's data — one less thing to keep in step.

Renaming is one-way
~~~~~~~~~~~~~~~~~~~~

There is no "reset to derived name" affordance, so a blank name is rejected
(by the dialog handler and again by the model) rather than treated as a reset.
Once ``Plot.name`` is set, ``display_name`` returns it for good.

Reading the name back off the label
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every file row is labelled ``*<name>`` — the unsaved marker that ``_new_file``
and ``rename_item`` both apply. The dialog therefore seeds from
``item.text().removeprefix("*")``, relying on those two being the only places
a file row's label is set.
