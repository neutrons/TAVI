.. _design__overview:

++++++++++++++++++++++
Overview
++++++++++++++++++++++

.. mermaid::

    flowchart TB
        subgraph Frontend
            View <-->|"signals / callbacks"| Presenter
        end
        Presenter -->|request via model Proxy| Models
        Models <-->|events| Broker[EventBroker]
        Broker <-->|events| Presenter
        Models -->|own| State["TaviData"]
        Models --> Library
        Library -->|ingests| Files[(Experiment files)]

TAVI's overall structure is demonstrated in the above diagram.
Most design considerations revolve around the management and use of State, ``TaviData``.
Application State acts as the source of truth for the application.
Control of and adherence to that State maintain its integrity and application coherence, respectively.
Each component either operates as a set of declarative functions (Function), orchestrates data between components (Orchestrate), or facilitates the prior two purposes as a meta construct (Facilitate).
For example, the library and view are each declarative components processing data or user input, respectively.
The model and presenter then operate as orchestrators mapping declarations to the State.
Each following section describes a component and its purpose within TAVI's structure.
Each section also includes links to other documentation for further reading if more details than a summary are required.


.. _design__state:

State
=====

Type: Facilitate

TAVI centralizes state to maintain a single source of truth in processing and visualization.
A central ``TaviData`` (``tavi.library.data.tavi_data``) functions as the overall current state of TAVI.
The ``TaviProjectModel`` then holds and manages ``TaviData``.

Rules Regarding State:
 * **Existence.** A domain object only exists once stored in ``TaviData`` and is identified by ``UUID``.
 * **Usage.** State and handles to state are inspected and changed only by models.
 * **Reaction.** Changes to state are announced with an event (``Add*``, ``Remove*``, ``Sync*``, ...). Consumers react to the announcement.

Further reading:
 * :ref:`Taviclasses`: models and what each owns
 * :doc:`frontend/plot_data_model`: why a ``Plot`` references scans and never copies them
 * :doc:`recovery_service`: what happens to state when an operation fails
 * :ref:`user_settings`: application settings, which are kept apart from project state

Connections:
 - This is **owned** by Models or a user script as TaviData.
 - This is **read** by the Library


.. _design__models:

Models
======

Type: Orchestrate

Models operate on state using the library to produce usable information.
Models manage the state relevant to the operation of the model (e.g. greater project model and ``TaviData``, filter model and filter subset, etc.).
Models handle the bookkeeping necessary to integrate library utilities into the greater architecture of TAVI.
Model interaction is primarily handled via proxy to support multithreading (explained further in :ref:`design__threading`).

Further reading:
 * :ref:`Taviclasses`: model catalog, startup sequence and loading walkthrough
 * :doc:`frontend/plot_data_model`, :doc:`frontend/fit_data_model`, :doc:`frontend/filter_model`

Connections:
 - This **owns** State
 - This **orchestrates** State transformation


.. _design__library:

Library
=======

Type: Function

``tavi.library`` implements the logical and scientific operations required for Triple Axis Data analytics.

The library should function independent of the greater TAVI structure for the purposes of scripting.
Imports from other areas of TAVI are discouraged to maintain independent function; however,
some exceptions are allowed for common functionality that is not itself dependent on the greater TAVI structure.

Further reading:
 * :doc:`tavi_library`: the triple-axis stack and resolution classes
 * :doc:`process_data` and :doc:`histogram`: derived-scan operations
 * :ref:`TAS <triple_axis>`, :ref:`Experiment <experiment>`, :ref:`UB algorithm <ub_algorithm>`,
   :ref:`resolution <resolution>`, :ref:`fit package <fit_package>`, :ref:`group fit <group_fit>`
 * :ref:`cfsignatures`: generated API listing

Connections:
 - This **reads** State
 - This **creates** data products


.. _design__events:

Event System
============

Type: Facilitate

The ``EventBroker`` singleton (``tavi.meta.event.event_broker``) handles operation announcements as events.
Components ``register`` a handler for an event type and ``publish`` events.
Dispatch is synchronous, and each subscriber receives a deep copy of the event.
A subscriber that raises is reported as a ``ReportErrorEvent`` and the remaining subscribers still run.

Events state an action or request for action to which any number of components may react.
Event names follow the ``VerbNounEvent`` lexicon.
Each event is one prime operation described in domain terms.
When a model performs an operation, an event is published to announce the operation and allow other components to react accordingly.

Further reading:
 * :doc:`../guides/event_broker`: API, the :ref:`event lexicon <event_lexicon>`, and the event catalog
 * :doc:`frontend/visualization_flow`: a full chain, from tree selection to rendered plot, with diagrams
 * :doc:`frontend/project_view`: model-to-view updates driven by ``AddRawScanEvent``
 * :doc:`recovery_service`: how errors are carried as events

Connections:
 - This **communicates** operations


.. _design__schema:

Schema Management
=================

Type: Facilitate

Information is structured and validated as typed schemas, currently implemented with **pydantic**.
Domain data (``RawScan``, ``ProcessedScan``, ``Plot``, ``FitEntry``,
``TaviData``, ...) lives in ``tavi.library.data``, and every event in
``tavi.meta.event.type`` is a pydantic model.

Guidelines:
 * Validate at the boundary. Validate a set of values when it becomes a schema object (file ingest, user input, event construction), so code downstream can trust the values.
 * Prefer ``model_copy(update={...})`` to mutating a model in place. Events are deep copied on publish, so a schema object may safely travel inside an event.

Further reading:
 * :ref:`tavifields`: user-editable fields and where each is validated
 * :doc:`frontend/plot_data_model`: the ``Plot`` schema and its rules
 * :ref:`cfsignatures`: field-level reference for the data classes

Connections:
 - This **validates** data operations


.. _design__frontend_overview:

Frontend
========

Type: Function, Orchestrate

The frontend (``tavi.frontend``) holds all components associated with user interaction.
A *widget* in the TAVI sense refers to the combination of
the visible components of a feature (view) and operational components of a feature (presenter).
A TAVI *widget* is not to be confused with a ``QWidget``, a reusable component of our current UI library, Qt.

Further reading: :ref:`design__frontend` for the per-feature pages.

View
----

Type: Function

A view references the user visible and interactable components of TAVI.
The current view implementation uses **qtpy** on Qt 5.

Guidelines:
 * contains layout and Qt widgets only, with no business logic and no access to models
 * prefers base types, but can use domain types for convenience
 * exposes user actions as signals or callbacks for presenter connections

Further reading: :doc:`frontend/data_file_view`, :doc:`frontend/project_view`,
:doc:`frontend/group_fit_flow`, :ref:`tavifields`.

Connections:
 - This **demonstrates** state to a user
 - This **declares** user action toward the program

Presenter
---------

Type: Orchestrate

Presenters handle interaction between the frontend and backend.
View interaction is performed via Qt signals or callbacks in the current implementation's case.
Backend interaction is performed via Events or calls to the proxy of its associated model.

Further reading: :doc:`frontend/visualization_flow`, :doc:`frontend/group_fit_flow`,
:ref:`Taviclasses`.

Connections:
 - This **receives** user action from the View
 - This **provides** user intention to the Model
 - This **receives** notice of state modification from the Model
 - This **provides** notice of state modification to the View


.. _design__threading:

Threading
=========

Type: Facilitate

TAVI runs on two kinds of thread.
Details here matter because mistakes may flood the log in a best case and outright crash the program in the worst case.

* **The GUI thread** runs Qt. Only this thread may touch a ``QWidget``.
* **Worker threads.** Each model method called through its ``Proxy`` runs on a
  ``Worker`` thread from the ``WorkerPool`` singleton
  (``tavi.meta.multithreading``).

Messaging threading side effects:

* An event handler runs on whichever thread published the event. A presenter's
  handler therefore runs on a worker thread when a model published the event, and on
  the GUI thread when the chain started from a Qt slot.
* Since only the GUI thread may touch ``QWidget`` objects, presenters interacting
  with a view only interact with the view via Qt signal emissions or methods that
  produce a Qt signal emission to produce a change.
  See ``frontend/view/project_view.py`` for the pattern.
* An exception that escapes a Qt slot aborts the process under PyQt. The broker
  catches subscriber exceptions for this reason. Do not add code that re-raises
  out of a slot.

**Event depth limit.** ``EventBroker.call_depth_max`` (currently **6**) caps how
deeply publishes may nest: a handler that publishes another event goes one level
deeper. Exceeding it raises a ``RuntimeError``. Inside a chain the broker catches that
and reports it; a publish made outside any handler, such as directly from a Qt slot,
raises it to its caller. The counter is a single attribute on the singleton and is not per thread,
so chains running at the same time on different threads add to the same count.

* Raise the limit only when a legitimate new link in a chain needs it, and
  update this page and :doc:`../guides/event_broker` in the same change.
* If chain depth reaches the **double digits**, question the design instead
  of the limit. Flatten the chain, replace a broadcast with a direct ``Proxy``
  call, or split a compound event into prime ones.

Further reading:

* :ref:`Taviclasses` (Threading section): ``Proxy`` and ``WorkerPool``
* :doc:`../guides/event_broker`: dispatch and recursion semantics
* :doc:`recovery_service` and :doc:`../guides/recovery_service`: the
  worker → recovery → handler pipeline

Possible improvements
---------------------

None of these has caused a problem in practice. They are listed so that they are
considered before relying on more concurrency than TAVI uses today.

* **Queued work does not run in order.** Up to 8 workers run at once. Past that,
  requests are queued, and the most recently queued one is started first. A
  first-in, first-out queue would keep a burst of requests in the order the user
  made them. Even then, workers running side by side can finish in any order.
* **Shared stores are not locked.** Models hold handles to the same ``TaviData``
  dictionaries, and two workers may read and change them at the same time. Options
  include a lock around each store, or a single worker for every call that changes state.
* **The event depth count is shared by all threads.** Several chains running at once
  can reach the limit together although none is deep by itself. If that happens to a
  publish made directly from a Qt slot, the error escapes the slot. A count per thread
  would measure each chain on its own.


.. _design__ingestion:

Experiment Data Ingestion
=========================

Type: Function

Experiment files become ``RawScan`` objects in ``TaviData`` through one pipeline:

#. a ``FileStore`` resolves and validates paths, and reads text;
#. the ``RawScanLoadController`` asks the ``LoaderRegistry`` for its loaders and uses
   the ``RawScanClassifier`` (rule-based scoring) to choose a loader for each file;
#. the chosen loader parses the file into a validated ``RawScan``, which has a
   content-derived ``UUID``;
#. ``TaviProjectModel`` stores the scans and announces each one with ``AddRawScanEvent``.

The current production format is ORNL **SPICE** (``ORNLSpiceLoader``).
The pipeline is deliberately open to other formats by implementing new loaders.

Further reading:

* :ref:`design__load`: class, workflow and sequence diagrams
* :doc:`raw_scan_load_controller`, :doc:`loader_registry`, :doc:`filestore`
* :ref:`ORNLSpiceLoader <ornl_spice_loader>`, :doc:`../guides/loader_setup`,
  :doc:`../guides/rule_based_classifier`
* :doc:`frontend/project_view`: how loaded scans reach the Project Browser


.. _design__known_gaps:

Known Gaps
==========

These are places where the code does not yet match this page. Treat them as work to
do, not as patterns to copy.

* **Projects cannot be saved or loaded.** ``TaviData`` lives in memory only, so closing
  TAVI discards the session. The project file format, how older files would be
  upgraded, and which session state belongs in the file are all undecided.
* **The library depends on the backend for file classification.** ``ORNLSpiceLoader`` and
  ``RawScanLoadController`` import from ``tavi.backend.classification``.
* **Some frontend code reaches past the events and proxies.** ``FileMenuPresenter`` reads
  and writes the last opened folder through the filestore, because a proxy call cannot
  return a value. ``PlotterPresenter`` and ``FittingPresenter`` import the stateless
  functions in ``tavi.backend.model.plot_resolver``, and ``main_view`` imports
  ``help_function`` from ``tavi.backend.model.help_model``.
