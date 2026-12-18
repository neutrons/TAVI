.. _glossary:

########
Glossary
########

Key concepts in TAVI. Each entry provides a brief explanation with links
providing further detail. Terms are grouped by area and listed alphabetically within each
group.


Project data
============

See :doc:`/design/taviclasses`.

.. glossary::
   :sorted:

   Combination
      Making one processed :term:`scan` by joining several and
      optionally rebinning the result. The result records input options, so
      combinations are reproducible from raw scans. A combination
      makes either a 1D processed scan or a :term:`histogram`. See
      :doc:`/design/process_data`.

   Criterion
      One condition of a :term:`filter`: a comparison of a scan's
      :term:`metadata` or :term:`scan data` against a value.

   Filter
      A named set of :term:`criteria <criterion>` that narrows which raw scans
      the project tree lists. See :doc:`/design/frontend/filter_model`.

   Fit
      A model of a background and peaks matched to scan data stored in the
      :term:`project` as input settings and found output parameters.
      Like a :term:`plot`, it is a collection, with one member per scan wherein
      a fit of one scan is a collection with one member. See
      :doc:`/design/frontend/fit_data_model`.

   Histogram
      A 2D processed :term:`scan` as an intensity map over a grid of two axes.
      Produced from a :term:`combination`, a histogram is
      a grid of bins each holding associated measured intensity
      viewed as a map. See :doc:`/design/histogram`.

   Metadata
      Arbitrary information included with a :term:`scan`, as recorded in its
      data file.

   Normalization
      What a scan's intensity is counted against: a column and an amount, such
      as counts per 10 s of ``time`` or per 10\ :sup:`4` counts of
      ``monitor``.

   Plot
      A composition of one or more :term:`series` shown together. A plot holds
      no data, only pointers to the scans it draws. See
      :doc:`/design/frontend/plot_data_model`.

   Project
   TaviData
      Everything the user has loaded or made: scans, plots, fits and filters.
      The project is the single source of truth for domain data. When a
      use-case document says an item is *cached*, it means it is in the
      project.

   Scan
      One measurement: its :term:`scan data`, its :term:`metadata`, its
      :term:`TaviMetadata`, and provenance. A *raw* scan is read from a
      data file and data from the file is considered immutable; a *processed* scan is
      made by a :term:`combination`.

   Scan Data
      The actual column data of a :term:`scan`.

   Series
      A reference to a subset of a :term:`scan`, such as which of its columns
      serve as x, y and error for use in operations such as plotting and
      fitting. A :term:`plot` is composed of series. The :term:`focus`,
      :term:`stage`, and :term:`fit` all work on series.

   TaviMetadata
      The select key-value pairs from a scan's :term:`metadata` that TAVI
      uses to operate.  Caveat:  There is no enforcement of TaviMetadata as a pure view.
      Current implementation may allow it to diverge from the underlying :term:`metadata`.

   TaviProject File
      A file that stores the state of TAVI, so a session can be saved and
      loaded again later. *Not yet implemented.*

   UUID
      The identity of a project item. Everything outside the models refers to
      project items by UUID, never by holding the item itself.


Architecture
============

See :doc:`/design/taviclasses`, :doc:`/guides/event_broker` and
:doc:`/design/frontend/visualization_flow`.

.. glossary::
   :sorted:

   Configuration
      The application's static settings, including those that are
      environment dependent. Settings are defined once in a central place and
      read by name, rather than defined in implementation.

   Error Recovery
      TAVI error handling and classification. A recoverable error means TAVI can
      continue operation to reach the user's goal. A non-recoverable error ends the current
      action, and the user starts it again. See :doc:`/design/recovery_service`.

   Event
      A message broadcast to all subscribers of that type of message. Each event
      explicitly expresses a single goal that cannot be expressed as a
      composition of other events. Clearing the focus is a ``ClearFocusEvent``,
      not a focus on nothing, and a new selection is a clear followed by a
      focus, not one "selection changed" event. Events are named
      ``VerbNounEvent``, from an :term:`event verb` and an :term:`event noun`.

   Event Noun
      The subject of an event: a domain concept, such as a scan, a plot or a
      fit, or a reference to instances of one, such as the :term:`focus` or
      the :term:`stage`. It names the domain, never a widget.

   Event Verb
      The action operating on the :term:`event noun`: the kind of change, drawn from a
      fixed lexicon. For example, *Focus* and *Stage* add to a set, *Clear*
      empties one, *Sync* states how something stands now, *Save* writes it
      into the project, and *Add* and *Remove* announce that it entered or left
      the project. See :ref:`event_lexicon` for the full list.

   Focus
      A reference to the scans, plots, and fits the user is looking at: the
      items selected in the project tree and the series on the plotter. Focus
      is for looking.

   Group Fit
      A :term:`fit` run over a group of scans together, typically a sweep in
      temperature or field. It is for display and comparison; what the project
      keeps is a summary of one fitted parameter against a per-scan average. See
      :doc:`/design/frontend/group_fit_flow`.

   Lead
      The first staged series: the one the plotter, the Data File tab, and the
      fitting panel show. There is no separate "active" series; with one series
      staged, it leads.

   Library
      The core science and data processing behind TAVI.
      Scripts can use it directly with the GUI being one such user.

   Loader
      A plugin that reads one scan file format into raw scans. See
      :doc:`/design/loader_registry`.

   Model-View-Presenter
   MVP
      TAVI's GUI pattern. *Models* own domain :term:`state`. *Views* are how
      the UI looks, with no business logic. *Presenters* are how it behaves:
      they connect views to models through :term:`events <event>`, holding
      UUIDs but never domain objects.

   Proxy
      A stand-in for a model. It accepts requests on the model's behalf and
      passes them to the model on a separate thread. Unlike an :term:`event`,
      which one sender broadcasts to many subscribers, a proxy carries requests
      from many callers to the one model that owns the state they change.

   Read-Only Wrapper
      A wrapper around the :term:`project` for code that may read it but not
      own it. It signals a boundary; it is not a security measure.

   Stage
      The part of the :term:`focus` that edits and fits apply to.

   State
      The domain data at the core of TAVI from which everything else reacts.
      Because every part of the application depends on it, ownership of state
      and controlled access to it are what make the application behave
      predictably. A script that uses the :term:`library` holds its own state.
      In the GUI only the models hold it; every other part asks a model to
      change it and is told when it has changed.

   Widget
      A :term:`view <MVP>` coupled with its presenter: how a piece of the UI
      looks together with how it behaves. A Qt widget is the same idea,
      though it differs in the details.
