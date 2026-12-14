ProcessOps
==========

.. class:: ProcessOps(tavi_data: TaviData, uuids: Sequence[UUID])

   Abstract base for operations that build derived :class:`ProcessedScan`
   objects from scans a project has already loaded. Lives in
   ``tavi.library.data.process_op``; each concrete operation is a module of its
   own under ``tavi.library.data.algorithms`` — ``append_ops.AppendOp``,
   ``equal_step_bin.EqualStepRebinOps`` and ``bin_by_tol.ToleranceRebinOps``.
   ``tavi.library.data.combine.CombineOps`` sits over the three as the single
   entry point a caller reaches for, resolving which of them the given
   parameters describe and returning what comes back.

   :param tavi_data: The project data holding the raw and processed scans that
      uuids are resolved against, via ``fetch_by_uuid``. Held as a
      ``ReadOnlyTaviData``: a ``TaviData`` is wrapped on construction, and one
      already wrapped is passed through, so a delegate shares its caller's wrapper.
   :type tavi_data: TaviData | ReadOnlyTaviData
   :param uuids: Origin scan uuids, in the order the operation takes them.
   :type uuids: Sequence[UUID]

Overview
--------

An operation is constructed with everything it needs, then run: ``exec()``
returns a ``ProcessedScan`` and registers it nowhere. ``AppendOp`` is the first
such operation — it appends several scans into one, taking the origin scans **by
uuid**, in the order their rows should be appended, and the **column names** to
carry over; the result is a ``ProcessedScan`` whose every requested column is the
origins' columns of that name laid end to end.

.. code-block:: python

    combined = AppendOp(tavi_data, [scan_a.uuid, scan_b.uuid], ["qh", "en", "detector"]).exec()

    assert combined.data.qh == list(scan_a.data.qh) + list(scan_b.data.qh)
    assert combined.prov.contributing_scans == {scan_a.uuid: 1, scan_b.uuid: 1}
    assert combined.tavimeta.friendly_name == f"{scan_a_name}+{scan_b_name}"

This is the "append" case of the scan-level processing anticipated in
:doc:`frontend/plot_data_model` — a derived scan a ``PlotSeries`` can point at,
carrying its own fresh ``UUID`` and recording where it came from, with no raw
scan mutated and nothing added to ``Plot``/``PlotSeries``.

.. mermaid::

    classDiagram
        class ProcessOps {
            <<abstract>>
            +ReadOnlyTaviData tavi_data
            +Sequence~UUID~ uuids
            +int size
            +validate()*
            +exec()* ProcessedScan
        }
        class AppendOp {
            +Sequence~str~ columns
            +validate()
            +exec() ProcessedScan
        }
        class ReadOnlyTaviData {
            +fetch_by_uuid(uuid) Scan
        }
        class ProcessedScan {
            +UUID uuid
            +ScanData data
            +ScanMetadata metadata
            +TaviMetadata tavimeta
            +Provenance prov
            +ScanDimension dimension
            +CombineRecipe recipe
        }
        class CombineRecipe {
            +list~CombineSource~ sources
            +list~UUID~ source_scan_uuids
            +list~str~ columns
            +CombineSettings settings
            +RebinMode mode
            +ScanDimension dimension
            +bool is_2d
        }
        class CombineOps {
            +Sequence~str~ columns
            +RebinMode mode
            +validate()
            +exec() ProcessedScan
        }
        ProcessOps <|-- AppendOp
        ProcessOps <|-- CombineOps
        ProcessOps ..> ReadOnlyTaviData : reads fetch_by_uuid()
        AppendOp ..> ProcessedScan : produces
        CombineOps ..> AppendOp : delegates to
        ProcessedScan "1" --> "1..*" Scan : derived from (prov.contributing_scans)
        ProcessedScan *-- CombineRecipe : records
        class CombineSource {
            +int order
            +UUID uuid
        }
        CombineRecipe *-- "1..*" CombineSource : sources

ProcessOps Members
------------------

.. attribute:: size

   Number of origin uuids the operation was given, for GUI generation.

.. method:: validate() -> None

   Raise if the operation's inputs cannot produce a scan. Subclasses define
   what "usable" means for their own inputs.

.. method:: exec() -> ProcessedScan

   Run the operation and return the derived scan, registered nowhere.

AppendOp
--------

.. class:: AppendOp(tavi_data: TaviData, uuids: Sequence[UUID], columns: Sequence[str])

   Append several scans into one, column by column.

   The origin scans are taken in the order given, and each requested column of
   the result is the origins' columns of that name laid end to end. Values are
   stored as plain floats, since loaders may hand back numpy arrays. Columns not
   named in ``columns`` are dropped.

   :param tavi_data: The pool the origin uuids are looked up in.
   :type tavi_data: TaviData
   :param uuids: Origin scan uuids, in the order their rows should be appended.
   :type uuids: Sequence[UUID]
   :param columns: Names of the columns to carry over. At least two, the first
      two becoming the result's ``tavimeta.default_axis``.
   :type columns: Sequence[str]

   .. method:: validate() -> None

      :raises ValueError: If fewer than two columns are requested.
      :raises KeyError: If a uuid is not present in the data pool, or an origin
         does not carry one of the requested columns.

   .. method:: exec() -> ProcessedScan

      Calls ``validate()`` first, then lays the origins' columns end to end.

      :returns: A ``ProcessedScan`` with a fresh uuid, each origin uuid recorded
         in ``prov.contributing_scans`` at weight 1, and the origins' friendly
         names joined with ``+`` as its ``tavimeta.friendly_name``. Its
         ``prov.raw_file`` and ``tavimeta.friendly_path`` are empty, and its
         ``recipe`` holds the uuids, the columns and ``AppendSettings()``.
      :rtype: ProcessedScan
      :raises ValueError: If fewer than two columns are requested.
      :raises KeyError: If a uuid is not present in the data pool, or an origin
         does not carry one of the requested columns.

CombineOps
----------

.. class:: CombineOps(tavi_data: TaviData, uuids: Sequence[UUID], columns: Sequence[str], norm: str = "", tol: Optional[float] = None, step: Optional[float] = None, start: Optional[float] = None, finish: Optional[float] = None, multiplication: float = 1.0)

   Combine one or more raw scans into a single ``ProcessedScan``.
   Lives in ``tavi.library.data.combine``.

   Which combination is run is read off the parameters rather than named, so a
   caller describes the result it wants instead of picking a class:

   .. list-table::
      :header-rows: 1
      :widths: 20 25 55

      * - Given
        - ``mode``
        - Delegate
      * - ``tol``
        - ``RebinMode.TOLERANCE``
        - ``ToleranceRebinOps(tavi_data, uuids, columns, norm, tol, multiplication)``
      * - ``step``
        - ``RebinMode.EQUAL_STEP``
        - ``EqualStepRebinOps(tavi_data, uuids, columns, norm, step, start, finish, multiplication)``
      * - neither
        - ``RebinMode.NONE``
        - ``AppendOp(tavi_data, uuids, columns)``

   ``CombineOps`` holds no binning maths of its own. It resolves the mode,
   refuses parameters that mode has no use for, delegates, and returns the result.

   .. code-block:: python

       result = CombineOps(
           tavi_data,
           [scan_a.uuid, scan_b.uuid],
           ["qh", "detector", "monitor"],
           norm="monitor",
           step=0.1,
           multiplication=10000,
       ).exec()

       assert result.uuid not in tavi_data.processed_scans
       assert result.tavimeta.normalization == Normalization(column="monitor", value=10000)
       assert result.recipe.settings == EqualStepSettings(step=0.1)

   :param tavi_data: The pool the origin uuids are looked up in, held read-only.
   :type tavi_data: TaviData | ReadOnlyTaviData
   :param uuids: Origin scan uuids, at least one, each of which must be a ``RawScan``.
   :type uuids: Sequence[UUID]
   :param columns: Names of the columns to carry over, at least two.
   :type columns: Sequence[str]
   :param norm: Column each bin is weighted by. Required by both rebins, and
      refused in append mode, which has no bin to weigh.
   :type norm: str
   :param tol: Selects the tolerance rebin; how close two ``columns[0]`` values
      must be to count as the same point. Mutually exclusive with ``step``.
   :type tol: Optional[float]
   :param step: Selects the equal-step rebin; the bin width.
   :type step: Optional[float]
   :param start: Outer edge of the first equal-step bin; read off the data if left out.
   :type start: Optional[float]
   :param finish: Outer edge of the last equal-step bin; read off the data if left out.
   :type finish: Optional[float]
   :param multiplication: Scale applied to the per-``norm`` y column and its
      ``error``. Refused in append mode, which has nothing to scale.
   :type multiplication: float

   .. attribute:: mode

      The ``RebinMode`` the parameters resolve to, so a GUI can ask a built
      operation what it will do before running it. Raises ``ValueError`` if both
      ``tol`` and ``step`` were given.

   .. attribute:: columns

      The columns the result carries, the first being the axis binned on.

   .. method:: validate() -> None

      Check that each parameter belongs to the mode it resolves to, then defer to
      the delegate for everything else — positive, finite ``tol``/``step``/
      ``multiplication``, ``finish > start``, ``norm`` among ``columns`` and not
      the y column, no carried ``error`` column, and every origin carrying every
      requested column. None of those checks is duplicated here.

      :raises ValueError: If ``tol`` and ``step`` are both given; if no uuids were
         given; if an origin is not a ``RawScan``; if ``start`` or ``finish`` was
         given without a ``step``; or if ``norm`` or a ``multiplication`` other
         than 1 was given with no rebin to apply it.
      :raises KeyError: If a uuid is not present in the data pool, or an origin
         does not carry one of the requested columns.

   .. method:: exec() -> ProcessedScan

      Calls ``validate()``, runs the delegate,
      and returns it. A refused combination stores nothing.

      :returns: The delegate's ``ProcessedScan`` unaltered — its columns, its
         ``error`` column where a rebin computed one, its
         ``prov.contributing_scans``, its friendly name and its ``recipe``.
      :rtype: ProcessedScan

CombineModel
------------

.. class:: CombineModel(tavi_data: TaviData)

   The backend model a GUI combination goes through. Lives in
   ``tavi.backend.model.combine_model``, behind ``CombineModelInterface`` and
   its ``CombineModelProxy``, and is constructed in ``tavi.__main__`` with
   ``TaviProjectModel.get_tavi_data_handle()`` — the whole project store rather
   than one handle into it, because a combination resolves its origins across
   every store and writes its result back into one.

   ``CombineModel`` holds no combining logic, and its request arrives already
   validated. Its single call, ``combine(request)``, turns the request into a
   ``CombineRecipe`` and runs ``ops_for(tavi_data, recipe, normalization)``,
   which lives in the same module — the same entry point a stored result's
   recipe is rerun through, with that result's ``tavimeta.normalization``:

   .. list-table::
      :header-rows: 1
      :widths: 30 70

      * - Step
        - What happens
      * - Columns
        - ``[x_axis, y_axis]``, then the normalization column if it names a
          third one; a histogram always takes ``[x, y, z, norm]``. The first
          two become the result's ``default_axis``, and the append drops every
          column not listed — so a ``norm`` left out would be gone before a
          rebin could weigh by it.
      * - Settings
        - A rebin's ``normalization`` is split off and passed to the op, which
          records it in the result's ``tavimeta.normalization``; the rest of a
          1D mode's settings is recorded exactly as asked for. A histogram's ``HistogramGridRequest`` is resolved against the data:
          each axis's ``AxisGrid`` (Start/Stop/Step, any of them blank) becomes
          the edges ``HistogramSettings`` keeps.
      * - Failure
        - What only the data can refuse — a column no origin carries, a grid
          range holding none of the points — is raised by the ops, published
          as a ``ReportErrorEvent`` and returned as
          ``ModelResponse(ERROR, message)`` rather than raised into a worker
          thread nothing is watching.
      * - Metadata
        - The result's ``metadata`` gets every value of the request,
          ``CombineRequest.as_metadata(source_scan_names)``: flat keys
          (``x_axis``, ``tol``, ``normalization.column``, a histogram's
          ``x.start``/``x.step`` ...) filed under the "Combine Request"
          category, blanks kept as ``None``, plus ``source_scan_names``.
          The recipe records what a
          rerun reads; the metadata records what the user typed, which for a
          histogram's grid differs. Names are written when the combine runs,
          so a source renamed later keeps its old name here.
      * - Success
        - ``CombineOps.exec`` the model publishes
          ``SaveProcessedScanEvent(processed_scan)``, then
          ``FocusEvent(ids=[processed_scan.uuid])`` so the fresh result
          replaces the old focus, exactly as selecting its tree row would.

   .. code-block:: python

       CombineModel(tavi_data).combine(
           CombineRequest(
               source_scan_uuids=[scan_a.uuid, scan_b.uuid],
               x_axis="qh",
               y_axis="detector",
               settings=EqualStepRequest(
                   step=0.02, start=0, finish=2, normalization=Normalization(column="monitor", value=10000)
               ),
           )
       )

   ``CombineRequest`` (``tavi.library.data.combine_request``) is the request
   itself: the origins, the axes, and ``settings`` — one model per mode, chosen
   by its ``RebinMode`` tag like the recipe's. An append reuses the recipe's
   ``AppendSettings``. ``ToleranceRequest`` and ``EqualStepRequest`` extend the
   recipe's settings with the ``normalization`` to weigh by, which the recipe
   leaves to the result's ``tavimeta``. A histogram has a request form of its
   own, ``HistogramGridRequest``, since its grid rule is resolved into edges. It subscribes to nothing: running a combination is
   a request exactly one model answers, so it is a direct call through the
   proxy, and the result is broadcast as an event. See
   :doc:`/guides/event_broker`.

   Every rule that needs no data is a pydantic constraint, checked as the
   request is built — a recipe read from disk is held to the same ones:

   .. list-table::
      :header-rows: 1
      :widths: 40 60

      * - Field
        - Rule
      * - ``source_scan_uuids``
        - at least one
      * - ``x_axis``, ``y_axis``, ``z_axis``, ``columns``
        - ``ColumnName``: trimmed, not blank
      * - ``tol``, ``step``, ``AxisGrid.step``
        - ``PositiveFloat``: greater than 0, finite
      * - ``start``/``finish``, ``AxisGrid.start``/``stop``
        - ``FiniteFloat`` or ``None``; when both are given, the upper lies
          above the lower
      * - a rebin request's ``normalization``
        - ``Weighting``: a trimmed, non-blank column and a positive, finite
          multiplication. A raw scan's ``Normalization`` is unconstrained,
          since a loader's preset may be blank or zero.
      * - ``HistogramSettings`` edges
        - at least two, strictly increasing

From the Combine tab
~~~~~~~~~~~~~~~~~~~~

``CombinePresenter`` (``tavi.frontend.presenter.combine_presenter``) owns the
``CombineView`` and is the only thing holding the two vocabularies together:
the view works in scan **names**, the model in **uuids**.

.. mermaid::

    sequenceDiagram
        actor User
        participant Tree as ProjectPresenter
        participant Broker as EventBroker
        participant Panel as CombinePresenter
        participant Model as CombineModel
        participant Ops as CombineOps
        participant Project as ProjectModel

        User->>Tree: select raw scans
        Tree->>Broker: publish FocusEvent(ids)
        Broker-->>Panel: FocusRawScanEvent(scans)
        Note over Panel: remembers uuid → name,<br/>offers the scans' columns,<br/>seeds the axis fields
        User->>Panel: Add Scans
        Note over Panel: stages the focused scans,<br/>the view lists their names
        User->>Panel: Combine
        Note over Panel: builds the visible tab's settings<br/>and the CombineRequest,<br/>pydantic refusal → ReportErrorEvent
        Panel->>Model: combine(CombineRequest)
        Model->>Ops: exec()
        Ops-->>Model: ProcessedScan
        Model->>Broker: publish SaveProcessedScanEvent
        Broker-->>Project: receive and save ProcessedScan
        Project->>Broker: publish AddProcessedScanEvent
        Broker-->>Tree: AddProcessedScanEvent
        Tree->>Tree: add_combined() — a row under /Combined
        Model->>Broker: publish FocusEvent([new uuid])
        Broker-->>Broker: TaviProjectModel clears the focus, then routes it<br/>as FocusProcessedScanEvent (or FocusHistogramEvent for a map)
        Note over Panel: not subscribed — a processed scan<br/>cannot be staged to combine again

A fresh combination or append is focused as soon as it is saved, and selecting
a row under ``/Combined`` later focuses it again, the same way a raw one is
focused: ``TaviProjectModel`` publishes ``FocusProcessedScanEvent``,
``PlotModel`` answers with a preview plot of its ``default_axis`` — the
combination's x and y columns — and from there it is staged, edited, saved and
shown in the data tab like any raw scan, its request listed as its metadata
(see :doc:`frontend/visualization_flow`). It travels on its own event rather than
``FocusRawScanEvent`` because ``CombinePresenter`` subscribes to that one, and
``CombineOps`` refuses processed origins.

The staged list is the user's own basket, so it outlives a selection: a
``ClearFocusEvent`` forgets only which scans *Add Scans* would stage next. A
``RemoveRawScanEvent`` unstages its related scan and prevents the list from
naming unresolvable data. The axis fields are re-seeded from each focused scan's
``tavimeta.default_axis``, as the plotter's are, so the panel cannot be left
naming the previous experiment's columns.

**Append** sends ``AppendSettings()``, which has no field for a weighting, so
the panel's Normalization and Multiplication are not sent with it. **Combine**
sends the settings of the visible tab only, built from its fields, so a value
left on another tab can neither fail validation nor reach the combination. The
default normalization is ``mcu``.

Every number field accepts only a number (a ``QDoubleValidator`` in the C
locale) and reads back as a ``float``, or ``None`` when blank. Combine stays
disabled while the multiplication, or any field on the visible tab, holds a
half-typed number such as ``1e``. A value pydantic refuses — a step of 0, a
Stop below its Start, a blank required step or normalization column — raises
``ValidationError`` as the presenter builds the request; the presenter reports
it as a ``ReportErrorEvent``, one ``field: reason`` line per refused value, and
never calls the model.

Key Design Decisions
--------------------

One class per operation
~~~~~~~~~~~~~~~~~~~~~~~

Each operation is its own ``ProcessOps`` subclass rather than a method on a
shared processor class. The base holds only what every operation needs — the
pool and the origin uuids — while operation-specific inputs (``columns`` for
append, a bin width for rebin) are constructor arguments of the subclass. An
operation is therefore a value that can be built, inspected (``size``) and
validated before it is run, which is what a GUI needs in order to offer the
operation before the user commits to it.

``validate`` is not enforced by the base
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``exec`` calls ``validate`` itself; the base class does not wrap it in a
template method. Operations differ in when their inputs can be checked — some
cheaply up front, some only once the origins are resolved — so forcing a single
validate-then-run order into the base would constrain subclasses without
protecting callers, who are free to call ``validate()`` on its own beforehand.

Producing is not storing
~~~~~~~~~~~~~~~~~~~~~~~~

``exec`` returns a ``ProcessedScan`` and registers it nowhere. An operation only
ever reads the pool it was handed, because the model layer owns ``TaviData``.
``ProcessOps.__init__`` enforces that by holding the pool as a ``ReadOnlyTaviData``
(see ``tavi.library.data.readonly_tavi_data``). The wrapper answers
``fetch_by_uuid`` and nothing else: an op that reaches for a store, ``all_scans``
or ``purge`` raises ``ReadOnlyError`` instead of quietly reading or changing
project state, and a new need is met by a named query on the wrapper rather than a
store to walk. The wrapper is live, not a snapshot, so scans the owner adds after
construction are still found, and every item it hands out is a deep copy.

A separate exception, on a different axis: the rebinning operations
``EqualStepRebinOps`` and ``ToleranceRebinOps`` reduce each bin by summing raw
counts against the monitor they were counted with, which is only meaningful on
data nothing has already reduced, so they refuse any origin that is not a
``RawScan``. ``CombineOps`` applies that check in every mode, including the
append one, so that one façade means raw scans whichever operation it resolves
to. Chaining is still available in the other direction — a rebinned scan is an
ordinary ``ProcessedScan`` and may be appended directly through ``AppendOp``,
plotted or fitted like any other.

The mode is inferred, and inapplicable parameters are refused
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``CombineOps`` takes no mode argument: ``tol`` means a tolerance rebin, ``step``
an equal-step one, and neither a plain append. The parameters already say which
combination is meant, and a separate mode argument would only create a second
place for them to disagree — a ``RebinMode.TOLERANCE`` carrying a ``step`` has no
reading. ``mode`` is still reported as a ``RebinMode`` so a caller can inspect a
built operation.

Having inferred it, ``CombineOps`` raises on any parameter that mode cannot use
rather than ignoring it: ``start`` or ``finish`` without a ``step``, or ``norm``
or a ``multiplication`` other than 1 with no rebin to apply them. Silently
dropping a ``norm`` would hand back an unnormalized scan to a caller who asked
for a normalized one, with nothing in the result saying so.

Every origin must carry every requested column
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``validate()`` resolves each origin and raises ``KeyError`` — naming the scan,
the missing columns and the columns it does carry — if any requested column is
absent. Skipping the missing column instead would leave the result's columns at
differing lengths, silently misaligning rows that are meant to be read together;
a scan whose ``qh`` is two values longer than its ``detector`` is not something a
caller can detect after the fact, so the operation refuses up front rather than
producing it. Because the check needs the origins resolved, it lives in
``validate()`` alongside the column-count check rather than in ``__init__``, and
a GUI can call ``validate()`` on its own to offer the operation before the user
commits to it.

Listing a uuid twice is still permitted: its rows appear twice while
``prov.contributing_scans`` keeps a single entry for it.

At least two columns, for the default axis
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The origins' ``default_axis`` need not survive the combination, since the axis
columns may not have been requested. The first two requested columns are used
instead — they are guaranteed to be present in the result — which is why fewer
than two columns raises rather than leaving a derived scan the frontend cannot
plot.

Only what describes the combination is kept
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``ScanMetadata`` is not carried over. Its fields (scan number, temperature,
monitor channel, ...) describe an individual origin rather than the
combination; carrying one origin's value forward would be a lie. The origins
remain recoverable per-uuid from ``TaviData`` through
``prov.contributing_scans``. ``tavimeta.normalization`` is ``None`` for an
append, and the rebin's ``Normalization(norm, multiplication)`` otherwise.

Provenance is the origin scans
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``prov.contributing_scans`` maps each origin uuid to weight 1 — the field's
intended use for derived scans, appending never modifying weights. ``raw_file``
is empty, because a processed scan has no file of its own. The origins' friendly
names appear in the processed scan's ``tavimeta.friendly_name``, joined with
``+``.

The recipe is enough to rerun the combination
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every ``ProcessedScan`` and ``HistogramData`` carries a ``CombineRecipe``
(``tavi.library.data.combine_recipe``): the origin uuids, the exact columns the
op was given, and the mode's settings — so the result says what it is without
anyone reading its friendly name.
``ops_for(tavi_data, scan.recipe, scan.tavimeta.normalization).exec()``
(``tavi.backend.model.combine_model``) rebuilds it from the same raw scans.

Each origin is a ``CombineSource(order, uuid)``, ``order`` 0 being appended
first. The order is stated rather than left to the origin's place in a list
because it is part of the result — rows are laid down in it and the friendly
name joins names in it — so a saved recipe says so outright. Orders must run
``0`` to ``n - 1`` with no gaps or repeats; the recipe keeps its sources sorted
by them, and ``recipe.source_scan_uuids`` reads them back as uuids in that
order. ``sources_in_order(uuids)`` numbers a list the way the ops do.

``settings`` is one model per ``RebinMode``, told apart by the ``mode`` each
stores, so no field is meaningful only in some modes:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Settings
     - Fields
   * - ``AppendSettings``
     - none
   * - ``ToleranceSettings``
     - ``tol``
   * - ``EqualStepSettings``
     - ``step``, ``start``, ``finish`` (``None`` is read off the data, which
       raw scans never change)
   * - ``HistogramSettings``
     - ``x_edges``, ``y_edges``

A histogram records the edges ``numpy.histogramdd`` laid rather than what was
asked for: a bin count, the panel's Start/Stop/Step and one-bin-per-position
all resolve to edges, and the edges are what reproduce the map. A recipe's
``dimension`` (``ScanDimension.ONE_D``/``TWO_D``) follows from its mode; a
mode it does not know is refused rather than taken as 1D.

A rebin's normalization is not in the recipe. Every rebin already records it in
the result's ``tavimeta.normalization``, where every scan keeps what its
intensity is counted against, so storing it twice would only let the two
disagree. A rerun passes it back to ``ops_for`` from there.

``Normalization(column, value)`` (``tavi.library.data.normalization``) is one
type wherever intensity is "per ``value`` of ``column``": a raw scan's counting
preset, a rebin's weighting column and multiplication, and a histogram's. It
replaces the ``(str, float)`` tuples ``TaviMetadata`` and ``CombineRequest``
carried before.

Every processed scan serializes to JSON
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``UUID`` serializes as its bare string, because every ``TaviData`` store and
``prov.contributing_scans`` is a dict keyed by it and JSON object keys must be
strings; it validates from either form. ``HistogramData``'s grids are typed
``FloatArray``/``IntArray`` (``tavi.meta.ndarray``): numpy arrays in
Python, nested lists in JSON, a ``NaN`` bin written as ``null`` and read back as
``NaN``. ``TaviData`` with raw and processed scans round-trips through
``model_dump_json``/``model_validate_json``.

Each processed scan stores its kind
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``HistogramData`` is a ``ProcessedScan``: a subclass that adds the map. A plain
``ProcessedScan.dimension`` is always ``ScanDimension.ONE_D`` and
``HistogramData.dimension`` always ``ScanDimension.TWO_D``
(``tavi.library.data.enum.scan_dimension``), written to JSON as ``"1d"`` and
``"2d"``. ``SaveProcessedScanEvent`` is typed ``ProcessedScan``, which a
histogram already is. ``TaviData.processed_scans`` is typed
``StoredProcessedScan``, the two classes told apart by ``dimension``, so a saved
project says which kind each entry is and loading reads the tag instead of
guessing from which fields are present — a map relabelled ``"1d"`` is refused
rather than read as a ``ProcessedScan`` with its grids dropped. A scan also
refuses a ``recipe`` whose ``dimension`` differs from its own, so a 1D scan can
never claim a histogram's recipe.

Because a histogram passes ``isinstance(scan, ProcessedScan)``, code that
treats the two differently checks for ``HistogramData`` first.

The tags are ``Literal`` enum members
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each settings model types ``mode`` as a ``Literal`` of its own ``RebinMode``
member, and each scan class types ``dimension`` as a ``Literal`` of its own
``ScanDimension`` member; ``HistogramData`` narrows the one it inherits. That
lets pydantic's built-in ``Field(discriminator=...)`` pick the class, from
Python objects and from JSON alike, and refuse an instance built with another
member's tag. A ``frozen`` default alone would not: it only stops the field from
being reassigned after construction, so it is kept alongside the ``Literal`` for
that. A tag missing from JSON is refused rather than defaulted.
