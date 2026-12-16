The ``.nxstas`` Project File
============================

A TAVI project - everything a ``TaviData`` holds - is saved as one HDF5 file
laid out in the NeXus format, with the extension ``.nxstas``. The file
serves two readers:

- TAVI itself, which must get back exactly the ``TaviData`` it saved.
- Any NeXus tool (h5web, silx, nexusformat, ...), which should be able to
  open the file, browse every scan, and plot it without knowing TAVI.

.. code-block:: python

   tavi_data.save_nexus("project.nxstas")
   tavi_data = TaviData.load_nexus("project.nxstas")

Each component saves itself
---------------------------

There is no separate serializer. Every item stored in ``TaviData`` writes and
reads its own group:

.. code-block:: python

   def to_nexus(self, group: h5py.Group) -> None: ...

   @classmethod
   def from_nexus(cls, group: h5py.Group) -> Self: ...

The caller creates an empty group for the item, chooses its name and passes it
in. The item sets the group's ``NX_class`` and writes its contents. For
example, ``TaviData`` creates ``/<scan uuid>`` and passes it to the scan, which
makes it an ``NXentry``. The scan in turn creates ``data`` and passes it to its
``ScanData``, which makes it an ``NXdata``. Each component therefore decides
what it is, but not where it sits in the file.

A group with no item behind it, such as ``tavi_project`` or a scan's ``tavi``,
gets its ``NX_class`` from the code that creates it.

``TaviData.save_nexus`` is the master save. It opens the file, writes the root
attributes, creates one group per item and calls that item's ``to_nexus``.
``TaviData.load_nexus`` walks the same groups and calls ``from_nexus`` on the
class each group names.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Component
     - Writes into its group
   * - ``ScanData``
     - ``NX_class="NXdata"``, and one float64 dataset per column, in column order.
   * - ``ScanMetadata``
     - ``NX_class="NXcollection"``, and one dataset per field (see
       *Metadata values* under `Key decisions`_), plus a ``categories``
       attribute holding JSON.
   * - ``Scan`` (``RawScan``)
     - ``NX_class="NXentry"``, a ``uuid`` attribute and a ``title``
       dataset (the friendly name).
       A ``data`` group filled by ``ScanData``, with ``signal`` and ``axes``
       taken from ``tavimeta.default_axis``.
       A ``metadata`` group filled by ``ScanMetadata``.
       A ``tavi`` NXcollection holding ``tavimeta`` and ``prov`` as JSON.
   * - ``ProcessedScan``
     - All of ``Scan``'s, plus a ``dimension`` attribute and ``tavi/recipe``
       as JSON.
   * - ``HistogramData``
     - All of ``ProcessedScan``'s, plus a ``histogram`` NXdata holding the
       map. ``intensity`` is the signal over ``x_centers`` and
       ``y_centers``. The errors are in ``intensity_errors``. The edges,
       ``counts`` and ``norm_sums`` are stored alongside. This NXdata is the
       entry's ``default``.
   * - ``Plot``, ``FitEntry``, ``FitSummary``, ``ScanFilter``
     - ``NX_class="NXcollection"``, ``uuid`` and ``tavi_class``
       attributes, and the whole model as one JSON ``model`` dataset (via the
       ``NexusJsonModel`` mixin).

``from_nexus`` gathers a plain field dict and ends with
``cls.model_validate``, so every pydantic check runs on load just as it does
when an item is first made. For example, a recipe must match its scan's
dimension. ``Scan`` is a pydantic dataclass mixed into the model subclasses,
so the field dict is built by a ``_nexus_fields`` classmethod that each
subclass extends with ``super()``.

The helpers every component shares are in ``tavi.library.data.nexus_io``. They
cover groups, name escaping, metadata values, columns and JSON.

File layout
-----------

.. code-block:: text

   /                          tavi_format="nxstas", tavi_format_version=1, creator="TAVI",
   |                          creator_version, file_name, file_time, HDF5_Version, h5py_version,
   |                          default=<first scan>
   +-- <scan uuid>/           NXentry, tavi_store="raw_scans" | "processed_scans", uuid,
   |   |                      dimension (processed only), default="data" | "histogram"
   |   +-- title
   |   +-- data/              NXdata, signal=<y>, axes=<x>    <column>, ...
   |   +-- metadata/          NXcollection, categories        <field>, ...
   |   +-- tavi/              NXcollection                    tavimeta, prov, recipe
   |   +-- histogram/         NXdata (2D only)                intensity, intensity_errors, ...
   +-- tavi_project/          NXentry, tavi_store="project"
       +-- plots/             NXcollection                    <uuid>/model
       +-- fits/              NXcollection                    <uuid>/model
       +-- filters/           NXcollection                    <uuid>/model

.. mermaid::

   sequenceDiagram
       participant Caller
       participant TaviData
       participant Scan as RawScan / ProcessedScan / HistogramData
       participant Item as Plot / FitEntry / FitSummary / ScanFilter
       Caller->>TaviData: save_nexus(path)
       TaviData->>TaviData: open path.tmp, write root attributes
       loop each raw scan, then each processed scan
           TaviData->>Scan: to_nexus(new empty group)
       end
       loop plots, fits, filters
           TaviData->>Item: to_nexus(new empty group)
       end
       TaviData->>TaviData: os.replace(path.tmp, path)

Key decisions
-------------

Hybrid: native data, JSON pointers
   Scans hold data, so they are stored natively, where a NeXus tool can plot
   them. Plots, fits and filters hold only uuids and the raw panel state, which
   a NeXus tool cannot draw. Mapping each of their nested fields to HDF5 by
   hand would be a second schema to keep in step with the models, so each is
   stored whole as JSON instead. Its own pydantic model still validates it on
   load.

Groups are named by uuid
   Uuids are unique and are legal HDF5 names. Friendly names are neither
   unique nor guaranteed legal. The friendly name is stored in ``title``.
   Loading reads each item's ``uuid`` attribute and never parses a group's
   name.

Order is tracked
   Every group is created with ``track_order=True``. Without it, HDF5 lists
   links alphabetically, which would scramble each scan's column order and each
   store's load order. ``TaviData.filter_raw_scans`` promises load order.

Names are escaped reversibly
   A column or metadata key may contain ``/``, or be ``""`` or ``"."``, and HDF5
   refuses all three as names. ``escape_name`` writes ``%`` as ``%25``, ``/`` as
   ``%2F``, ``"."`` as ``%2E``, and ``""`` as a lone ``%``. ``unescape_name``
   reverses each of these.

Metadata values
   A text, number or numeric numpy array value (a UB matrix, lattice
   parameters) is stored as itself, so NeXus tools show it plainly. Anything
   else, such as the SPICE loader's ``errors`` and ``others`` lists, is stored
   as JSON and marked ``encoding="json"``. Values come back as the type they
   were written as, except that a numpy scalar comes back as the matching
   Python number.

NaN survives
   Pydantic's JSON mode writes NaN as ``null``, and a float field then refuses
   to load it, for example a fit's NaN reduced chi-squared. JSON is therefore
   produced from a Python-mode dump with ``json.dumps``, which writes ``NaN``,
   and read back with ``json.loads``.

Saves are atomic
   The file is written to ``<path>.tmp`` and moved over ``path`` only once it
   is complete. A save that fails partway leaves the previous project as it
   was.

Raw scans are embedded
   A raw scan's uuid is the md5 of its source file, and it is restored as is.
   A project therefore opens without the original SPICE files, and loading the
   same folder again still skips scans the project already has.

Versioned
   ``load_nexus`` raises ``ProjectFileError`` in these cases:

   - the file cannot be opened as HDF5;
   - the file lacks ``tavi_format="nxstas"``;
   - the file was written with a ``tavi_format_version`` newer than this TAVI
     reads;
   - an item fails to validate. The error names that item's path in the file.

   A future change to the layout bumps ``FORMAT_VERSION``.

Not yet
-------

- The File menu's Save Project and Load Project are not wired to this yet.
- Datasets are not compressed.
- Raw scans are not written to the strict ``NXtas`` application definition,
  which would need each loader to say which instrument field each of its
  columns is.
