Setting Up a New Loader
=======================

The TAVI framework provides a plugin-based architecture for handling different scan file formats through the **Loader** system. This guide explains how to create and register a new loader so it gets automatically picked up by the `LoaderRegistry` and integrated into the `RawScanClassifier` flow.

Overview
--------

The loader system consists of three main components:

1. **LoaderInterface**: Abstract interface that all loaders must implement
2. **LoaderRegistry**: Singleton that manages and coordinates all loaders
3. **RawScanClassifier**: Uses the registry to automatically classify scan file types

The classification flow works as follows:

.. code-block:: text

    File Path → RawScanClassifier → LoaderRegistry → All Loaders
                                         ↓
                        Each loader scores the file
                                         ↓
                        Highest scoring loader wins
                                         ↓
                                   File Type Identified

Step 1: Create Your Loader Class
--------------------------------

Create a new Python file in ``src/tavi/library/storage/loader/`` directory. Your loader must inherit from ``AbstractLoader``.

The example reads a made-up text format called "MyFormat". The first line
identifies the format, ``key: value`` lines hold the metadata, and a table
follows:

.. code-block:: text

    myformat 1
    title: elastic line
    x: qh
    y: detector
    monitor: 10000

    qh   detector  monitor
    0.9  12        10000
    1.0  250       10000
    1.1  15        10000

.. code-block:: python
    :caption: src/tavi/library/storage/loader/my_format_loader.py

    """MyFormat scan file loader."""

    from pathlib import Path
    from typing import Any

    from tavi.library.data.enum.raw_scan_type import RawScanType
    from tavi.library.data.normalization import Normalization
    from tavi.library.data.scan import UUID, Provenance, RawScan, ScanData, ScanMetadata, TaviMetadata
    from tavi.library.storage.loader.interface.base import AbstractLoader

    _FIRST_LINE = "myformat 1"


    class MyFormatLoader(AbstractLoader):
        """Loader for MyFormat scan files."""

        def get_scan_type(self) -> RawScanType:
            """Return the type this loader reads, which is also its key in the registry."""
            return RawScanType.MyFormat

        def get_score(self, path: str) -> float:
            """Return 1 for a file that starts with the MyFormat line, and 0 for any other."""
            try:
                text = self.filestore.read_text_file(path)
            except UnicodeDecodeError:
                # Every loader is asked about every file, including ones that are not text.
                return 0.0
            return 1.0 if text.startswith(_FIRST_LINE) else 0.0

        def load(self, path: str) -> RawScan:
            """Load the scan in the file at ``path``."""
            uuid = self.generate_uuid(path)
            return self.adapt_scan_data(
                uuid=uuid,
                values=self.parse_scan_values(path),
                meta=self.parse_metadata(path),
                tavi_meta=self.parse_tavi_metadata(path),
                prov=Provenance(raw_file=path, contributing_scans={uuid: 1}),
            )

        def parse_metadata(self, path: str) -> ScanMetadata:
            """Return every header entry, grouped under one heading for the Data File tab."""
            header, _ = self._sections(path)
            return ScanMetadata(data=header, categories={"MyFormat Metadata": list(header)})

        def parse_tavi_metadata(self, path: str) -> TaviMetadata:
            """Return the default axes, the name and folder shown in the tree, and the normalization."""
            header, _ = self._sections(path)
            return TaviMetadata(
                default_axis=(header["x"], header["y"]),
                friendly_name=Path(path).stem,
                friendly_path="MyFormat",
                normalization=Normalization(column="monitor", value=float(header["monitor"])),
            )

        def parse_scan_values(self, path: str) -> ScanData:
            """Return the table as one list of numbers per column."""
            _, table = self._sections(path)
            names, *rows = [line.split() for line in table]
            return ScanData(data={name: [float(row[i]) for row in rows] for i, name in enumerate(names)})

        def parse_external_metadata(self, path: str) -> dict[str, Any]:
            """Return nothing, because MyFormat keeps everything in one file."""
            return {}

        def adapt_scan_data(
            self, uuid: UUID, values: ScanData, meta: ScanMetadata, tavi_meta: TaviMetadata, prov: Provenance
        ) -> RawScan:
            """Combine the parsed parts into a RawScan."""
            return RawScan(uuid=uuid, data=values, metadata=meta, tavimeta=tavi_meta, prov=prov)

        def _sections(self, path: str) -> tuple[dict[str, str], list[str]]:
            """Split the file into its header entries and its table lines."""
            header_text, table_text = self.filestore.read_text_file(path).split("\n\n", 1)
            entries = [line.split(":", 1) for line in header_text.splitlines()[1:]]
            return {key.strip(): value.strip() for key, value in entries}, table_text.strip().splitlines()

What the rest of TAVI expects from the ``RawScan`` you return:

- ``default_axis`` names two columns that exist in ``data``. They are what the
  scan is first plotted with.
- Columns are lists of numbers, all the same length. A name that starts with a
  digit needs a leading underscore.
- ``metadata.categories`` lists the metadata keys under each heading in the Data
  File tab. A key that is in no category is not shown there.
- ``friendly_path`` is the folder in the project tree. Use ``/`` for nested
  folders.
- ``uuid`` comes from ``generate_uuid``, which hashes the file's text. Loading
  the same file twice then adds it once.

All eight methods above are abstract on ``LoaderInterface`` — omit one and
Python refuses to instantiate the class. ``AbstractLoader`` supplies only
``__init__``, ``set_filestore`` and ``generate_uuid``.

.. note::

   Both the example and ``ORNLSpiceLoader`` widen ``adapt_scan_data`` to take the
   uuid and provenance too. ``ORNLSpiceLoader`` also widens
   ``parse_external_metadata(file_path, ub_name)`` to take the UB filename it read
   out of the header. Since ``load()`` is the only caller, the
   widening is invisible to the registry — but it does mean the interface
   signatures are a lower bound, not a guarantee.

Step 2: Add Enum Value for Your Format
---------------------------------------

Add your format to the ``RawScanType`` enum in ``src/tavi/library/data/enum/raw_scan_type.py``:

.. code-block:: python

    """Enumeration of raw scan types."""

    from enum import StrEnum


    class RawScanType(StrEnum):
        """Enumeration of supported raw scan file types."""

        ORNLSpice = "ORNLSpice"
        MyFormat = "MyFormat"  # Add your format here
        NONE = "None"

Step 3: Register Your Loader
-----------------------------

Register your loader in the ``LoaderRegistry`` singleton located at ``src/tavi/library/storage/loader/loader_registry.py``:

.. code-block:: python

    """Loader registry singleton."""

    from neutrons_standard.decorators.singleton import Singleton

    from tavi.library.storage.interface.filestore_interface import Filestore
    from tavi.library.storage.loader.default_loader import DefaultLoader
    from tavi.library.storage.loader.interface.base import AbstractLoader
    from tavi.library.storage.loader.my_format_loader import MyFormatLoader  # Add import
    from tavi.library.storage.loader.ornl_spice_loader import ORNLSpiceLoader


    @Singleton
    class LoaderRegistry:
        """Registry for managing loaders."""

        def __init__(self) -> None:
            """Initialize registry with filestore."""
            self.registry: dict[str, AbstractLoader] = {}
            self.filestore = None

            self._register_loader(ORNLSpiceLoader(self.filestore))
            self._register_loader(MyFormatLoader(self.filestore))  # Add your loader
            self._register_loader(DefaultLoader(self.filestore))

        # ... rest of the implementation

Two things to note about this constructor:

- It takes **no arguments**. ``self.filestore`` starts as ``None`` and every
  loader is constructed with that ``None``. The real filestore is injected later
  by ``tavi.library.init()`` calling ``set_filestore()``, which propagates it to
  every registered loader. Your loader must therefore tolerate being constructed
  with a ``None`` filestore — do no file I/O in ``__init__``.
- ``_register_loader`` derives the registry key from ``loader.get_scan_type()``,
  which is why Step 2's enum value has to exist before this works.

**Registration order does not set priority.** Selection is purely by highest
score (see `How Classification Works`_); the registry is a dict and
``RawScanClassifier`` iterates all of it. ``DefaultLoader`` is harmless anywhere
in the order because it always scores ``0``. Order only breaks a tie: the
classifier replaces its running best on a *strictly* greater score, so if two
loaders return the same score the earlier-registered one wins.

Step 4: Test Your Loader
------------------------

Create tests to verify your loader:

1. **Scoring**: Test that `get_score()` returns appropriate scores for your format
2. **Loading**: Test that `load()` correctly reads and parses files
3. **Classification**: Test that `RawScanClassifier` correctly identifies your file type

Example test:

.. code-block:: python
    :caption: tests/unit/library/storage/loader/test_my_format_loader.py

    """Tests for MyFormatLoader."""

    import pytest

    from tavi.backend.classification.raw_scan_classifier import RawScanClassifier
    from tavi.library.data.enum.raw_scan_type import RawScanType
    from tavi.library.storage.loader.loader_registry import LoaderRegistry
    from tavi.library.storage.loader.my_format_loader import MyFormatLoader
    from tavi.library.storage.local_file_store import LocalFileStore

    TEXT = """myformat 1
    title: elastic line
    x: qh
    y: detector
    monitor: 10000

    qh   detector  monitor
    0.9  12        10000
    1.0  250       10000
    """


    @pytest.fixture()
    def scan_file(tmp_path):
        path = tmp_path / "scan0001.myformat"
        path.write_text(TEXT)
        return str(path)


    def test_load(scan_file):
        scan = MyFormatLoader(LocalFileStore()).load(scan_file)

        assert scan.data.data["detector"] == [12.0, 250.0]
        assert scan.tavimeta.default_axis == ("qh", "detector")
        assert scan.metadata.data["title"] == "elastic line"


    def test_classification(scan_file):
        LoaderRegistry().set_filestore(LocalFileStore())

        assert RawScanClassifier().get_classification(scan_file) == RawScanType.MyFormat

Then check it in the application: run ``pixi run tavi``, load a folder that
holds one of your files next to a SPICE file, and confirm that both appear and
plot.


How Classification Works
------------------------

When ``RawScanClassifier.get_classification(file_path)`` is called:

1. It retrieves all registered loaders from ``LoaderRegistry.get_loaders()``
   (which refreshes the filestore on each loader first)
2. It calls ``get_score(file_path)`` on **each** loader
3. It tracks which loader returned the highest score, starting from
   ``(RawScanType.NONE, 0)`` and replacing only on a strictly greater score
4. It returns the ``get_scan_type()`` of the winning loader
5. If no loader scores above 0, the initial ``RawScanType.NONE`` survives, and
   ``RawScanLoadController`` resolves that to ``DefaultLoader`` — which raises
   ``RuntimeError`` if anything then calls ``load()``

.. code-block:: python

    # Example with multiple loaders
    classifier = RawScanClassifier()

    # LoaderRegistry contains: [ORNLSpiceLoader, MyFormatLoader, DefaultLoader]
    # For "scan.myformat":
    #   ORNLSpiceLoader.get_score("scan.myformat") → 0.2 (it holds a table of numbers)
    #   MyFormatLoader.get_score("scan.myformat") → 1.0
    #   DefaultLoader.get_score("scan.myformat") → 0.0
    # Winner: MyFormatLoader
    file_type = classifier.get_classification("scan.myformat")
    # Result: RawScanType.MyFormat

Best Practices
--------------

1. **Implement Robust Scoring**: Your `get_score()` method should be fast and use multiple heuristics, returning a float between 0.0 and 1.0:

   - Check file extension
   - Validate magic bytes (file header)
   - Check for format-specific markers
   - Examine file structure

2. **Handle Edge Cases**: Return 0.0 for files you can't handle, not negative scores

3. **Document Your Format**: Add docstrings explaining what file formats your loader supports

4. **Fail Gracefully**: If file parsing fails in `load()`, raise clear exceptions with context

5. **Keep Score Ranges Consistent**:

   - 0.0 = definitely not your format
   - 0.01-0.5 = uncertain
   - 0.51-1.0 = confident match

Example: Real-World Implementation
-----------------------------------

The ``ORNLSpiceLoader`` demonstrates a production-ready implementation:

.. code-block:: python

    class ORNLSpiceLoader(AbstractLoader):
        """Loader for ORNL Spice format scan files."""

        def __init__(self, filestore: FileStoreInterface) -> None:
            """Initialize ORNL Spice loader with classifier."""
            super().__init__(filestore)
            self.classifier = RuleBasedClassifier(filestore)
            self.classification_rules = ORNLSpiceRuleSet()

        def get_score(self, file_path: str) -> float:
            """Get score for scan using rule-based classification."""
            # RuleBasedClassifier is a singleton, so rebind the filestore each
            # call - this loader may have been constructed with a None filestore.
            self.classifier.set_filestore(self.filestore)
            return self.classifier.get_score(file_path, self.classification_rules)

This example shows how you can:
- Use helper classifiers for complex format detection
- Leverage rule sets for sophisticated scoring logic
- Maintain clean separation of concerns

Before You Start a Real Format
------------------------------

Some limits lie outside the loader itself:

- **SPICE may claim part of your file.** Its score is the fraction of five checks
  that pass, and three of them are general: a ``.dat`` extension, a line starting
  with ``#``, and a table of numbers. A text format with all three scores 0.6 as
  SPICE, so return a higher score for files you are sure of.
- **Files over 1 MB are skipped without a message.** The limit is
  ``library.filestore.raw.size-limit`` in
  ``src/tavi/resources/application.yml``.
- **One file that fails to load stops the whole folder.** Score 0 for files you
  cannot read, rather than failing in ``load``.
- **Binary formats need more work.** The filestore reads only UTF-8 text, and
  ``generate_uuid`` uses it. Add a method that reads bytes to
  ``FileStoreInterface`` and ``LocalFileStore``, and override ``generate_uuid``
  to hash those bytes.
- **Some geometry in** ``Experiment`` **works only with SPICE.** Other loaders get
  "Loader not implemented." Plotting, fitting and combining do not depend on it.

Troubleshooting
---------------

**My loader never gets selected**
    - Check that `get_score()` returns a higher score than other loaders for your file type (between 0.0 and 1.0)
    - Verify your loader is registered in `LoaderRegistry.__init__()`
    - Ensure `get_scan_type()` returns the correct enum value

**My files do not appear, and there is no error**
    - Check that each file is under the size limit above
    - An applied filter may be hiding them

**RawScanType.NONE is returned**
    - All loaders returned score 0.0, or no loaders were registered
    - Verify your loader's `get_score()` implementation returns values between 0.0 and 1.0
    - Check that your `RawScanType` enum value exists

**Precommit checks fail**
    - Add module and class docstrings to your loader file
    - Add docstrings to all public methods
    - Run `ruff format` to auto-fix formatting issues

See Also
--------

- :doc:`rule_based_classifier` - For implementing complex classification logic
- Loader Interface: ``src/tavi/library/storage/loader/interface/loader_interface.py``
- Existing Implementations: ``src/tavi/library/storage/loader/ornl_spice_loader.py``
