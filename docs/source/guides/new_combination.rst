.. _how_to_new_combination:

====================================
Add a way to combine or rebin scans
====================================

Every combination turns a list of raw scans into one new processed scan. The
calculation is a library class. The rest is describing the user's choice so
that it can be checked, recorded with the result and run again.

.. mermaid::

   flowchart LR
     V["Combine tab"] --> Rq["CombineRequest"]
     Rq --> M["CombineModel"]
     M --> Rc["CombineRecipe"]
     Rc --> O["ops_for picks the operation"]
     O --> S["ProcessedScan"]

The example adds **Thin**, which appends the scans and keeps every n-th point.


Step 1: Write the operation
===========================

Subclass ``ProcessOps``. Check the input in ``validate`` and build the result in
``exec``. Return the new scan; do not store it.

.. code-block:: python
   :caption: src/tavi/library/data/algorithms/thin_ops.py

   """Append loaded scans, keeping only every n-th point."""

   from typing import Sequence

   from tavi.library.data.algorithms.append_ops import AppendOp
   from tavi.library.data.combine_recipe import CombineRecipe, ThinSettings, sources_in_order
   from tavi.library.data.process_op import ProcessOps
   from tavi.library.data.readonly_tavi_data import ReadOnlyTaviData
   from tavi.library.data.scan import UUID, ProcessedScan, ScanData
   from tavi.library.data.tavi_data import TaviData


   class ThinOps(ProcessOps):
       """Append several scans, then keep the first of every ``every`` points."""

       def __init__(
           self, tavi_data: TaviData | ReadOnlyTaviData, uuids: Sequence[UUID], columns: Sequence[str], every: int
       ) -> None:
           """Store the origins, the columns to carry over and how many points each kept one stands for."""
           super().__init__(tavi_data, uuids)
           self.columns = columns
           self.every = every
           self._append_op = AppendOp(tavi_data, uuids, columns)

       def validate(self) -> None:
           """Check the interval, then everything the append requires."""
           if self.every < 1:
               raise ValueError(f"Thin must keep every 1 or more points, got {self.every!r}.")
           self._append_op.validate()

       def exec(self) -> ProcessedScan:
           """Append the origins and drop the points in between."""
           self.validate()
           scan = self._append_op.exec()
           scan.data = ScanData(data={name: values[:: self.every] for name, values in scan.data.data.items()})
           scan.tavimeta.friendly_name = f"{scan.tavimeta.friendly_name}_thin{self.every}"
           scan.recipe = CombineRecipe(
               sources=sources_in_order(self.uuids), columns=list(self.columns), settings=ThinSettings(every=self.every)
           )
           return scan

Raise ``ValueError`` or ``KeyError`` for anything the user can fix.
``CombineModel`` shows those messages in the error dialog.

If your operation computes an uncertainty, put it in a column named
``ERROR_COLUMN``. If it weighs by a monitor, set ``tavimeta.normalization``.
``ToleranceRebinOps`` in ``algorithms/bin_by_tol.py`` does both.

At this point the operation already works from a script or a notebook.


Step 2: Describe it in the recipe
=================================

Add a member to ``RebinMode`` in ``src/tavi/library/data/enum/rebin_mode.py``:

.. code-block:: python

   THIN = "thin"

Then, in ``src/tavi/library/data/combine_recipe.py``, add its settings, include
them in ``CombineSettings``, and list the mode in ``CombineRecipe.dimension``:

.. code-block:: python

   class ThinSettings(ModeSettings):
       """Append the scans and keep the first of every ``every`` points."""

       mode: Literal[RebinMode.THIN] = Field(default=RebinMode.THIN, frozen=True)
       every: int = Field(ge=1)


   CombineSettings = Annotated[
       AppendSettings | ToleranceSettings | EqualStepSettings | HistogramSettings | ThinSettings,
       Field(discriminator="mode"),
   ]

The recipe is stored with the result so that it can be run again. Record what
was used, not what was typed: a value read off the data belongs here as the
number it became.


Step 3: Let the user ask for it
===============================

In ``src/tavi/library/data/combine_request.py``, add your settings to
``CombineRequestSettings``. When the request needs exactly what the recipe
records, use the same class, as here. When it also carries a normalization,
subclass it, as ``ToleranceRequest`` does.


Step 4: Run it
==============

Add a branch to ``ops_for`` in ``src/tavi/backend/model/combine_model.py``.
Thin takes no normalization, so its branch goes before the check that requires
one:

.. code-block:: python

   if isinstance(settings, ThinSettings):
       return ThinOps(tavi_data, uuids, columns, every=settings.every)

If the request needs something worked out before it becomes a recipe, extend
``CombineModel._recipe`` too. ``CombineModel`` already saves the result, lists
it in the tree and selects it.


Step 5: Add the tab
===================

In ``src/tavi/frontend/view/combine_view.py``:

- Build the field and tab in ``_build_rebin_box``.
- Add the mode to ``_REBIN_MODE_BY_TAB``, the field's name to
  ``_TAB_NUMBER_EDITS`` and a note to ``REBIN_NOTES``. The first two must be in
  the same order as the tabs.
- Add a method that reads the field.

.. code-block:: python

   self.rebin_every_edit = self._number_edit("2")
   self.rebin_tabs.addTab(self._field_page(("Keep every", self.rebin_every_edit)), "Thin")

.. code-block:: python

   def rebin_every(self) -> Optional[float]:
       """Return how many points each kept one stands for, or None if the field is blank."""
       return _number(self.rebin_every_edit)

Then add a branch to ``CombinePresenter._visible_tab_settings``:

.. code-block:: python

   if mode is RebinMode.THIN:
       return ThinSettings(every=view.rebin_every())

A value the settings refuse, such as 2.5 here, is reported to the user before
the model is called.


Checklist
=========

- Operation, with tests against small hand-made scans in ``tests/unit/data/``.
- ``RebinMode``, settings, ``CombineSettings``, ``dimension``.
- ``CombineRequestSettings`` and ``ops_for``.
- Tab, its three class-level entries, and the presenter branch.
- Tests in ``test_combine_model.py``, ``test_combine_presenter.py`` and
  ``test_combine_view.py``. The last one checks the list of tabs, so it fails
  until you add yours.
- :doc:`../design/process_data` updated.

A combination that produces a 2D map returns a ``HistogramData``; see
:doc:`../design/histogram`.
