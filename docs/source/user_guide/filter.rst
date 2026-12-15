##################
Filtering Scans
##################

An experiment can produce hundreds of scans. A **filter** narrows the project view to the raw
scans you care about, for example every scan with "cooling" in its title, or every scan that
reached 3 K. Scans a filter hides are not removed: clear the filter and they come back.

Filters only apply to raw scans. Combined scans, fits and plots are always listed.


The filter panel
================

The filter panel sits below the project view.

.. figure:: ../images/user_guide/filter_default.png
   :alt: The filter panel with the read-only Sample filter selected
   :width: 50%

   The filter panel when TAVI starts.

**Current Filter**
   The filter in effect. *Default Applied*, grayed out, means no filter is applied and every
   scan is listed.

**Filters** dropdown, **New** and **Del**
   Pick a filter to view or edit, make a new one, or delete the one picked. The dropdown's text
   is the filter's name: type over it to rename the filter.

Criteria
   Each row is one test a scan must pass. Below them, **ALL** or **ANY** says whether a scan
   must pass every row or just one.

**Save & Apply Filter** and **Clear Filter**
   Apply the filter shown, or go back to listing every scan.

TAVI starts with a read-only example filter, **Sample**, which passes every scan
(``scan >= 0``). Click **New** to make a filter of your own.


Writing a criterion
===================

Each criterion row has four fields and a delete button:

#. **Scope**: what part of the scan to test.

   ``metadata``
      An entry in the scan's header, such as ``scan_title``, ``samplename`` or ``scan``. These
      are the names listed in the Data File tab's metadata (see :doc:`data_file`).
   ``col full``
      A data column, such as ``temp`` or ``h``. *Every* point in the column must pass.
   ``col part``
      A data column. *At least one* point in the column must pass.

#. **Key**: the metadata entry or column name. Start typing to see names from the loaded scans.

#. **Operator**: how to compare.

   ===================  ==========================================================
   Operator             Passes when the scan's value...
   ===================  ==========================================================
   ``is``               equals the text you typed (ignoring case)
   ``is not``           does not equal it
   ``has``              contains the text you typed (ignoring case)
   ``has not``          does not contain it
   ``=`` ``!=``         equals, or does not equal, the number you typed
   ``>`` ``<``          is greater than, or less than, the number
   ``>=`` ``<=``        is at least, or at most, the number
   ===================  ==========================================================

   Data columns hold numbers, so the column scopes only accept the number operators.

#. **Value**: the text or number to compare against.

Click **+** to add another criterion, and the trash button at the end of a row to delete it.

A scan that doesn't have the key at all never passes. For example, ``is not`` won't list scans
from an instrument that doesn't record that entry.


Example: scans taken while cooling, above 3 K
=============================================

#. Click **New**. A new filter called ``Filter1*`` appears, with one empty criterion. The ``*``
   means it hasn't been saved yet.
#. Set the first criterion to ``metadata`` · ``scan_title`` · ``has`` · ``cooling``.
#. Click **+** and set the second to ``col part`` · ``temp`` · ``>=`` · ``3``.
#. Leave **ALL** selected, so a scan must pass both.

   .. figure:: ../images/user_guide/filter_edit.png
      :alt: A new filter with two criteria, scan_title has cooling and temp >= 3
      :width: 50%

      The filter before it is applied.

#. Click **Save & Apply Filter**. The filter is saved in the project, **Current Filter** shows
   its name, and the project view lists only the scans that pass.

   .. figure:: ../images/user_guide/filter_applied.png
      :alt: The project view listing only the scans that pass the filter
      :width: 50%

      Only the matching raw scans are listed. Combined scans, fits and plots are unaffected.

If a criterion is incomplete, for example a blank key, nothing is applied and the problem is
shown in red above the buttons.


Working with filters
====================

* **Only one filter is applied at a time.** Applying another replaces it.
* **To edit a saved filter**, pick it in the dropdown, change its criteria, and click **Save &
  Apply Filter** again.
* **Clear Filter** lists every scan again. The filter stays saved, ready to apply later.
* **Del** deletes the picked filter, after asking you to confirm. The **Sample** filter can't be
  deleted or changed.
* **Selections.** If the filter hides a scan you had selected, the selection is cleared.
* **Loading while filtered.** New scans that don't pass the applied filter are loaded but not
  listed until you clear the filter.
