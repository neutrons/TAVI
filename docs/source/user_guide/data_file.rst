##################
The Data File Tab
##################

The **Data File** tab, on the right, shows everything recorded in the selected scan: its column
data at the top and its metadata below. The tab's title names the scan it is showing. When
several scans are plotted, it shows the lead one (see :doc:`plotter`).

.. figure:: ../images/user_guide/data_file.png
   :alt: The Data File tab showing a scan's column table, variable list and metadata
   :width: 60%

   The Data File tab for scan 43.


Column data
===========

The table on the left has one row per measured point and one column per recorded quantity:
motor positions, counts, monitors, temperatures and so on. It is read-only.

To copy values, select cells (click and drag, or click a column header to select the whole
column) and press **Ctrl+C** (**Cmd+C** on macOS), or right-click and choose **Copy**. The cells
are copied as tab-separated text, in the order shown on screen, ready to paste into a
spreadsheet. Hidden columns are left out.


Choosing which columns to show
==============================

The **Variables** list beside the table names every column. Uncheck a column to hide it from the
table, and check it again to bring it back. The checkbox in the list's header checks or unchecks
them all at once.

.. figure:: ../images/user_guide/data_file_hidden_columns.png
   :alt: Several variables unchecked, and the matching columns hidden from the table
   :width: 60%

   Unchecked variables are hidden from the table.

To reorder the table's columns, drag a variable by its row number (the gray cell on its left) to
a new position in the list. The table's columns follow.

These choices only change what the table shows, never the scan itself.


Metadata
========

Below the table, the scan's metadata is listed as name and value pairs, one tab per group. What
you see depends on what is selected:

**A raw scan**
   The **ORNL Metadata** tab lists the scan file's header: scan number, date, proposal, the
   scan command, sample, lattice constants, UB matrix, preset and more.

**A combined scan**
   The **Combine Request** tab records how it was made: the source scans, the axes, the rebin
   mode and its settings, and the normalization. See :doc:`combine`.

**A group fit summary**
   The **Fit Summary** tab names the fitted parameter, the averaged column and the number of
   points. See :doc:`group_fit`.

The metadata names listed here are the keys you can use in **Set Title** (see :doc:`plotter`) and
in filters (see :doc:`filter`).

.. note::

   The **Restore Metadata From File** and **Save Modified Metadata To File** buttons are not
   available yet.
