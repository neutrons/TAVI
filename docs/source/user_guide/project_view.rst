####################
The Project View
####################

The project view, at the top left, lists everything in the project in four folders:

**Raw**
   Scans loaded from files, grouped by proposal.
**Combined**
   Scans made in the Combine tab, including 2D maps. See :doc:`combine`.
**Fits**
   Group fit summaries: a fitted parameter against temperature, field or another column. See
   :doc:`group_fit`.
**Plots**
   Plots you saved with **Add Plot** in the plotter. See :doc:`plotter`.

Click the arrow beside a folder to expand or collapse it.


Selecting items
===============

Click an item to select it. TAVI immediately:

* draws it in the **1D Plotter**;
* shows its column data and metadata in the **Data File** tab;
* offers its columns in the plotter's axis fields (and, for a raw scan, the Combine tab's).

You can also move through the list with the **Up** and **Down** arrow keys; each scan you land on
is shown in turn. This is a quick way to browse a long run of scans.

To select several items, **Ctrl**-click (**Cmd**-click on macOS) each one, or click the first and
**Shift**-click the last. Every selected scan is overplotted in the plotter.

.. figure:: ../images/user_guide/tree_multiselect.png
   :alt: Four consecutive scans selected in the project view
   :width: 50%

   Four scans selected together.

.. note::

   **Selection order matters.** The first item you select *leads*: the plotter's axis fields,
   the Data File tab and the 1D Fitting tab all show the lead scan. To change the lead, click
   the scan you want first, then add the others.

You can mix item types in one selection. For example, select a saved plot together with a raw
scan to compare them.


The right-click menu
====================

Right-click an item, or a selection, to see what you can do with it. The menu only lists the
actions that apply.

.. figure:: ../images/user_guide/tree_context_menu.png
   :alt: The right-click menu over four selected scans, offering Remove Item and Add to Group Fit
   :width: 50%

   Right-clicking a selection of raw scans.

**Rename...**
   Gives a combined scan, plot or fit a name of your choosing. This is offered when exactly one
   such item is selected. Raw scans keep the names of the files they came from and can't be
   renamed.

**Remove Item**
   Removes the selected items from the project. Removing a folder removes everything in it. The
   files on disk are not touched: load the folder again to bring a raw scan back.

**Add to Group Fit**
   Sends the selected raw or combined scans to the Group Fit window, in the order they appear
   in the tree. Selecting a folder sends every scan in it. See :doc:`group_fit`.

If you right-click an item that isn't part of the current selection, the action applies to that
item alone.
