.. _user_guide:

##########
User Guide
##########

TAVI (**T**\ riple-**A**\ xis Data **Vi**\ sualization Toolkit) is a desktop application for
looking at, reducing and fitting data from triple-axis neutron spectrometers. You point it at an
experiment's data folder, and it lists every scan. From there you can:

* plot any column of a scan against any other, overplot scans, and normalize them;
* read every scan's column data and metadata;
* narrow a long list of scans with filters;
* combine repeated scans into one, rebinned and normalized, or bin many scans into a 2D map;
* fit a whole temperature or field sweep at once, then plot a fitted parameter against
  temperature or field.

This guide walks through each of these with screenshots. The examples use HFIR CG-4C experiment
416, which includes repeated scans of a magnetic Bragg peak taken while cooling.

.. note::

   TAVI is under active development. Some menu items and buttons are visible but not yet
   functional; each page says which.


The main window
===============

.. figure:: ../images/user_guide/main_window_annotated.png
   :alt: The TAVI main window with its five areas numbered
   :width: 100%

   The TAVI main window, with one scan selected.

The window has five areas. You can drag the dividers between the three columns to resize them.

#. **Menu bar.** The **File** menu loads data and exits TAVI. See :doc:`loading_data`.
#. **Project view.** A tree of everything in the project: raw scans, combined scans, fits and
   saved plots. Selecting something here shows it in the plotter and the Data File tab. See
   :doc:`project_view`.
#. **Filter panel.** Hides raw scans that don't match the criteria you set. See :doc:`filter`.
#. **1D Plotter.** Draws the selected scans, with controls for the axes, normalization and
   legend. See :doc:`plotter`.
#. **Tool tabs.** Three tabs that act on the selected scans:

   * **Data File** shows the column data and metadata of the selected scan. See
     :doc:`data_file`.
   * **1D Fitting** fits a peak model to the plotted scan, and sends scans to a group fit. See
     :doc:`group_fit`.
   * **Combine** merges several scans into one, or bins them into a 2D map. See
     :doc:`combine`.


A typical session
=================

#. **File → Load Experiment Folder**, and choose the folder that holds the scan files.
#. Click scans in the project view to look at them in the plotter and the Data File tab.
#. Use a filter to list only the scans you care about.
#. Combine repeated scans in the Combine tab.
#. Send a temperature or field sweep to the Group Fit window, fit it, and summarize a fitted
   parameter against temperature or field.
#. Click **Add Plot** to keep any plot you want to come back to.

.. note::

   Saving and reopening projects is not available yet. Everything you load or create lasts until
   you close TAVI. The ``*`` before each name in the project view marks items not yet saved to a
   project file.


When something goes wrong
=========================

If TAVI can't do what you asked, for example because a column name is misspelled or a file
can't be read, it shows an error dialog explaining why and leaves your data as it was.


.. toctree::
   :maxdepth: 1
   :caption: Contents

   loading_data
   project_view
   plotter
   data_file
   filter
   combine
   group_fit
