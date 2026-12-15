############
Loading Data
############

TAVI reads ORNL SPICE scan files (``.dat``) from HFIR's triple-axis instruments. You load a whole
folder at a time.


Load an experiment folder
=========================

#. Open the **File** menu and choose **Load Experiment Folder**.

   .. figure:: ../images/user_guide/file_menu.png
      :alt: The File menu open over an empty TAVI window
      :width: 100%

      The File menu.

#. In the folder dialog, go to your experiment folder and select the folder that **directly
   contains the scan files**. For a SPICE experiment, that is the ``Datafiles`` folder inside
   the experiment folder, not the experiment folder itself.

   .. figure:: ../images/user_guide/load_folder_dialog.png
      :alt: The folder dialog with the Datafiles folder selected
      :width: 80%

      Choosing ``Datafiles`` inside an experiment folder.

#. Click **Choose**. TAVI reads every file in the folder and lists each scan in the project view
   under **Raw**, grouped by proposal (here ``IPTS-32293``).

   .. figure:: ../images/user_guide/tree_loaded.png
      :alt: The project view listing the loaded scans under Raw / IPTS-32293
      :width: 50%

      Loaded scans in the project view.

The dialog opens in the folder you loaded last time, so reloading the same experiment is quick.

.. tip::

   You can load several folders, one after another, into the same session. Scans from each are
   added alongside the ones already loaded.


Reloading during an experiment
==============================

Loading a folder again only adds what is new:

* A scan whose file hasn't changed since the last load is skipped, so you never get duplicates.
* A file that has changed since the last load, such as a scan that was still running, comes
  in as a new entry next to the old one.

Reload the folder whenever new scans have been written.


If the folder doesn't load
==========================

The folder must contain only files TAVI can read. If it finds one it can't, for example the
experiment folder's ``expconf.ini`` or a hidden system file, it stops, loads nothing from that
folder, and shows an error dialog. Choose the folder that holds only the scan files and try
again.

If a filter is applied (see :doc:`filter`), new scans that don't pass it are loaded but not
listed. They appear when you clear the filter.


Other File menu items
=====================

**Exit** closes TAVI. **New Project**, **Load Project**, **Recent Projects**, **Load Data File(s)**
and **Save Project** are not available yet.
