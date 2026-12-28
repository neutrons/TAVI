.. _gui:

Graphical user interface
########################

The TAVI application window is built by ``TaviView.build_ui`` from six
independently-owned sub-views arranged in a horizontal splitter. The Group Fit window
opens separately.

.. image:: images/tavi_gui.png
   :alt: The TAVI application window
   :width: 600

Layout
------

**Left panel**
   The :doc:`project tree <design/frontend/project_view>` (``ProjectView``) over a
   filter panel (``FilterView``). The tree holds four fixed roots — ``Raw``,
   ``Combined``, ``Fits`` and ``Plots`` — under which loaded scans and saved plots
   appear.

**Center panel**
   A tab widget whose only tab today is **1D Plotter** (``Plot1DView``): the
   matplotlib canvas plus the axis, preset (normalization) and title controls, and
   the **Add Plot** button that saves the currently rendered plot into the project.

**Right panel**
   Three tabs:

   * **Data File** (:doc:`DataFileView <design/frontend/data_file_view>`): the focused
     scan's column table, a variable checklist that shows/hides columns, and a tabbed
     metadata panel.
   * **1D Fitting** (``FittingView``): the background and peak parameters, with
     **Single Fit**, **Group Fit**, **Undo Fit** and **Redo Fit** buttons.
     See :doc:`design/frontend/fit_data_model`.
   * **Combine** (``CombineView``): joins raw scans, with or without rebinning, into one
     scan or a 2D histogram. See :doc:`design/process_data`.

**Group Fit window**
   A separate window that fits several scans together. It opens when scans are added
   to it. See :doc:`design/frontend/group_fit_flow`.

**Menu bar**
   A single **File** menu (``FileMenu``) with New Project, Load Project, Recent
   Projects, Load Experiment Folder, Load Data File(s), Save Project and Exit.
   Only *Load Experiment Folder* and *Exit* are wired to the backend today; the
   remaining actions are placeholders.

.. warning::

   Projects cannot be saved yet. Closing TAVI discards everything loaded or created in
   the session, without asking first.

Typical workflow
----------------

#. **File → Load Experiment Folder** and pick a folder of SPICE ``.dat`` files.
   Each file is classified, loaded, and appended under the ``Raw`` tree root.
   Subfolders are not searched, and files over 1 MB are skipped without a message.
   If any other file in the folder is not recognized or cannot be read, an error is
   shown and nothing from that folder is loaded.
#. Optionally narrow the ``Raw`` list with the filter panel.
#. Select a scan in the tree. The Data File panel shows its columns and metadata,
   and the 1D Plotter renders it using the scan's default x/y axes.
#. Adjust the axis or preset (normalization) fields to re-plot.
#. To fit the scan, set the background and peaks in the **1D Fitting** tab and press
   **Single Fit**. The fit is saved under ``Fits``. To fit several scans together,
   select them, right-click and choose **Add to Group Fit**.
#. To combine scans, select them, press **Add Scans** in the **Combine** tab, then press
   **Append** to join them as they are or **Combine** to rebin them. The result is saved
   under ``Combined``.
#. Click **Add Plot** to persist the current plot as its own entry under the
   ``Plots`` tree root. It can be re-selected later to render again.
#. Right-click one or more tree entries and choose **Remove Item** to delete them.

Errors
------

Backend failures never reach the GUI as raw exceptions. They are wrapped as
``TaviError`` subtypes, published as an ``ReportErrorEvent``, and routed by the
``RecoveryService`` to a registered handler. The frontend handler
(``ErrorPresenter``) logs the error and shows a critical ``TaviMessageBox``
pop-up. See :doc:`design/recovery_service` for the full mechanism.
