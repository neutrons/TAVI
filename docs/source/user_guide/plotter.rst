###############
The 1D Plotter
###############

The **1D Plotter**, in the center of the window, draws whatever is selected in the project view.
Counts are drawn with error bars of :math:`\sqrt{\text{counts}}`, carried through any
normalization.

.. figure:: ../images/user_guide/plotter_single.png
   :alt: The 1D Plotter showing one s2 scan of a Bragg peak
   :width: 60%

   One scan, drawn against its default axes.

A scan is first drawn against the axes the instrument recorded as its defaults: here ``detector``
against ``s2``. Change any field below and the plot redraws once you press **Return** or click
elsewhere.


Controls
========

**Y-Axis** / **X-Axis**
   The columns to plot. Pick one from the list, or type a name. A name ending in ``*`` plots
   every column it starts with, so ``detector*`` plots a whole detector bank, one curve per
   channel.

**Preset Type**
   ``none`` plots raw counts. ``normalize`` divides by the **Preset Channel**.

**Preset Channel**
   The column to normalize by, usually a monitor (``mcu``, ``monitor``) or ``time``.

**Preset Value**
   The amount of the preset channel to normalize to. The plotted value is
   :math:`\text{y} \times \text{Preset Value} / \text{Preset Channel}`. For example, ``mcu``
   with a value of ``1`` gives counts per monitor unit; a value of ``60`` gives counts per 60
   monitor units.

**Set Title**
   What each curve is called in the legend. Type a metadata key (for example ``scan``,
   ``scan_title`` or ``samplename``) to label each scan by its own value of that entry, or any
   other text to use that text as the label. Leave it blank to label curves by scan name.

**Current Plot** and **Apply All**
   Decide which plotted scans your changes apply to. See below.

**Add Plot**
   Saves the current plot under **Plots** in the project view. See `Saving a plot`_.

**Hide Label**
   Hides the legend, which can cover the data when many scans are plotted.

**Overplot**
   Not available yet.

Below the canvas, the toolbar provides the usual plot tools: **Home** (reset the view),
**Back**/**Forward** through previous views, **Pan**, **Zoom** to a rectangle, **Configure
subplots**, **Edit axis and curve styles**, and **Save** the figure as an image.


Plotting several scans
======================

Select several scans in the project view and they are overplotted, each in its own color, and
listed in the **Current Plot** dropdown.

.. figure:: ../images/user_guide/plotter_multi.png
   :alt: Eight scans of the same Bragg peak overplotted, the peak shrinking with temperature
   :width: 60%

   Eight scans of the (1 0 1) peak, taken from 1.5 K to 5 K, overplotted.

With **Apply All** checked (the default), every change you make applies to all the plotted
scans. Here every scan is normalized to counts per monitor unit, and labelled by its scan number
with Set Title ``scan``:

.. figure:: ../images/user_guide/plotter_normalized.png
   :alt: The same eight scans normalized by mcu and labelled by scan number
   :width: 60%

   Normalized by ``mcu`` with Preset Value ``1``, labelled by scan number.

To change one scan alone, uncheck **Apply All**, then pick that scan in the **Current Plot**
dropdown. Your changes now apply only to it; the other scans keep their settings.

.. figure:: ../images/user_guide/plotter_current_plot.png
   :alt: Apply All unchecked, with one scan picked in the Current Plot dropdown
   :width: 60%

   Apply All unchecked: changes go to the scan picked in Current Plot.

The scan picked in **Current Plot** (or, with Apply All checked, the first scan you selected) is
the one the Data File and 1D Fitting tabs show.

Pan and zoom are kept while you change fields or refit, so you can stay zoomed in on a peak.
Click **Home** on the toolbar to go back to the full view.


Saving a plot
=============

Click **Add Plot** to save everything on the canvas, including any fit curves, as a new entry
under **Plots**. Select it later to draw it again exactly as it was.

.. figure:: ../images/user_guide/tree_with_plot.png
   :alt: The project view with a saved plot under Plots
   :width: 50%

   A saved plot under **Plots**.

A saved plot is named after the scans in it. Right-click it and choose **Rename...** to give it
a shorter name. Clicking **Add Plot** again makes another, separate entry; it never overwrites an
earlier one.


Other things the plotter shows
==============================

* **A 2D map** made in the Combine tab is drawn as a color map with a color bar. See
  :doc:`combine`.
* **A group fit summary** under **Fits** is drawn as the fitted parameter against the
  averaged column, with error bars on both. See :doc:`group_fit`.

Each of these takes the whole canvas: scans selected with them are not drawn.
