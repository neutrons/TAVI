################
Combining Scans
################

The **Combine** tab merges several raw scans into one new scan. Use it to:

* add up repeated scans of the same thing, to improve counting statistics;
* put scans on a common grid of points, normalized to a monitor;
* lay scans end to end as one long scan;
* bin many scans into a 2D intensity map, for example energy against Q.

The source scans are never changed. Each result is a new entry under **Combined** in the project
view, which you can plot, inspect, fit and combine like any other scan, except that it can't be
combined again.


Combining repeated scans
========================

This example adds two identical energy scans, 22 and 23, both measured at :math:`q = 0.5` from 1 to
2 meV in 0.04 meV steps with 600 monitor units (``mcu``) per point.

#. In the project view, select the scans to combine.
#. Open the **Combine** tab and click **Add Scans**. The scans are listed under
   **Scans to Combine**.

   The list is yours to build up: select more scans in the project view and click **Add Scans**
   again to add them. To take scans out, select them in the list and click **Remove Scans**. The
   list stays as it is while you click around the project view.

#. Check the fields. **Y-Axis** and **X-Axis** are filled in from the selected scan's default
   axes:

   **Y-Axis**
      The counts column, usually ``detector``.
   **X-Axis**
      The column to bin along, here ``e``.
   **Normalization**
      The column to divide the counts by, usually the monitor ``mcu`` (the default).
   **Multiplication**
      A scale factor applied to the normalized counts. Setting it to the monitor preset, here
      600, gives counts per 600 monitor units, which reads like the counts of one point.

#. Choose how to rebin on the **Rebinning** tabs (see below). Here, **Equal Step** with a step of
   0.04, the scans' own step.

   .. figure:: ../images/user_guide/combine_staged.png
      :alt: The Combine tab with scans 22 and 23 listed and an equal-step rebin of 0.04
      :width: 60%

      Ready to combine scans 22 and 23.

#. Click **Combine**.

The combined scan appears under **Combined** and is selected and plotted straight away.

.. figure:: ../images/user_guide/combine_result.png
   :alt: The combined scan plotted, with the Combine tab still showing its settings
   :width: 100%

   The combined scan.

Its name joins the source scans' names with ``+`` and ends with the settings used, for example
``..._rebin0.04_normmcux600``. Right-click it and choose **Rename...** to give it a shorter name.


How the counts are combined
---------------------------

Within each bin, TAVI sums the counts and sums the normalization column across all points that
fall in the bin, from every source scan:

.. math::

   y = \text{Multiplication} \times \frac{\sum \text{counts}}{\sum \text{norm}}, \qquad
   \sigma_y = \text{Multiplication} \times \frac{\sqrt{\sum \text{counts}}}{\sum \text{norm}}

The result has the X-Axis, Y-Axis and Normalization columns, plus an ``error`` column holding
:math:`\sigma_y`. Any other column is averaged, weighted by the normalization.


Rebinning modes
===============

Only the tab that is showing is used when you click **Combine**.

**Equal Step**
   Bins of width **Step** along the X-Axis. Leave **Start** and **Stop** as *None* to cover all
   the data; the first and last bins are then centered on the lowest and highest points.
   Entering **Start** and **Stop** sets the outer edges of the first and last bins instead.

**Tolerance**
   Merges points whose X-Axis values are within **Tolerance** of each other. Use this when
   repeated scans were measured at nominally the same points, but the motor didn't land in
   exactly the same place each time.

**Histogram**
   Bins the scans into a 2D map. See `Making a 2D map`_.

A short note under the tabs summarizes how the visible tab lays out its bins.

**Combine** stays disabled while a number field holds something that isn't a number yet, such as
``1e``. Values that don't make sense, such as a step of 0 or a Stop below its Start, are reported
in an error dialog and nothing is combined.


Appending scans
===============

Click **Append** instead of **Combine** to lay the listed scans end to end, in list order, with
no rebinning. The X-Axis and Y-Axis columns are kept; **Normalization**, **Multiplication** and
the rebinning tabs are ignored.


Making a 2D map
===============

The **Histogram** tab bins many scans over two axes. Here, energy scans at three values of Q
(scans 22–25 and 38) are binned into a map of energy against Q.

#. Select the scans, then **Add Scans**. (Remove any scans already listed first.)
#. Set **X-Axis** and **Y-Axis** to the map's two axes, here ``q`` and ``e``.
#. Open the **Histogram** tab and set **Z-Axis** to the counts column, here ``detector``.
#. Set **Normalization** and **Multiplication** as for a 1D combination.
#. Optionally set **Start**, **Stop** and **Step** for each axis. Leave **Step** as *None* to give
   each measured position its own bin.

   .. figure:: ../images/user_guide/combine_histogram_tab.png
      :alt: The Histogram tab with q and e as axes and detector as Z-Axis
      :width: 60%

      Settings for an energy against Q map.

#. Click **Combine**. The map appears under **Combined** and is drawn in the plotter as a color
   map.

   .. figure:: ../images/user_guide/combine_histogram_map.png
      :alt: A color map of normalized detector counts against q and e
      :width: 60%

      The resulting map. White areas had no data.

The Data File tab lists the map one row per bin.


What a combined scan remembers
==============================

Select a combined scan and open the **Data File** tab. Its **Combine Request** metadata tab
records exactly how it was made: the source scans, the axes, the rebinning mode and its
settings, and the normalization. That is everything needed to make it again.

.. figure:: ../images/user_guide/combine_data_file.png
   :alt: The Data File tab of a combined scan, showing its columns and Combine Request metadata
   :width: 60%

   A combined scan's data and its Combine Request.

If a source scan is removed from the project, it is also taken out of the **Scans to Combine**
list.
