###########
Group Fit
###########

A **group fit** fits the same model to a whole series of scans in one go: typically the same peak
measured at a series of temperatures or fields. You then plot a fitted parameter, such as the
peak's integrated intensity, against the temperature or field.

This page follows one example from start to finish: the (1 0 1) magnetic Bragg peak of
experiment 416, measured in scans 42–49 at temperatures from 1.5 K to 5 K. The peak fades as
the sample warms, and the group fit turns that into an order-parameter curve.


Sending scans to the Group Fit window
=====================================

In the project view, select the scans (or a folder containing them), right-click, and choose
**Add to Group Fit**. The **Group Fit** window opens with the scans listed in tree order.

.. figure:: ../images/user_guide/tree_add_to_group_fit.png
   :alt: Scans 42 to 49 selected, with Add to Group Fit in the right-click menu
   :width: 50%

   Adding scans 42–49 to a group fit.

You can also send scans from the **1D Fitting** tab: plot the scans you want, then click its
**Group Fit** button. Everything plotted (or, with **Apply All** unchecked, the scan picked in
**Current Plot**) is added, in the order you selected it.

Adding more scans later appends them to the list. A scan that is already in the group keeps its
place and settings.


The Group Fit window
====================

.. figure:: ../images/user_guide/group_fit_setup.png
   :alt: The Group Fit window with the first scan selected and its fit model set up
   :width: 100%

   The Group Fit window, with the model set up on the first scan.

The window has three parts:

**Scans** (left)
   The scans in the group. Click one to edit its fit model in the panel on the right. **Remove
   Scan** takes the selected scans out of the group.

**Plot** (middle)
   Above the plot, **Fit y** and **vs x** name the columns every scan is fitted with, for example
   ``detector`` against ``s2``. Leave **vs x** blank to use each scan's own default axis.
   **Set Title** labels the legend, as in the plotter: ``scan`` labels each curve by scan number.
   The plot fills in once you have run the fit.

**Fitting panel** (right)
   The fit model of the scan you clicked, whose name is on the panel's tab. See below.


Setting up the fit model
========================

Click the **first** scan in the list and set up the model there. The first scan's model is the
group's model: each change you make to it is copied to every other scan, unless you have already
changed that field on the other scan.

**Fitting Range**
   The part of the scan to fit, along x. Leave **min** and **max** blank to fit the whole scan.

**Background**
   ``Linear`` (:math:`y = kx + x_0`) or ``None``.

**Fit to** *n* **peaks**
   How many peaks to fit. Each peak gets a box of its own.

**Peak shape**
   ``Gaussian``, ``Lorentzian``, ``Cosine``, or ``Custom``. With ``Custom``, type your own
   formula in **Expression**. The **Expression** line shows the formula being fitted.

**Suggest Params.**
   Guesses starting values from the data of the scan on screen. There is one button for the
   background and one for each peak.

Each parameter row has these columns:

=================  ============================================================================
Column             Meaning
=================  ============================================================================
value              The starting value. After a fit, the fitted value. Leave it blank to have
                   TAVI guess it from the data.
std                The fitted value's uncertainty (one standard deviation), filled in by the fit.
fix                Hold the parameter at **value** instead of fitting it.
min, max           Bounds on the parameter.
constraint         **Apply min and max.** Bounds are ignored unless this box is checked.
=================  ============================================================================

For a peak, the parameters are its integrated intensity (**Int. Inten.**), **Center** and
**FWHM**. A ``Cosine`` peak has an amplitude, frequency, phase and offset instead.

For the example:

#. Set **Fit y** to ``detector``, **vs x** to ``s2``, and **Set Title** to ``scan``.
#. Click the first scan, ``scan0042``.
#. Leave **Background** at ``Linear`` and click its **Suggest Params.**
#. Leave one ``Gaussian`` peak and click its **Suggest Params.**
#. Constrain the peak so it stays physical as it fades into the background:

   * **Int. Inten.**: min ``0``, check **constraint**, so the intensity can't go negative.
   * **Center**: min ``68.5``, max ``70.5``, check **constraint**, so the peak can't wander
     off.
   * **FWHM**: check **fix**. The width of a Bragg peak is set by the instrument resolution and
     doesn't change with temperature. Fixing it keeps the weak, high-temperature scans stable.

To give one scan different settings, for example a narrower fitting range, click that scan and
change the field. The change applies to that scan only.


Running the fit
===============

Click **Group Fit**, below the fitting panel. TAVI fits every scan in list order. Each scan
after the first starts from the previous scan's fitted values, which lets the fit follow a
peak that drifts or fades across the series. Fixed values and bounds still apply to every scan.

When the fit finishes, select scans in the list to compare them. **Ctrl**-click (**Cmd**-click
on macOS) or **Shift**-click to select several. Each selected scan is drawn with its fit, in its
own color. The fitting panel shows the fitted values, uncertainties and reduced χ² of the scan
you clicked last.

.. figure:: ../images/user_guide/group_fit_result.png
   :alt: All eight scans overplotted with their fitted curves, the peak shrinking with temperature
   :width: 100%

   All eight scans and their fits. The panel shows the fitted values for scan 42.

* **Plot Separately** draws the background and each peak as separate curves, as well as the
  total.
* **Hide Label**, beside the plot's toolbar, hides the legend.
* Selecting scans only redraws the plot. It never refits. To refit after changing a setting,
  click **Group Fit** again.

If some scans can't be fitted, for example because a column is missing or the fitting range
holds no data, they are left out. One error dialog lists every problem.

.. note::

   The fit results themselves are not saved in the project. To keep a result, generate a summary
   as described below.


Summarizing the results
=======================

Above the **Group Fit** button, the row **Summarize fit results:** *parameter* **vs** *column*
**Generate** plots one fitted parameter against a column's average in each scan.

#. Pick the fitted parameter from the dropdown: for example ``peak1 Int. Inten.``,
   ``peak1 center``, ``peak1 FWHM``, ``bg slope``, ``bg constant`` or ``reduced χ²``.
#. Type the column to plot it against, for example ``temp``.
#. Click **Generate**.

.. figure:: ../images/user_guide/group_fit_summary_row.png
   :alt: The Summarize row set to peak1 Int. Inten. vs temp
   :width: 100%

   Summarizing the integrated intensity against temperature.

The summary is saved under **Fits** in the project view, named after what it plots, here
``peak1 Int. Inten. vs temp``. Select it to draw it in the plotter. Each point is one scan: the
fitted parameter with its uncertainty, against the column's average over the scan, with its
standard deviation as the horizontal error bar.

.. figure:: ../images/user_guide/group_fit_summary_plot.png
   :alt: The integrated intensity plotted against temperature, falling to zero near 4.5 K
   :width: 100%

   The order parameter: the (1 0 1) intensity falls to zero between 4 and 4.5 K.

The **Data File** tab lists the summary's points, one row per scan, ready to copy into a
spreadsheet. Select several summaries to overlay them. Right-click a summary and choose
**Rename...** to rename it.


Changing the group
==================

* **Add scans** at any time with **Add to Group Fit**, then click **Group Fit** again.
* **Remove scans** with **Remove Scan**. A scan removed from the project leaves the group too.
* The window keeps its scans and settings while TAVI is open. If you close it, choose **Add to
  Group Fit** on any of its scans to bring it back as you left it.
