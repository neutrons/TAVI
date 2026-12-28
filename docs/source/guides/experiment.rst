.. _experiment:

++++++++++
Experiment
++++++++++

``Experiment`` is the data-access layer that sits between a loader (for example
:ref:`ORNLSpiceLoader <ornl_spice_loader>`) and the analysis classes. It loads
scans from disk, looks them up by scan number, and derives per-scan quantities
such as peak centers, ``(h, k, l)``, and momentum transfer.


Overview
========

Source module:

.. code-block:: text

   tavi.library.experiment.experiment

Primary class:

.. autoclass:: tavi.library.experiment.experiment.Experiment
   :members:
   :undoc-members:


Incident and Final Energy
=========================

An ``Experiment`` has no fixed-energy setting. The energies of a ``DataPoint`` are read
from the scan's own columns; see ``get_data_point_closest_to_center`` in
:ref:`ornl_spice_loader`.


Method Notes
============

``load_file`` / ``load_folder``
-------------------------------

* Ingest a single scan file or every scan in a directory into the experiment.

``get_closest_to_center_data_point``
------------------------------------

* Fits the scan and returns a ``list[DataPoint]`` -- for each fitted peak centre, the
  *measured* data point nearest it. Inelastic scans may yield more than one.
* These are measured points rather than the fitted centres themselves, so the motor
  angles are real ones the goniometer can turn into a rotation matrix. Used by
  :ref:`TAS.resolution_bar <triple_axis>`.
* Takes a ``FitPackage`` and a ``model_dict`` (see :ref:`fit_package`).

``get_hkl`` / ``get_delta_q`` / ``get_two_theta`` / ``get_psi``
---------------------------------------------------------------

* Derive reciprocal-space and angular quantities for a located scan.
* ``get_delta_q`` also supplies the abscissa used by the
  :ref:`scan browser <scan_browser>` whenever a resolution bar is drawn against
  an angular motor. Its optional ``origin`` measures the scan from another
  scan's zero instead of its own middle sample, so a background can be
  overplotted on the same axis; see :doc:`ornl_spice_loader` for the units that
  origin carries.

``create_sample``
-----------------

* Builds a ``Sample`` (oriented lattice + UB) from a UB configuration file.


Minimal Example
===============

.. code-block:: python

   from tavi.library.experiment.experiment import Experiment
   from tavi.library.fit.fit import FitPackage, ModelName

   experiment = Experiment()
   experiment.load_folder("/path/to/exp1091/Datafiles")

   # The measured point nearest each fitted peak; flatten across scans into a single list.
   scan_list = [531, 532, 533]
   peaks = [
       dp
       for i in scan_list
       for dp in experiment.get_closest_to_center_data_point(
           {"scan_num": i}, FitPackage.lmfit, [(ModelName.Gaussian, dict(guess=True))]
       )
   ]
   print(peaks[0].hkl, peaks[0].ei, peaks[0].ef)
