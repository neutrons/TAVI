.. _how_to_new_peak_shape:

====================
Add a peak shape
====================

How much work this is depends on the shape's parameters:

- **Amplitude, center and width.** A few table entries, shown below.
- **Anything else.** The shape needs its own rows in the panel, its own result
  and its own event. See :ref:`how_to_other_parameters`.

The example adds a pseudo-Voigt, which lmfit already provides.


A shape with amplitude, center and width
========================================

**1. Library.** In ``src/tavi/library/fit/fit.py``, add the shape to
``ModelName`` and build it in ``Fit._build_model``:

.. code-block:: python

   PseudoVoigt = "PseudoVoigt"

.. code-block:: python

   case ModelName.PseudoVoigt:
       return lmfit.models.PseudoVoigtModel(prefix=prefix)

The lmfit model must have parameters named ``amplitude``, ``center`` and
``sigma``, report an ``fwhm``, and implement ``guess``. The Suggest Params.
button and blank fields both rely on ``guess``.

This is enough to use the shape from a script, or in a group fit run from code.

**2. Model.** In ``src/tavi/backend/model/fit_model.py``, add the panel's name
for the shape and the factor that turns the panel's FWHM into ``sigma``:

.. code-block:: python

   _FWHM_TO_SIGMA = {
       # ... the existing shapes ...
       ModelName.PseudoVoigt: 0.5,
   }

   _PEAK_SHAPES = {
       # ... the existing shapes ...
       "Pseudo-Voigt": ModelName.PseudoVoigt,
   }

**3. View.** In ``src/tavi/frontend/view/fitting_view.py``, add the same name to
the ``peak_shape_combo`` items. Add its formula to ``PEAK_EXPRESSIONS`` if you
want one shown.

The text in the combo box must equal the key in ``_PEAK_SHAPES``. Otherwise the
user sees "Peak shape '...' is not supported yet."

.. note::

   A parameter the panel has no row for, such as the pseudo-Voigt's
   ``fraction``, starts at lmfit's default, varies in the fit and is not
   reported.

**4. Test.** Fit data whose answer you know:

.. code-block:: python
   :caption: tests/unit/library/fit/test_pseudo_voigt.py

   """Tests for the pseudo-Voigt peak shape."""

   import lmfit
   import numpy as np
   import pytest

   from tavi.library.fit import Fit, ModelName


   def test_recovers_a_known_pseudo_voigt():
       x = np.linspace(-5, 5, 201)
       y = lmfit.models.PseudoVoigtModel().eval(x=x, amplitude=10.0, center=0.5, sigma=0.8, fraction=0.3)

       result = Fit().fit(x, y, [(ModelName.PseudoVoigt, {"guess": True})])

       assert result.peak["center"] == pytest.approx(0.5, abs=1e-3)
       assert result.peak["fwhm"] == pytest.approx(1.6, abs=1e-2)

Add a case to ``tests/unit/backend/model/test_fit_model.py`` as well, so that
the panel's name for the shape is covered. ``test_fitting_view.py`` checks the
list of shapes offered, so update it too. Two tests in ``test_fit_model.py`` use
"Pseudo-Voigt" as their example of an unsupported shape. If you add this very
shape, give them another name.


A function lmfit does not have
==============================

Subclass ``lmfit.Model`` in ``src/tavi/library/fit/``, giving it a ``guess``.
``CosineModel`` in ``cosine.py`` is a complete example. Bound parameters that
can trade off against each other, and estimate from the data any that the fit
cannot find from a poor start.


.. _how_to_other_parameters:

A shape with other parameters
=============================

The Cosine is the one existing case. Follow each place it appears:

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - File
     - What the Cosine adds
   * - ``library/fit/fit.py``
     - A branch in ``Fit.fit`` for its starting values
   * - ``library/fit/group_fit.py``
     - The natural size of each parameter, in ``_seed_scales``
   * - ``library/data/fit_entry.py``
     - ``CosineField`` for the values typed, and optional fields on
       ``PeakResult`` for those fitted
   * - ``meta/event/type/presenter_event.py``
     - ``SyncCosineParamsEvent`` and ``SyncGroupCosineParamsEvent``
   * - ``backend/model/fit_model.py``
     - ``_build_cosine``, and branches in ``suggest_peak_params`` and
       ``_build_result_summary``
   * - ``backend/model/group_fit_model.py``
     - The group event and the parameter list
   * - ``frontend/view/fitting_view.py``
     - Row labels and defaults in ``PEAK_SHAPE_ROWS``, and reading and filling
       those rows
   * - ``frontend/view/group_fit_view.py``
     - Carrying edits over between scans, and filling in a guess
   * - ``frontend/presenter/fitting_presenter.py`` and ``group_fit_presenter.py``
     - Handlers for the two events

``grep -rni cosine src/tavi`` lists every one. If you are adding a second such
shape, consider making these places work from a list of parameter names first,
rather than adding a third branch to each.

See :doc:`../guides/fit`, :doc:`../guides/group_fit` and
:doc:`../design/frontend/fit_data_model` for the surrounding design.
