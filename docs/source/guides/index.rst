.. _maintainence_tutorials:

++++++++++++++++++
Developer Guides
++++++++++++++++++

Pages named "Add a..." are recipes. They list the files to touch, in order, and
most work through an example you can paste in and run. The other pages describe
one system or library class in full. Each recipe sits with the pages it draws on.

For the reasons behind the structure, see :doc:`../design/index`.


I want to...
============

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Task
     - Go to
   * - Add a panel that shows or changes :term:`state` a model already owns,
       such as the :term:`stage` or the applied :term:`filter`
     - :doc:`new_widget`
   * - Add a panel for state that no model owns yet
     - :doc:`new_widget`, then :doc:`new_model`
   * - Add one more request to an existing model
     - :ref:`how_to_new_method`
   * - Add an event
     - :ref:`how_to_new_event`
   * - Keep a new kind of item in the :term:`project` and list it in the tree
     - :doc:`new_stored_item`
   * - Read a raw data file that TAVI does not recognize
     - :doc:`loader_setup`
   * - Combine or rebin scans in a new way
     - :doc:`new_combination`
   * - Fit a new peak shape
     - :doc:`new_peak_shape`
   * - Handle a new kind of error
     - :doc:`recovery_service`
   * - Use the library from a script
     - :doc:`triple_axis`


Where does my code go?
======================

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - The code...
     - Belongs in
   * - Does TAVI's science or data processing on what the caller hands it: reading a
       file format, combining, fitting, resolution, and the types these share
     - The :term:`library`, ``src/tavi/library/``
   * - Owns :term:`state`, or decides how it changes
     - A :term:`model <MVP>`, in ``src/tavi/backend/model/``
   * - Connects a view to the models: an event becomes something to display, and a
       user action becomes a request
     - A :term:`presenter <MVP>`, in ``src/tavi/frontend/presenter/``
   * - Decides how the UI looks: lays out controls, or reads and fills them
     - A :term:`view <MVP>`, in ``src/tavi/frontend/view/``
   * - Defines a message that announces one domain operation
     - An :term:`event`, in ``src/tavi/meta/event/type/``

To check your choice, look at what the code depends on:

- Library code works from a script that holds its own state. It never imports a
  model, a presenter, a view or an event.
- A view should not import a model or the ``EventBroker``.
- A presenter keeps UUIDs between events, never a ``Scan`` or a ``Plot``.

One feature often spans several rows. A new fit is a calculation in the library,
a request to the model that stores its result, and a widget that shows it.


Do I call a model or publish an event?
======================================

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Situation
     - Use
   * - The user asked for something that one model answers
     - A method on that model, called through its proxy
   * - Something changed, and anyone may care
     - An event, published by the model that owns the state
   * - The user changed the focus or the stage
     - The existing ``Focus*``, ``Stage*`` and ``Clear*`` events

A proxy call returns ``None`` at once and runs on a worker thread, so the
answer always comes back as an event, usually a ``Sync*Event``. Look for an
existing event before adding one: the :ref:`event lexicon <event_lexicon>`
lists them all.


Widgets, models and events
==========================

.. toctree::
   :maxdepth: 1

   new_widget
   new_model
   new_stored_item
   event_broker


Raw data files
==============

.. toctree::
   :maxdepth: 1

   loader_setup
   rule_based_classifier
   ornl_spice_loader


Combining and fitting
=====================

.. toctree::
   :maxdepth: 1

   new_combination
   new_peak_shape
   fit
   group_fit


Triple-axis calculations
========================

.. toctree::
   :maxdepth: 1

   triple_axis
   experiment
   ub_algorithm
   resolution
   scan_browser


Errors, logs and settings
=========================

.. toctree::
   :maxdepth: 1

   Add an exception and its handler <recovery_service>
   logging
   user_settings


Testing your change
===================

.. toctree::
   :maxdepth: 1

   integration_testing

Install the git hooks once per clone:

.. code-block:: bash

   pixi run pre-commit install --hook-type pre-commit --hook-type pre-push

Linting, formatting and spelling are then checked on every commit, and the pixi
lock file on every push. Each pull request also runs the unit and integration
tests and builds these docs, so there is nothing to run by hand first. While you
work, ``pixi run pytest <path>`` runs just the tests you name.

Update the design page for any event flow or model you changed. New events also
go in the :ref:`event lexicon <event_lexicon>`.
