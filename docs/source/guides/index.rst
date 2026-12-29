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
   * - Add a panel that shows or changes something TAVI already keeps track of,
       such as the selected scan or the applied filter
     - :doc:`new_widget`
   * - Add a panel for something TAVI does not keep track of yet, such as a note on
       each scan
     - :doc:`new_widget`, then :doc:`new_model`
   * - Add one more request to an existing model
     - :ref:`how_to_new_method`
   * - Add an event
     - :ref:`how_to_new_event`
   * - Keep a new kind of item in the project and list it in the tree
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
   * - Computes something, and would be useful in a notebook with no window open
     - ``src/tavi/library/``
   * - Remembers something between user actions, or decides what happens next
     - A model in ``src/tavi/backend/model/``
   * - Turns an event into something to display, or a click into a request
     - A presenter in ``src/tavi/frontend/presenter/``
   * - Lays out controls, or reads and fills them
     - A view in ``src/tavi/frontend/view/``

A useful check: a view never imports a model or the ``EventBroker``, and a
presenter keeps uuids between events, never a ``Scan`` or a ``Plot``.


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


Triple-axis library
===================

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
