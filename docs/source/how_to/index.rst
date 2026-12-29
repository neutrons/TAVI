.. _how_to:

+++++++++++++++++++++
Developer how-to
+++++++++++++++++++++

Recipes for the changes developers make most often. Each page lists the files
to touch, in order, and works through a small example you can paste in and run.

The :doc:`design pages <../design/index>` explain why TAVI is built this way,
and the :doc:`maintenance guides <../guides/index>` describe each system in
full. Start here when you know what you want to add but not where it goes.

.. toctree::
   :maxdepth: 1

   new_widget
   new_model
   ../guides/loader_setup
   new_combination
   new_peak_shape
   new_stored_item


Which recipe do I need?
=======================

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - I want to...
     - Go to
   * - Add a panel that shows A and changes B, where models for both exist
     - :doc:`new_widget`
   * - Add a panel whose B is state nothing in TAVI keeps yet
     - :doc:`new_widget`, then :doc:`new_model`
   * - Add one more request to an existing model
     - :ref:`how_to_new_method`
   * - Read a raw data file that TAVI does not recognize
     - :doc:`../guides/loader_setup`
   * - Combine or rebin scans in a new way
     - :doc:`new_combination`
   * - Fit a new peak shape
     - :doc:`new_peak_shape`
   * - Keep a new kind of item in the project and list it in the tree
     - :doc:`new_stored_item`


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


Before you open a pull request
==============================

.. code-block:: bash

   pixi run test
   pixi run ruff check src
   pixi run ruff format src
   pixi run build-docs

Update the design page for any event flow or model you changed. New events also
go in the :ref:`event lexicon <event_lexicon>`.
