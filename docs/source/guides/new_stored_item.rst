.. _how_to_new_stored_item:

=======================================
Keep a new kind of item in the project
=======================================

Use this for something the user creates, sees in the project tree and can
select, rename or remove. The :term:`project` holds everything the
user has loaded or made. State about how the user is working, such as the
:term:`focus`, belongs in a model of its own instead; see :doc:`new_model`.

First ask whether an existing store fits. A 2D map lives in
``processed_scans``, and a group fit summary lives in ``fits``. Reusing a store
gives you the tree section, removal and renaming for free, and leaves only the
new type's focus to handle. The combination in :doc:`new_combination` needs
nothing from this page.


The life of a stored item
=========================

.. mermaid::

   sequenceDiagram
     participant M as Model that makes it
     participant P as TaviProjectModel
     participant T as ProjectPresenter
     participant W as Your presenter
     M->>P: SaveThingEvent(thing)
     P->>P: store in TaviData
     P->>T: AddThingEvent(uuid, name, path)
     T->>P: FocusEvent(ids), when the user selects it
     P->>W: FocusThingEvent(things)
     T->>P: remove_items(uuids), when the user removes it
     P->>T: RemoveThingEvent(uuid)
     P->>W: RemoveThingEvent(uuid)


For a new type in an existing store
===================================

1. Define the type as a pydantic model with a ``uuid`` and a name, in
   ``src/tavi/library/data/``. Refer to scans by uuid, unless the item must
   outlive them.
2. Widen the store's type in ``src/tavi/library/data/tavi_data.py``, and the
   return type of ``fetch_by_uuid``.
3. Check ``TaviData.purge``. Decide what happens to the item when a scan it
   refers to is removed.
4. Add ``SaveThingEvent`` and ``FocusThingEvent``; see
   :ref:`how_to_new_event`.
5. In ``src/tavi/backend/model/tavi_project_model.py``, register a handler for
   the save event. It stores the item and publishes the store's existing
   ``Add*Event``.
6. In ``TaviProjectModel._handle_focus_event``, collect items of your type and
   publish ``FocusThingEvent`` for them. Test for a subclass before its parent.
7. Subscribe to ``FocusThingEvent``, ``ClearFocusEvent`` and the store's
   ``Remove*Event`` in the presenter that shows the item.

``FitSummary`` is a complete example. Search for ``FitSummary`` to see all of
these steps.


For a new store as well
=======================

Do the steps above, publishing your own ``AddThingEvent`` in step 5, and also:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - File
     - Change
   * - ``library/data/tavi_data.py``
     - The store, its name in ``STORES``, a lookup in ``fetch_by_uuid``, and
       ``purge`` with a matching ``PurgeResult`` field
   * - ``library/data/readonly_tavi_data.py``
     - The type in the signature of ``fetch_by_uuid``
   * - ``meta/event/type/model_event.py``
     - ``AddThingEvent`` and ``RemoveThingEvent``
   * - ``backend/model/tavi_project_model.py``
     - A ``get_things_handle`` method if another model reads the store,
       ``RemoveThingEvent`` in ``remove_items``, and the store in
       ``rename_item``
   * - ``frontend/view/project_view.py``
     - The section's name in ``ROOT_PATHS``, and in ``RENAMEABLE_ROOTS`` if the
       user may rename its items, plus an ``add_thing`` method
   * - ``frontend/presenter/project_presenter.py``
     - Handlers for the add and remove events

.. important::

   ``purge`` must change its dictionaries in place. Models hold the same
   dictionaries, and would keep the old contents if one were replaced.


Checklist
=========

- Saving the item lists it once, and saving it again does not list it twice.
- Selecting it shows it; selecting something else clears it.
- Removing it clears it from the screen.
- Removing a scan it refers to does what you decided in step 3.
- Tests in ``test_tavi_data.py``, ``test_tavi_project_model.py`` and
  ``test_project_presenter.py``.
- :doc:`../design/taviclasses` and the :ref:`event lexicon <event_lexicon>`
  updated.
