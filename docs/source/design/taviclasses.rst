.. _Taviclasses:

Core Classes
#############################

TAVI is organized in a Model-View-Presenter pattern. Models own state and never
touch Qt; views own Qt widgets and never reach a model; presenters wire the
two together and subscribe to events. Cross-layer communication goes through the
``EventBroker`` singleton rather than direct references — see
:doc:`../guides/event_broker`.

Models
++++++

``TaviProjectModel`` owns the project's data (``TaviData``). The other models are
constructed with handles into it, and own only the state their feature needs.

.. list-table::
   :header-rows: 1
   :widths: 20 45 35

   * - Model
     - Responsibility
     - State beyond ``TaviData``
   * - ``TaviProjectModel``
     - Loads, removes and renames items, stores what other models ask to save, and
       routes a ``FocusEvent`` to one event per item type
     - Applied filters, last focused items, undo history of each fit member
   * - ``PlotModel``
     - Turns focused scans into ``Plot`` compositions and applies field edits to the
       staged series. See :doc:`frontend/visualization_flow`
     - Focused plots, the stage, the "Set Title" text
   * - ``FitModel``
     - Fits one series, recomputes saved fits and suggests starting parameters. See
       :doc:`frontend/fit_data_model`
     - None
   * - ``GroupFitModel``
     - Fits a group of scans together and summarizes the result. See
       :doc:`frontend/group_fit_flow`
     - None
   * - ``FilterModel``
     - Saves, removes, validates and applies filters. See :doc:`frontend/filter_model`
     - The selected and applied filters, and the keys suggested for criteria
   * - ``CombineModel``
     - Combines raw scans into a processed scan or histogram. See :doc:`process_data`
     - None
   * - ``ApplicationModel``
     - Writes error logs
     - None

.. mermaid::

 classDiagram
    TaviProjectModel "1" --> "1" TaviData
    TaviProjectModel "1" --> "1" RawScanLoadController
    TaviData "1" --> "*" RawScan
    TaviData "1" --> "*" ProcessedScan
    TaviData "1" --> "*" Plot
    PlotModel ..> TaviData : plots, raw_scans, processed_scans
    FitModel ..> TaviData : raw_scans, fits
    GroupFitModel ..> TaviData : raw_scans, processed_scans
    FilterModel ..> TaviData : filters, raw_scans
    CombineModel ..> TaviData : whole store

    class TaviProjectModel{
        -Filestore filestore
        -TaviData tavi_data
        -EventBroker _event_broker
        -RawScanLoadController raw_scan_load_controller
        +get_plots_handle() dict
        +get_raw_scans_handle() dict
        +get_tavi_data_handle() TaviData
        +load_raw_scan_from_folder(folder) ModelResponse
        +remove_items(uuids) ModelResponse
        +rename_item(uuid, name) ModelResponse
        +undo_fit_member(fit_uuid, scan_uuid) ModelResponse
        +redo_fit_member(fit_uuid, scan_uuid) ModelResponse
        +emit_sync_recent_projects()
        -_handle_focus_event(FocusEvent)
        -_handle_save_plot_event(SavePlotEvent)
    }

    class TaviData{
        +dict~UUID,RawScan~ raw_scans
        +dict~UUID,ProcessedScan~ processed_scans
        +dict~UUID,Plot~ plots
        +dict~UUID,FitEntry~ fits
        +dict~UUID,ScanFilter~ filters
        +all_scans() dict~UUID,Scan~
        +fetch_by_uuid(uuid) RawScan|ProcessedScan|Plot
    }

    class PlotModel{
        -dict~UUID,Plot~ _plots
        -dict~UUID,RawScan~ _raw_scans
        -dict~UUID,ProcessedScan~ _processed_scans
        -list~Plot~ _last_plots
        -list~UUID~ _staged_uuids
        +update_fields(PlotFields) ModelResponse
        +set_title(str) ModelResponse
        +save_focused_plots(fit_uuids) ModelResponse
        -_handle_scan_focus_event(FocusRawScanEvent|FocusProcessedScanEvent)
        -_handle_plot_focus_event(FocusPlotEvent)
        -_handle_stage_series_event(StageSeriesEvent)
    }

    class FitModel{
        +perform_fit(FitRequest) ModelResponse
        +sync_fit_spec(fit_uuid, scan_uuid) ModelResponse
        +suggest_peak_params(request) ModelResponse
        +suggest_background_params(request) ModelResponse
    }

    class GroupFitModel{
        +perform_group_fit(GroupFitRequest) ModelResponse
        +summarize_group_fit(request) ModelResponse
        +suggest_peak_params(request) ModelResponse
        +suggest_background_params(request) ModelResponse
        +set_title(request) ModelResponse
    }

    class FilterModel{
        +save_filter(ScanFilter) ModelResponse
        +remove_filter(uuid) ModelResponse
        +select_filter(uuid) ModelResponse
        +validate_filter(ScanFilter) ModelResponse
        +apply_filter(ScanFilter) ModelResponse
        +clear_filter() ModelResponse
    }

    class CombineModel{
        +combine(CombineRequest) ModelResponse
    }

    class ApplicationModel{
        -FileStoreInterface filestore
        +write_error_log(message) ModelResponse
    }

    class RawScan{
        +UUID uuid
        +ScanData data
        +ScanMetadata metadata
        +TaviMetadata tavimeta
        +Provenance prov
    }

    class Plot{
        +UUID uuid
        +list~PlotSeries~ series
    }

``TaviProjectModel``, ``ApplicationModel`` and ``RawScanLoadController`` are
singletons (``@Singleton`` from ``neutrons_standard.decorators.singleton``).
The other models are not — ``tavi.__main__`` constructs each one with live handles
into ``TaviProjectModel``'s storage, obtained via its ``get_*_handle()`` methods.

.. note::

   ``PlotModel.__init__`` annotates its first parameter as ``list[Plot]``, but
   ``get_plots_handle()`` returns ``TaviData.plots``, which is a
   ``dict[UUID, Plot]``. The annotation is wrong, not the call — the attribute
   holds a dict. It is currently harmless because ``self._plots`` is stored and
   never read; ``PlotModel`` works off ``_last_plots`` and ``_raw_scans`` instead.

Every model method returns a ``ModelResponse`` (``code``, optional ``message``),
because models are invoked through a ``Proxy`` that runs them on a worker thread
and discards return values — see `Threading`_.

Views
+++++

``TaviView`` is the ``QMainWindow``. It does not create its sub-views; the
presenter layer owns them and passes them in through ``build_ui``.

.. mermaid::

 classDiagram
    TaviView "1" --> "1" MainMenuBar
    TaviView "1" --> "1" ProjectView
    TaviView "1" --> "1" Plot1DView
    TaviView "1" --> "1" DataFileView
    TaviView "1" --> "1" FilterView
    TaviView "1" --> "1" FittingView
    TaviView "1" --> "1" CombineView
    MainMenuBar "1" --> "1" FileMenu
    ProjectView "1" --> "1" TreeViewWidget

    class TaviView{
        +Signal exit_requested
        +install_menu_bar(menu_bar)
        +build_ui(project_view, plot_view, data_file_view, fitting_view, filter_view, combine_view)
        +closeEvent(event)
        +force_close()
        +exit_message_box() bool
    }

    class ProjectView{
        -TreeViewWidget tree_widget
        +add_raw_scan(uuid, name, path)
        +add_plot(uuid, name, path)
        +get_selected_items() list~UUID~
        +hookup_select_signal(callback)
    }

    class TreeViewWidget{
        +dict~str,StandardItem~ path_map
        +dict~UUID,StandardItem~ uuid_map
        +Signal selected_signal
        +add_item_at_path(uuid, name, path)
        +remove_entry(index)
        +show_context_menu(position)
    }

    class Plot1DView{
        +Signal fields_focus_changed
        +Signal render_plots_signal
        +Signal append_fit_curve_signal
        +Signal plot_clicked
        +get_plot_fields() PlotFields
        +sync_preset_fields(...)
        +reset_controls_to_defaults()
    }

    class DataFileView{
        +populate_columns(data)
        +populate_variables(names)
        +populate_metadata(metadata)
        +clear_data()
    }

``GroupFitWindow`` is not part of ``build_ui``. It is a window of its own, parented to
``TaviView`` so that it closes with the application. ``ErrorView`` is parented the same way
and only shows dialogs.

Unless ``force_close()`` was called, ``TaviView.closeEvent`` does not close the window. It
emits ``exit_requested`` and ignores the event, leaving the decision to the presenter,
which calls ``force_close()`` once exit is approved.

Presenters
++++++++++

``MainPresenter`` constructs every other presenter, collects their views, and
hands them to ``TaviView.build_ui``. Every sub-presenter except ``FileMenuPresenter``
derives from ``AbstractPresenter``, which calls ``init_view()`` during construction and
exposes the result through ``view()``.

.. mermaid::

 classDiagram
    MainPresenter "1" --> "1" TaviView
    MainPresenter "1" --> "1" FileMenuPresenter
    MainPresenter "1" --> "1" ProjectPresenter
    MainPresenter "1" --> "1" PlotterPresenter
    MainPresenter "1" --> "1" DataFilePresenter
    MainPresenter "1" --> "1" FilterPresenter
    MainPresenter "1" --> "1" FittingPresenter
    MainPresenter "1" --> "1" GroupFitPresenter
    MainPresenter "1" --> "1" CombinePresenter
    MainPresenter "1" --> "1" ErrorPresenter
    AbstractPresenter <|-- ProjectPresenter
    AbstractPresenter <|-- PlotterPresenter
    AbstractPresenter <|-- DataFilePresenter
    AbstractPresenter <|-- FilterPresenter
    AbstractPresenter <|-- FittingPresenter
    AbstractPresenter <|-- GroupFitPresenter
    AbstractPresenter <|-- CombinePresenter
    AbstractPresenter <|-- ErrorPresenter

    class AbstractPresenter{
        -ViewInterface _view
        +init_view()
        +view() ViewInterface
    }

    class MainPresenter{
        -bool safe_exit
        -TaviView _view
        +exit() bool
    }

    class FileMenuPresenter{
        +handle_load_folder(folder)
        +sync_recent_projects(SyncRecentProjectsEvent)
        +exit()
    }

    class ProjectPresenter{
        +update_treeview_data(AddRawScanEvent)
        +update_plot_treeview_data(AddPlotEvent)
        +handle_selection_event()
    }

    class PlotterPresenter{
        -list~UUID~ _focused_series_uuids
        -list~UUID~ _staged_uuids
        +handle_clear_focus(ClearFocusEvent)
        +handle_plot_focus(FocusPlotEvent)
        +handle_sync_plot(SyncPlotEvent)
        +handle_scan_focus(FocusRawScanEvent|FocusProcessedScanEvent)
        +handle_sync_stage(SyncStageEvent)
        +handle_fields_changed()
        +handle_plot_clicked()
    }

    class DataFilePresenter{
        +handle_clear_focus(ClearFocusEvent)
        +handle_sync_stage(SyncStageEvent)
    }

    class ErrorPresenter{
        -RecoveryService recovery_service
        +handle_nonrecoverable_exception(NonRecoverableError)
    }

Presenters hold **no** domain state. Everything they need to render arrives
inside the event that triggered them; they never keep a live handle into a
model's storage and never call a model synchronously for data. The reasoning is
in :doc:`frontend/plot_data_model`.

Startup sequence
++++++++++++++++

``tavi.__main__.execute`` builds the models, wraps each in its ``Proxy``, and
hands the resulting dict to ``MainPresenter``.

.. mermaid::

    sequenceDiagram
        participant Main as __main__.execute
        participant Model as TaviProjectModel
        participant Presenter as MainPresenter
        participant Broker as EventBroker
        participant View as TaviView

        Main->>Main: Configuration() and validate
        Main->>Main: LocalFileStore()
        Main->>Model: TaviProjectModel(filestore)
        Main->>Main: Plot, Fit, GroupFit, Filter and Combine models (handles into TaviData)
        Main->>Main: ApplicationModel(filestore)
        Main->>Main: wrap each model in its Proxy
        Main->>Presenter: MainPresenter(dict_of_model)
        Presenter->>View: TaviView() and install_menu_bar()
        Presenter->>Presenter: construct sub-presenters (each creates its view)
        Presenter->>View: build_ui(project, plot, data_file, fitting, filter, combine)
        Presenter->>Broker: publish StartApplicationEvent
        Broker->>Model: sync_on_ready
        Model->>Broker: publish SyncRecentProjectsEvent(recent_projects)
        Broker->>Presenter: FileMenuPresenter populates Recent Projects menu
        Main->>View: show()

``StartApplicationEvent`` exists because the models are constructed before the
presenters subscribe. Publishing it once the UI is fully wired lets the model
push its startup state (currently the recent-projects list) downstream without
the presenters having to poll.

Loading a folder
++++++++++++++++

.. mermaid::

    sequenceDiagram
        participant User
        participant FileMenu
        participant Presenter as FileMenuPresenter
        participant Model as TaviProjectModel
        participant Controller as RawScanLoadController
        participant Broker as EventBroker
        participant Tree as ProjectView

        User->>FileMenu: File → Load Experiment Folder
        FileMenu->>FileMenu: QFileDialog (directory mode)
        FileMenu->>Presenter: load_folder([path, ...])
        Presenter->>Model: load_raw_scan_from_folder(path)
        Note right of Model: runs on a worker thread via TaviProjectProxy
        Model->>Controller: load_folder(path)
        Controller-->>Model: list[RawScan]
        Model->>Model: store each scan in TaviData.raw_scans
        loop per scan
            Model->>Broker: publish AddRawScanEvent
            Broker->>Tree: ProjectPresenter.update_treeview_data
        end

The loading machinery itself — classification, loader selection, batching — is
documented in :doc:`raw_scan_load_controller` and :doc:`load/index`.

Threading
+++++++++

Models are never called directly from a presenter. ``tavi.__main__`` wraps each
model in a class generated by :func:`tavi.meta.multithreading.proxy.Proxy`, which
replaces every abstract method of the model's interface with a call that:

#. creates a ``Worker`` through the ``WorkerPool`` singleton (max 8 threads,
   excess work queued, newest first),
#. submits it to a thread, and
#. returns ``None`` immediately.

Models therefore cannot return values to a caller — a synchronous return would
block the GUI thread. They publish events instead, which is why every model
method's declared return type (``ModelResponse``) is consumed by the ``Worker``
rather than by the presenter.

``Worker.run`` captures any exception the proxied method raises, converts it into a
``NonRecoverableError`` carrying the captured stack trace and publishes it as a
``ReportErrorEvent``. Exceptions raised by event handlers are captured by the
``EventBroker`` instead. See :doc:`recovery_service`.

Limits of this design that are worth improving are listed under
:ref:`design__threading` in the overview.
