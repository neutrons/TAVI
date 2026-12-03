"""Tests for Plot1DView."""

import numpy as np
import pytest
from matplotlib.collections import QuadMesh
from qtpy.QtCore import Qt

from tavi.frontend.view.plotter_view import Plot1DView
from tavi.library.data.combine_recipe import CombineRecipe, HistogramSettings
from tavi.library.data.fit_entry import FitCurve, FitSummary, FitSummaryPoint
from tavi.library.data.normalization import Normalization
from tavi.library.data.plot import PlotFields, PlotSeries
from tavi.library.data.scan import UUID, HistogramData, Provenance, ScanData, ScanMetadata, TaviMetadata


@pytest.fixture
def view(qtbot):
    v = Plot1DView()
    qtbot.addWidget(v)
    return v


def make_histogram(uuid_val="hist-001", name="scan1+scan2_hist_normmonitor") -> HistogramData:
    return HistogramData(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0, 2.0], "en": [0.0, 1.0], "detector": [4.0, 9.0], "monitor": [1.0, 1.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "en"),
            friendly_name=name,
            friendly_path="",
            normalization=Normalization(column="monitor", value=1.0),
        ),
        prov=Provenance(raw_file="", contributing_scans={UUID(value="scan-001"): 1}),
        intensity_name="detector",
        x_edges=np.array([0.5, 1.5, 2.5]),
        y_edges=np.array([-0.5, 0.5, 1.5]),
        x_centers=np.array([1.0, 2.0]),
        y_centers=np.array([0.0, 1.0]),
        intensity=np.array([[4.0, np.nan], [np.nan, 9.0]]),
        error=np.array([[2.0, np.nan], [np.nan, 3.0]]),
        counts=np.array([[1, 0], [0, 1]]),
        recipe=CombineRecipe(
            sources=[],
            columns=[],
            settings=HistogramSettings(x_edges=[0.5, 1.5, 2.5], y_edges=[-0.5, 0.5, 1.5], normalization=Normalization(column="monitor")),
        ),
        norm_sums=np.ones((2, 2)),
    )


def append_plot(view, x, y, err, scan_name, normalized_by, x_name, y_name, error_name):
    """Draw one more series alongside what's on the canvas, through the view's one render path."""
    series = PlotSeries(
        source_scan_uuid=UUID(value=scan_name),
        scan_name=scan_name,
        normalized_by=normalized_by,
        normalized_by_value=1.0 if normalized_by else None,
        x_name=x_name,
        y_name=y_name,
        error_name=error_name,
    )
    add_plots(view, [(x, y, err, series)])


def add_plots(view, resolved):
    """Re-render what's on the canvas plus ``resolved``, the way a focus of more series does."""
    view._render_plots(view._plotted + list(resolved))


# ---------------------------------------------------------------------------
# Construction
# ---------------------------------------------------------------------------


def test_plot1d_view_instantiates(view):
    assert view is not None


def test_canvas_axes_exists(view):
    assert hasattr(view.canvas, "axes")


# ---------------------------------------------------------------------------
# append_plot
# ---------------------------------------------------------------------------


def test_append_plot_adds_container_to_axes(view):
    append_plot(
        view,
        np.array([1.0, 2.0, 3.0]),
        np.array([4.0, 5.0, 6.0]),
        np.array([0.1, 0.1, 0.1]),
        "scan1",
        "monitor",
        "qh",
        "en",
        "err",
    )
    assert len(view.canvas.axes.containers) > 0


def test_append_plot_sets_xlabel(view):
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        "scan1",
        "monitor",
        "qh",
        "en",
        "err",
    )
    assert view.canvas.axes.get_xlabel() == "qh"


def test_append_plot_sets_ylabel_with_normalization(view):
    append_plot(
        view,
        np.array([1.0]),
        np.array([2.0]),
        np.array([0.0]),
        "scan1",
        "monitor",
        "qh",
        "en",
        "err",
    )
    ylabel = view.canvas.axes.get_ylabel()
    assert "en" in ylabel
    assert "monitor" in ylabel


def test_append_plot_sets_ylabel_without_normalization(view):
    append_plot(
        view,
        np.array([1.0]),
        np.array([2.0]),
        np.array([0.0]),
        "scan1",
        None,
        "qh",
        "en",
        "err",
    )
    assert view.canvas.axes.get_ylabel() == "en"


def test_append_plot_label_uses_scan_name(view):
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        "my_scan",
        "monitor",
        "qh",
        "en",
        "err",
    )
    labels = [c.get_label() for c in view.canvas.axes.containers]
    assert any("my_scan" in lbl for lbl in labels)


def test_append_plot_multiple_calls_adds_multiple_containers(view):
    for i in range(3):
        append_plot(
            view,
            np.array([1.0, 2.0]),
            np.array([float(i), float(i + 1)]),
            np.array([0.0, 0.0]),
            f"scan{i}",
            "monitor",
            "qh",
            "en",
            "err",
        )
    assert len(view.canvas.axes.containers) == 3


# ---------------------------------------------------------------------------
# clear_plot
# ---------------------------------------------------------------------------


def test_clear_plot_removes_containers(view):
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        "scan1",
        "monitor",
        "qh",
        "en",
        "err",
    )
    view.clear_plot()
    assert len(view.canvas.axes.containers) == 0


def test_clear_plot_removes_lines(view):
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        "scan1",
        "monitor",
        "qh",
        "en",
        "err",
    )
    view.clear_plot()
    assert len(view.canvas.axes.lines) == 0


def test_clear_plot_on_empty_does_not_raise(view):
    view.clear_plot()


def test_clear_plot_resets_toolbar_view_history(view):
    """Home must return to the new plot's limits, not a previous plot's zoomed view."""
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        "scan1",
        "monitor",
        "qh",
        "en",
        "err",
    )
    # Stand in for a user zoom: matplotlib records the home view on the nav stack.
    view.toolbar.push_current()
    assert view.toolbar._nav_stack() is not None

    view.clear_plot()

    assert view.toolbar._nav_stack() is None


def test_render_plots_home_view_follows_the_new_plot(view):
    view._render_plots([(np.array([0.0, 10.0]), np.array([0.0, 1.0]), np.array([0.0, 0.0]), _series())])
    view.canvas.axes.set_xlim(4.0, 5.0)  # user zooms in
    view.toolbar.push_current()

    view._render_plots([(np.array([100.0, 200.0]), np.array([0.0, 1.0]), np.array([0.0, 0.0]), _series())])
    new_xlim = view.canvas.axes.get_xlim()
    view.toolbar.home()

    assert view.canvas.axes.get_xlim() == new_xlim


# ---------------------------------------------------------------------------
# default field values
# ---------------------------------------------------------------------------


def test_default_axis_field_values(view):
    assert view.y_axis_combo.currentText() == "detector"
    assert view.x_axis_combo.currentText() == "s2"


def test_default_preset_field_values(view):
    assert view.preset_type_combo.currentText() == "none"
    # preset_channel is populated per-scan by the presenter; empty until then.
    assert view.preset_channel_combo.currentText() == ""
    assert view.preset_value_edit.text() == "1"


def test_preset_type_combo_has_none_and_normalize_options(view):
    items = [view.preset_type_combo.itemText(i) for i in range(view.preset_type_combo.count())]
    assert items == ["none", "normalize"]


# ---------------------------------------------------------------------------
# sync_axis_fields
# ---------------------------------------------------------------------------


def test_sync_axis_fields_updates_edits(view):
    view.sync_axis_fields("qh", "en")
    assert view.x_axis_combo.currentText() == "qh"
    assert view.y_axis_combo.currentText() == "en"


# ---------------------------------------------------------------------------
# set_axis_options
# ---------------------------------------------------------------------------


def test_axis_fields_accept_typing(view):
    assert view.x_axis_combo.isEditable()
    assert view.y_axis_combo.isEditable()


def test_set_axis_options_populates_both_axis_dropdowns(view):
    view.set_axis_options(["qh", "en", "detector"])

    for combo in (view.x_axis_combo, view.y_axis_combo):
        assert [combo.itemText(i) for i in range(combo.count())] == ["qh", "en", "detector"]


def test_set_axis_options_keeps_the_current_axis_names(view):
    """Offering a scan's columns must not silently replot against a different one."""
    view.sync_axis_fields("s2", "detector")

    view.set_axis_options(["qh", "en"])

    assert view.x_axis_combo.currentText() == "s2"
    assert view.y_axis_combo.currentText() == "detector"


def test_set_axis_options_does_not_emit_fields_focus_changed(view):
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.set_axis_options(["qh", "en"])

    assert received == []


def test_typed_axis_name_outside_the_column_list_is_read_back(view):
    view.set_axis_options(["qh", "en"])

    view.y_axis_combo.setEditText("mcu")

    assert view.get_plot_fields().y_axis == "mcu"


def test_typed_axis_name_does_not_join_the_column_list(view):
    view.set_axis_options(["qh", "en"])

    view.x_axis_combo.setEditText("mcu")

    items = [view.x_axis_combo.itemText(i) for i in range(view.x_axis_combo.count())]
    assert items == ["qh", "en"]


def test_finishing_a_typed_axis_name_requests_a_replot(view):
    view.set_axis_options(["qh", "en"])
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.x_axis_combo.setEditText("mcu")
    view.x_axis_combo.lineEdit().editingFinished.emit()

    assert len(received) == 1


def test_picking_the_axis_shown_after_a_sync_requests_a_replot(view):
    """Regression: an editable combo's index does not follow its text, so a pick could go unnoticed."""
    view.set_axis_options(["qh", "en", "s2"])
    view.sync_axis_fields("s2", "detector")
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.x_axis_combo.setCurrentIndex(0)

    assert view.get_plot_fields().x_axis == "qh"
    assert len(received) == 1


def test_sync_axis_fields_keeps_the_index_on_the_shown_column(view):
    view.set_axis_options(["qh", "en", "s2"])

    view.sync_axis_fields("s2", "en")

    assert view.x_axis_combo.currentIndex() == 2
    assert view.y_axis_combo.currentIndex() == 1


def test_sync_axis_fields_does_not_emit_fields_focus_changed(view):
    view.set_axis_options(["qh", "en", "s2"])
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.sync_axis_fields("qh", "en")

    assert received == []


def test_picking_an_axis_from_the_dropdown_requests_a_replot(view):
    view.set_axis_options(["qh", "en"])
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.x_axis_combo.setCurrentIndex(1)

    assert view.get_plot_fields().x_axis == "en"
    assert len(received) == 1


# ---------------------------------------------------------------------------
# Typed preset channel
# ---------------------------------------------------------------------------


def test_preset_channel_accepts_typing(view):
    assert view.preset_channel_combo.isEditable()


def test_typed_preset_channel_is_read_back(view):
    """A channel the focused scan doesn't list can still be typed in."""
    view.set_preset_channel_options(["qh", "en"])

    view.preset_channel_combo.setEditText("mcu")

    assert view.get_plot_fields().preset_channel == "mcu"


def test_typed_preset_channel_does_not_join_the_column_list(view):
    """The dropdown describes the scan's columns, not what the user has tried."""
    view.set_preset_channel_options(["qh", "en"])

    view.preset_channel_combo.setEditText("mcu")

    items = [view.preset_channel_combo.itemText(i) for i in range(view.preset_channel_combo.count())]
    assert items == ["qh", "en"]


def test_finishing_a_typed_preset_channel_requests_a_replot(view):
    """Typing changes no index, so the Return/focus-out trigger is what asks for the replot."""
    view.set_preset_channel_options(["qh", "en"])
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.preset_channel_combo.setEditText("mcu")
    view.preset_channel_combo.lineEdit().editingFinished.emit()

    assert len(received) == 1


def test_picking_a_preset_channel_from_the_dropdown_still_works(view):
    view.set_preset_channel_options(["qh", "en", "monitor"])

    view.preset_channel_combo.setCurrentText("monitor")

    assert view.get_plot_fields().preset_channel == "monitor"


def test_sync_preset_fields_shows_a_channel_outside_the_column_list(view):
    """A series normalized by a channel this scan doesn't list must still show what it was."""
    view.set_preset_channel_options(["qh", "en"])

    view.sync_preset_fields("mcu", 10.0)

    assert view.preset_channel_combo.currentText() == "mcu"


# ---------------------------------------------------------------------------
# set_preset_channel_options
# ---------------------------------------------------------------------------


def test_set_preset_channel_options_populates_combo(view):
    view.set_preset_channel_options(["qh", "en", "monitor"])
    items = [view.preset_channel_combo.itemText(i) for i in range(view.preset_channel_combo.count())]
    assert items == ["qh", "en", "monitor"]


def test_set_preset_channel_options_selects_default_when_present(view):
    view.set_preset_channel_options(["qh", "en", "monitor"], default="monitor")
    assert view.preset_channel_combo.currentText() == "monitor"


def test_set_preset_channel_options_ignores_default_not_in_columns(view):
    view.set_preset_channel_options(["qh", "en"], default="monitor")
    assert view.preset_channel_combo.currentText() != "monitor"


def test_set_preset_channel_options_replaces_previous_items(view):
    view.set_preset_channel_options(["qh", "en"])
    view.set_preset_channel_options(["s1", "s2"])
    items = [view.preset_channel_combo.itemText(i) for i in range(view.preset_channel_combo.count())]
    assert items == ["s1", "s2"]


def test_set_preset_channel_options_does_not_emit_fields_focus_changed(view, qtbot):
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))
    view.set_preset_channel_options(["qh", "en"], default="en")
    assert received == []


# ---------------------------------------------------------------------------
# sync_preset_fields
# ---------------------------------------------------------------------------


def test_sync_preset_fields_normalize_sets_type_channel_and_value(view):
    view.set_preset_channel_options(["qh", "en", "monitor"])

    view.sync_preset_fields("monitor", 2.0)

    assert view.preset_type_combo.currentText() == "normalize"
    assert view.preset_channel_combo.currentText() == "monitor"
    assert view.preset_value_edit.text() == "2.0"


def test_sync_preset_fields_none_sets_type_to_none(view):
    view.sync_preset_fields(None, None)
    assert view.preset_type_combo.currentText() == "none"


def test_sync_preset_fields_none_leaves_value_edit_untouched(view):
    view.preset_value_edit.setText("42")
    view.sync_preset_fields(None, None)
    assert view.preset_value_edit.text() == "42"


def test_sync_preset_fields_does_not_emit_fields_focus_changed(view, qtbot):
    view.set_preset_channel_options(["monitor"])
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))
    view.sync_preset_fields("monitor", 1.0)
    assert received == []


# ---------------------------------------------------------------------------
# _render_plots / render_plots_signal
# ---------------------------------------------------------------------------


def _series(
    scan_name="scan1",
    normalized_by="monitor",
    normalized_by_value=1.0,
    x_name="qh",
    y_name="en",
    error_name="err",
    friendly_name=None,
):
    return PlotSeries(
        source_scan_uuid=UUID(value=friendly_name or scan_name),
        scan_name=scan_name,
        friendly_name=friendly_name,
        normalized_by=normalized_by,
        normalized_by_value=normalized_by_value,
        x_name=x_name,
        y_name=y_name,
        error_name=error_name,
    )


def test_render_plots_clears_then_plots_each_series(view):
    append_plot(
        view,
        np.array([1.0]),
        np.array([2.0]),
        np.array([0.0]),
        "old",
        "monitor",
        "qh",
        "en",
        "err",
    )
    resolved = [
        (np.array([1.0, 2.0]), np.array([3.0, 4.0]), np.array([0.0, 0.0]), _series(scan_name="a")),
        (np.array([1.0, 2.0]), np.array([3.0, 4.0]), np.array([0.0, 0.0]), _series(scan_name="b")),
    ]
    view._render_plots(resolved)
    labels = [c.get_label() for c in view.canvas.axes.containers]
    assert len(view.canvas.axes.containers) == 2
    assert any("a" in lbl for lbl in labels)
    assert any("b" in lbl for lbl in labels)
    assert "old" not in labels


def test_render_plots_legend_tells_apart_series_sharing_a_scan_title(view):
    """A plot saved with the old "Show Title" toggle holds a shared title - the legend must still name each run."""
    resolved = [
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series("sample alignment", friendly_name=run),
        )
        for run in ("scan0001", "scan0002")
    ]
    view._render_plots(resolved)
    labels = [c.get_label() for c in view.canvas.axes.containers]
    assert labels == ["scan0001 - sample alignment", "scan0002 - sample alignment"]


def test_render_plots_sets_single_axis_label_when_all_series_share_it(view):
    resolved = [
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series(x_name="qh", y_name="en", normalized_by=None),
        ),
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series(x_name="qh", y_name="en", normalized_by=None),
        ),
    ]
    view._render_plots(resolved)
    assert view.canvas.axes.get_xlabel() == "qh"
    assert view.canvas.axes.get_ylabel() == "en"


def test_render_plots_combines_axis_labels_when_series_units_differ(view):
    """Apply All off lets individually-tweaked plots diverge - the axis label must surface that, not hide it."""
    resolved = [
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series(x_name="qh", y_name="en", normalized_by=None),
        ),
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series(x_name="qk", y_name="ei", normalized_by=None),
        ),
    ]
    view._render_plots(resolved)
    assert view.canvas.axes.get_xlabel() == "qh / qk"
    assert view.canvas.axes.get_ylabel() == "en / ei"


def test_render_plots_combines_ylabel_normalization_before_deduping(view):
    resolved = [
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series(y_name="en", normalized_by="monitor"),
        ),
        (
            np.array([1.0, 2.0]),
            np.array([3.0, 4.0]),
            np.array([0.0, 0.0]),
            _series(y_name="en", normalized_by=None),
        ),
    ]
    view._render_plots(resolved)
    assert view.canvas.axes.get_ylabel() == "en / monitor / en"


def test_render_plots_does_not_sync_axis_or_preset_fields(view):
    """
    Field sync is driven separately, by ``sync_fields_signal`` from the active plot (see below) -
    ``_render_plots`` no longer picks a series (e.g. "the last one") to sync fields from itself.
    """
    view.x_axis_combo.setCurrentText("untouched")
    resolved = [
        (np.array([1.0, 2.0]), np.array([3.0, 4.0]), np.array([0.0, 0.0]), _series(x_name="qh", y_name="en")),
        (np.array([1.0, 2.0]), np.array([3.0, 4.0]), np.array([0.0, 0.0]), _series(x_name="qk", y_name="ei")),
    ]
    view._render_plots(resolved)
    assert view.x_axis_combo.currentText() == "untouched"


def test_sync_fields_from_series_updates_axis_fields(view):
    view._sync_fields_from_series(_series(x_name="qk", y_name="ei"))

    assert view.x_axis_combo.currentText() == "qk"
    assert view.y_axis_combo.currentText() == "ei"


def test_sync_fields_from_series_updates_preset_fields(view):
    view.set_preset_channel_options(["monitor", "time"])

    view._sync_fields_from_series(_series(normalized_by="time", normalized_by_value=5.0))

    assert view.preset_type_combo.currentText() == "normalize"
    assert view.preset_channel_combo.currentText() == "time"
    assert view.preset_value_edit.text() == "5.0"


def test_sync_fields_from_series_none_is_noop(view):
    view.x_axis_combo.setCurrentText("untouched")

    view._sync_fields_from_series(None)

    assert view.x_axis_combo.currentText() == "untouched"


def test_sync_fields_signal_reaches_sync_fields_from_series(view, qtbot):
    with qtbot.waitSignal(view.sync_fields_signal, timeout=1000):
        view.sync_fields_signal.emit(_series(x_name="qz", y_name="ez"))

    assert view.x_axis_combo.currentText() == "qz"
    assert view.y_axis_combo.currentText() == "ez"


def test_render_plots_signal_emits_to_render_plots(view, qtbot):
    resolved = [
        (np.array([1.0]), np.array([2.0]), np.array([0.0]), _series(scan_name="via_signal")),
    ]
    with qtbot.waitSignal(view.render_plots_signal, timeout=1000):
        view.render_plots_signal.emit(resolved)
    labels = [c.get_label() for c in view.canvas.axes.containers]
    assert any("via_signal" in lbl for lbl in labels)


def test_render_plots_empty_list_only_clears(view):
    append_plot(
        view,
        np.array([1.0]),
        np.array([2.0]),
        np.array([0.0]),
        "old",
        "monitor",
        "qh",
        "en",
        "err",
    )
    view._render_plots([])
    assert len(view.canvas.axes.containers) == 0


# ---------------------------------------------------------------------------
# get_plot_fields
# ---------------------------------------------------------------------------


def test_get_plot_fields_returns_plot_fields_instance(view):
    assert isinstance(view.get_plot_fields(), PlotFields)


def test_get_plot_fields_reports_no_rebin(view):
    """Rebinning lives in the Combine tab now; a plot always reports the no-rebin defaults."""
    fields = view.get_plot_fields()
    assert fields.rebin_mode == "none"


def test_get_plot_fields_contains_all_expected_keys(view):
    assert set(PlotFields.model_fields) == {
        "y_axis",
        "x_axis",
        "rebin_mode",
        "rebin_start",
        "rebin_stop",
        "rebin_step",
        "preset_type",
        "preset_channel",
        "preset_value",
    }


def test_get_plot_fields_reflects_edited_values(view):
    view.y_axis_combo.setCurrentText("en")
    view.x_axis_combo.setCurrentText("qh")
    view.preset_value_edit.setText("42")
    fields = view.get_plot_fields()
    assert fields.y_axis == "en"
    assert fields.x_axis == "qh"
    assert fields.preset_value == "42"


# ---------------------------------------------------------------------------
# reset_controls_to_defaults
# ---------------------------------------------------------------------------


def test_reset_controls_to_defaults_restores_values(view):
    view.preset_type_combo.setCurrentText("special")
    view.preset_channel_combo.setCurrentText("other")
    view.preset_value_edit.setText("7")

    view.reset_controls_to_defaults()

    assert view.preset_type_combo.currentText() == "none"
    # The channel field takes free text, so a reset has to clear it rather than rely on an
    # unknown name being refused; the column list itself is the focused scan's, left alone.
    assert view.preset_channel_combo.currentText() == ""
    assert view.preset_value_edit.text() == "1"


def test_reset_controls_to_defaults_does_not_emit_fields_focus_changed(view, qtbot):
    view.preset_value_edit.setText("7")
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))
    view.reset_controls_to_defaults()
    assert received == []


# ---------------------------------------------------------------------------
# hookup_fields_changed_signal / fields_focus_changed wiring
# ---------------------------------------------------------------------------


def test_hookup_fields_changed_signal_invokes_callback(view, qtbot):
    calls = []
    view.hookup_fields_changed_signal(lambda: calls.append(True))
    view.fields_focus_changed.emit()
    assert calls == [True]


def test_editing_finished_on_axis_field_emits_fields_focus_changed(view, qtbot):
    with qtbot.waitSignal(view.fields_focus_changed, timeout=1000):
        view.y_axis_combo.lineEdit().editingFinished.emit()


def test_preset_combo_index_change_emits_fields_focus_changed(view, qtbot):
    view.preset_type_combo.addItem("other")
    with qtbot.waitSignal(view.fields_focus_changed, timeout=1000):
        view.preset_type_combo.setCurrentIndex(1)


def test_editing_finished_on_preset_value_emits_fields_focus_changed(view, qtbot):
    with qtbot.waitSignal(view.fields_focus_changed, timeout=1000):
        view.preset_value_edit.editingFinished.emit()


# ---------------------------------------------------------------------------
# Add Plot button / plot_clicked signal
# ---------------------------------------------------------------------------


def test_plot_button_label_is_add_plot(view):
    assert view.plot_button.text() == "Add Plot"


def test_hookup_plot_clicked_signal_invokes_callback(view):
    calls = []
    view.hookup_plot_clicked_signal(lambda: calls.append(True))
    view.plot_clicked.emit()
    assert calls == [True]


def test_clicking_plot_button_emits_plot_clicked(view, qtbot):
    with qtbot.waitSignal(view.plot_clicked, timeout=1000):
        qtbot.mouseClick(view.plot_button, Qt.LeftButton)


def test_overplot_button_disabled(view):
    assert not view.overplot_button.isEnabled()


# ---------------------------------------------------------------------------
# Current Plot dropdown / set_plot_options
# ---------------------------------------------------------------------------


def test_set_plot_options_populates_combo(view):
    view.set_plot_options(["run1", "run2"])
    items = [view.current_plot_combo.itemText(i) for i in range(view.current_plot_combo.count())]
    assert items == ["run1", "run2"]


def test_set_plot_options_selects_default_index(view):
    view.set_plot_options(["run1", "run2"], default_index=1)
    assert view.current_plot_combo.currentIndex() == 1


def test_set_plot_options_replaces_previous_items(view):
    view.set_plot_options(["run1", "run2"])
    view.set_plot_options(["run3"])
    items = [view.current_plot_combo.itemText(i) for i in range(view.current_plot_combo.count())]
    assert items == ["run3"]


def test_set_plot_options_does_not_emit_plot_combo_index_changed(view, qtbot):
    received = []
    view.plot_combo_index_changed.connect(received.append)
    view.set_plot_options(["run1", "run2"])
    assert received == []


def test_hookup_plot_combo_changed_signal_invokes_callback(view):
    calls = []
    view.hookup_plot_combo_changed_signal(lambda index: calls.append(index))
    view.set_plot_options(["run1", "run2"])
    view.current_plot_combo.setCurrentIndex(1)
    assert calls == [1]


# ---------------------------------------------------------------------------
# Apply All checkbox
# ---------------------------------------------------------------------------


def test_apply_all_checked_by_default(view):
    assert view.is_apply_all_checked() is True


def test_current_plot_combo_disabled_by_default(view):
    """Apply All is checked by default, so picking one plot to target is initially moot."""
    assert view.current_plot_combo.isEnabled() is False


def test_unchecking_apply_all_enables_plot_combo(view):
    view.apply_all_checkbox.setChecked(False)
    assert view.current_plot_combo.isEnabled() is True


def test_rechecking_apply_all_disables_plot_combo(view):
    view.apply_all_checkbox.setChecked(False)
    view.apply_all_checkbox.setChecked(True)
    assert view.current_plot_combo.isEnabled() is False


def test_is_apply_all_checked_reflects_unchecked_state(view):
    view.apply_all_checkbox.setChecked(False)
    assert view.is_apply_all_checked() is False


def test_axis_and_preset_fields_enabled_by_default(view):
    """Apply All is checked by default, so editing (applied to every focused plot) is available."""
    assert view.x_axis_combo.isEnabled() is True
    assert view.y_axis_combo.isEnabled() is True
    assert view.preset_type_combo.isEnabled() is True
    assert view.preset_channel_combo.isEnabled() is True
    assert view.preset_value_edit.isEnabled() is True


def test_unchecking_apply_all_leaves_axis_and_preset_fields_enabled(view):
    """Apply All off still targets one plot (the active one) - fields stay editable, just narrower in scope."""
    view.apply_all_checkbox.setChecked(False)

    assert view.x_axis_combo.isEnabled() is True
    assert view.y_axis_combo.isEnabled() is True
    assert view.preset_type_combo.isEnabled() is True
    assert view.preset_channel_combo.isEnabled() is True
    assert view.preset_value_edit.isEnabled() is True


# ---------------------------------------------------------------------------
# fit curve rendering
# ---------------------------------------------------------------------------


def make_fit_curve(uuid_val="scan-001", scan_name="my_scan", best_fit=None, components=None) -> FitCurve:
    return FitCurve(
        source_scan_uuid=UUID(value=uuid_val),
        scan_name=scan_name,
        x=[1.0, 2.0, 3.0],
        best_fit=best_fit or [1.1, 2.1, 3.1],
        components=components or {},
    )


def make_fit_curve_with_components(uuid_val="scan-001", **overrides) -> FitCurve:
    components = overrides.pop("components", {"bg_": [0.1, 0.1, 0.1], "peak1_": [1.0, 2.0, 3.0]})
    return make_fit_curve(uuid_val, components=components, **overrides)


def component_lines(view) -> list:
    """Every dashed component line currently on the axes, composite fit curves excluded."""
    return [line for line in view.canvas.axes.lines if line.get_linestyle() == "--"]


def test_append_fit_curve_adds_a_line(view):
    view._append_fit_curve(make_fit_curve())
    assert len(view.canvas.axes.lines) == 1


def test_refitting_a_series_replaces_its_curve_rather_than_stacking_another(view):
    """Performing a fit again on the same data redraws one curve - it doesn't leave the old one behind."""
    view._append_fit_curve(make_fit_curve(best_fit=[1.1, 2.1, 3.1]))
    view._append_fit_curve(make_fit_curve(best_fit=[9.9, 9.9, 9.9]))

    assert len(view.canvas.axes.lines) == 1
    assert list(view.canvas.axes.lines[0].get_ydata()) == [9.9, 9.9, 9.9]


def test_refitting_a_series_keeps_its_curve_the_same_color(view):
    """Removing a line doesn't rewind matplotlib's color cycle - without care a refit would recolor itself."""
    view._append_fit_curve(make_fit_curve())
    original_color = view.canvas.axes.lines[0].get_color()

    view._append_fit_curve(make_fit_curve())
    view._append_fit_curve(make_fit_curve())

    assert view.canvas.axes.lines[0].get_color() == original_color


def test_fit_curves_for_different_series_keep_distinct_colors(view):
    """Pinning a refit's color must not pin *every* curve to it - a second series still gets its own."""
    view._append_fit_curve(make_fit_curve(uuid_val="scan-001", scan_name="scan_one"))
    view._append_fit_curve(make_fit_curve(uuid_val="scan-001", scan_name="scan_one"))
    view._append_fit_curve(make_fit_curve(uuid_val="scan-002", scan_name="scan_two"))

    colors = [line.get_color() for line in view.canvas.axes.lines]
    assert len(set(colors)) == 2


def test_refitting_a_series_does_not_duplicate_its_legend_entry(view):
    view._append_fit_curve(make_fit_curve())
    view._append_fit_curve(make_fit_curve())

    labels = [text.get_text() for text in view.canvas.axes.get_legend().get_texts()]
    assert labels.count("my_scan fit") == 1


def test_fit_curves_for_different_series_are_drawn_side_by_side(view):
    """Only the *same* series' curve is replaced - a second scan's fit still overlays alongside it."""
    view._append_fit_curve(make_fit_curve(uuid_val="scan-001", scan_name="scan_one"))
    view._append_fit_curve(make_fit_curve(uuid_val="scan-002", scan_name="scan_two"))

    assert len(view.canvas.axes.lines) == 2


# ---------------------------------------------------------------------------
# Hide Label
# ---------------------------------------------------------------------------


def plot_one_scan(view, scan_name="my_scan"):
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        scan_name,
        None,
        "qh",
        "en",
        "err",
    )


def test_hide_label_starts_unchecked(view):
    assert view.hide_label_check.isChecked() is False


def test_hide_label_removes_the_legend(view):
    plot_one_scan(view)
    assert view.canvas.axes.get_legend() is not None

    view.hide_label_check.setChecked(True)

    assert view.canvas.axes.get_legend() is None


def test_hide_label_leaves_the_plotted_data_alone(view):
    """Only the legend goes - the curves and their labels stay exactly as they were."""
    plot_one_scan(view)
    view._append_fit_curve(make_fit_curve())
    lines_before = [(line, line.get_label()) for line in view.canvas.axes.lines]

    view.hide_label_check.setChecked(True)

    assert [(line, line.get_label()) for line in view.canvas.axes.lines] == lines_before


def test_unchecking_hide_label_brings_the_legend_back(view):
    plot_one_scan(view)
    view.hide_label_check.setChecked(True)

    view.hide_label_check.setChecked(False)

    assert [text.get_text() for text in view.canvas.axes.get_legend().get_texts()] == ["my_scan"]


def test_hide_label_survives_a_later_plot(view):
    """A new scan must not quietly bring the legend back while the box is still checked."""
    view.hide_label_check.setChecked(True)

    plot_one_scan(view)

    assert view.canvas.axes.get_legend() is None


def test_hide_label_survives_a_later_fit(view):
    view.hide_label_check.setChecked(True)
    plot_one_scan(view)

    view._append_fit_curve(make_fit_curve_with_components())

    assert view.canvas.axes.get_legend() is None


def test_hide_label_survives_toggling_plot_separately(view):
    view.hide_label_check.setChecked(True)
    view._append_fit_curve(make_fit_curve_with_components())

    view._set_fit_components_visible(True)

    assert view.canvas.axes.get_legend() is None


def test_hide_label_on_an_empty_canvas_is_harmless(view):
    view.hide_label_check.setChecked(True)

    assert view.canvas.axes.get_legend() is None


def test_unchecking_hide_label_restores_every_label_drawn_while_hidden(view):
    """Entries added while hidden are not lost - the legend is rebuilt from the artists, not replayed."""
    view.hide_label_check.setChecked(True)
    plot_one_scan(view, "scan_a")
    plot_one_scan(view, "scan_b")

    view.hide_label_check.setChecked(False)

    labels = [text.get_text() for text in view.canvas.axes.get_legend().get_texts()]
    assert labels == ["scan_a", "scan_b"]


# ---------------------------------------------------------------------------
# fit components ("Plot Separately")
# ---------------------------------------------------------------------------


def test_fit_components_are_drawn_as_dashed_lines(view):
    view._set_fit_components_visible(True)
    view._append_fit_curve(make_fit_curve_with_components())

    assert len(component_lines(view)) == 2


def test_fit_components_are_not_drawn_until_plot_separately_is_checked(view):
    view._append_fit_curve(make_fit_curve_with_components())

    assert component_lines(view) == []


def test_set_fit_components_visible_reveals_them_without_a_refit(view):
    """The view already holds the fit's components, so showing them needs no new SyncFitEvent."""
    view._append_fit_curve(make_fit_curve_with_components())

    view._set_fit_components_visible(True)

    assert len(component_lines(view)) == 2


def test_hidden_fit_components_do_not_stretch_the_axes(view):
    """An invisible line still counts toward autoscaling, so hidden components must not be drawn at all."""
    view._append_fit_curve(make_fit_curve_with_components(components={"peak1_": [100.0, 200.0, 300.0]}))

    assert view.canvas.axes.get_ylim()[1] < 100.0


def test_set_fit_components_visible_false_hides_them_again(view):
    view._append_fit_curve(make_fit_curve_with_components())
    view._set_fit_components_visible(True)

    view._set_fit_components_visible(False)

    assert component_lines(view) == []


def test_components_drawn_after_toggling_on_are_shown_immediately(view):
    """A fit performed while the box is already checked must not come up hidden."""
    view._set_fit_components_visible(True)

    view._append_fit_curve(make_fit_curve_with_components())

    assert len(component_lines(view)) == 2


def test_toggling_on_an_empty_canvas_is_harmless(view):
    """Checking the box before anything is plotted must not warn about an empty legend."""
    view._set_fit_components_visible(True)

    assert len(view.canvas.axes.lines) == 0


def test_legend_is_unchanged_while_plot_separately_is_off(view):
    """
    An invisible line still shows up in matplotlib's legend, so the plot has to read exactly
    as it did before components existed - one "<scan> fit" entry, nothing else.
    """
    view._append_fit_curve(make_fit_curve_with_components())

    assert [text.get_text() for text in view.canvas.axes.get_legend().get_texts()] == ["my_scan fit"]


def test_components_join_the_legend_only_once_shown(view):
    view._append_fit_curve(make_fit_curve_with_components())

    view._set_fit_components_visible(True)

    labels = [text.get_text() for text in view.canvas.axes.get_legend().get_texts()]
    assert labels == ["my_scan fit", "my_scan bg", "my_scan peak1"]


def test_components_leave_the_legend_again_when_hidden(view):
    view._append_fit_curve(make_fit_curve_with_components())
    view._set_fit_components_visible(True)

    view._set_fit_components_visible(False)

    assert [text.get_text() for text in view.canvas.axes.get_legend().get_texts()] == ["my_scan fit"]


def test_components_label_is_the_prefix_without_its_trailing_underscore(view):
    view._append_fit_curve(make_fit_curve_with_components())
    view._set_fit_components_visible(True)

    labels = [line.get_label() for line in component_lines(view)]
    assert sorted(labels) == ["my_scan bg", "my_scan peak1"]


def test_refitting_replaces_the_components_rather_than_stacking_them(view):
    view._set_fit_components_visible(True)
    view._append_fit_curve(make_fit_curve_with_components())
    view._append_fit_curve(make_fit_curve_with_components())

    assert len(component_lines(view)) == 2


def test_refitting_keeps_each_component_the_same_color(view):
    view._set_fit_components_visible(True)
    view._append_fit_curve(make_fit_curve_with_components())
    colors_before = {line.get_label(): line.get_color() for line in component_lines(view)}

    view._append_fit_curve(make_fit_curve_with_components())

    assert {line.get_label(): line.get_color() for line in component_lines(view)} == colors_before


def test_refitting_with_fewer_components_drops_the_ones_that_went_away(view):
    """Dropping a peak (or switching the background off) must take its line with it."""
    view._set_fit_components_visible(True)
    view._append_fit_curve(make_fit_curve_with_components())

    view._append_fit_curve(make_fit_curve_with_components(components={"peak1_": [1.0, 2.0, 3.0]}))

    assert [line.get_label() for line in component_lines(view)] == ["my_scan peak1"]


def test_a_fit_with_no_components_draws_only_its_composite_curve(view):
    view._append_fit_curve(make_fit_curve())

    assert component_lines(view) == []
    assert len(view.canvas.axes.lines) == 1


def test_set_fit_components_visible_signal_emits_to_the_handler(view, qtbot):
    view._append_fit_curve(make_fit_curve_with_components())

    with qtbot.waitSignal(view.set_fit_components_visible_signal, timeout=1000):
        view.set_fit_components_visible_signal.emit(True)

    assert len(component_lines(view)) == 2


def test_clear_plot_drops_the_remembered_fit_components(view):
    view._set_fit_components_visible(True)
    view._append_fit_curve(make_fit_curve_with_components())
    view.clear_plot()

    view._append_fit_curve(make_fit_curve_with_components())

    assert len(component_lines(view)) == 2


def test_clear_plot_drops_the_remembered_fit_curves(view):
    """cla() already discarded the lines - a stale handle would blow up the next draw for that series."""
    view._append_fit_curve(make_fit_curve())
    view.clear_plot()

    view._append_fit_curve(make_fit_curve())

    assert len(view.canvas.axes.lines) == 1


def test_append_fit_curve_label_includes_scan_name_and_fit(view):
    view._append_fit_curve(make_fit_curve())
    labels = [line.get_label() for line in view.canvas.axes.lines]
    assert any("my_scan" in lbl and "fit" in lbl for lbl in labels)


def test_append_fit_curve_does_not_add_an_errorbar_container(view):
    """A fit curve is a solid line, not a scatter/errorbar series like append_plot's data points."""
    view._append_fit_curve(make_fit_curve())
    assert len(view.canvas.axes.containers) == 0


def test_append_fit_curve_signal_emits_to_append_fit_curve(view, qtbot):
    with qtbot.waitSignal(view.append_fit_curve_signal, timeout=1000):
        view.append_fit_curve_signal.emit(make_fit_curve())
    assert len(view.canvas.axes.lines) == 1


def test_append_fit_curve_survives_alongside_a_data_series(view):
    """append_plot's errorbar series and the fit curve coexist - neither call clears the other's artists."""
    append_plot(
        view,
        np.array([1.0, 2.0]),
        np.array([3.0, 4.0]),
        np.array([0.0, 0.0]),
        "my_scan",
        None,
        "qh",
        "en",
        "err",
    )
    lines_before = len(view.canvas.axes.lines)

    view._append_fit_curve(make_fit_curve())

    assert len(view.canvas.axes.containers) == 1
    assert len(view.canvas.axes.lines) == lines_before + 1
    labels = [line.get_label() for line in view.canvas.axes.lines]
    assert any("my_scan" in lbl and "fit" in lbl for lbl in labels)


# ---------------------------------------------------------------------------
# one draw path - the canvas depends only on what is shown, not how it got there
# ---------------------------------------------------------------------------


def plot_fit_series(view):
    """Plot the series make_fit_curve's default curves are fit against."""
    add_plots(
        view,
        [
            (
                np.array([1.0, 2.0, 3.0]),
                np.array([1.0, 2.0, 3.0]),
                np.array([0.1, 0.1, 0.1]),
                _series(friendly_name="scan-001"),
            )
        ],
    )


def test_replacing_a_fit_shrinks_the_axes_it_had_stretched(view):
    """Undo of a fit that overshot the data must not leave the axes sized for the overshoot."""
    plot_fit_series(view)
    view._append_fit_curve(make_fit_curve(best_fit=[1.0, 500.0, 3.0]))

    view._append_fit_curve(make_fit_curve(best_fit=[1.1, 2.1, 3.1]))

    assert view.canvas.axes.get_ylim()[1] < 10.0


def test_a_replaced_fit_draws_the_same_limits_as_one_focused_fresh(view, qtbot):
    """Undo/refit and reselecting the fit must land on the same canvas."""
    plot_fit_series(view)
    view._append_fit_curve(make_fit_curve(best_fit=[1.0, 500.0, 3.0]))
    view._append_fit_curve(make_fit_curve(best_fit=[1.1, 2.1, 3.1]))
    replaced = (view.canvas.axes.get_xlim(), view.canvas.axes.get_ylim())

    fresh = Plot1DView()
    qtbot.addWidget(fresh)
    plot_fit_series(fresh)
    fresh._append_fit_curve(make_fit_curve(best_fit=[1.1, 2.1, 3.1]))

    assert replaced == (fresh.canvas.axes.get_xlim(), fresh.canvas.axes.get_ylim())


def test_a_users_zoom_survives_a_refit(view):
    """Judging a fit means zooming into its detail - a refit must not throw that view away."""
    plot_fit_series(view)
    view._append_fit_curve(make_fit_curve())
    view.canvas.axes.set_xlim(1.5, 2.5)  # what pan/zoom does: set limits, autoscaling off
    view.canvas.axes.set_ylim(1.8, 2.2)

    view._append_fit_curve(make_fit_curve(best_fit=[1.0, 500.0, 3.0]))

    assert view.canvas.axes.get_xlim() == (1.5, 2.5)
    assert view.canvas.axes.get_ylim() == (1.8, 2.2)


def test_a_users_zoom_does_not_outlive_a_new_focus(view):
    plot_fit_series(view)
    view.canvas.axes.set_xlim(1.5, 2.5)

    view._render_plots([(np.array([100.0, 200.0]), np.array([0.0, 1.0]), np.array([0.0, 0.0]), _series())])

    assert view.canvas.axes.get_xlim()[0] < 100.0 < 200.0 < view.canvas.axes.get_xlim()[1]


def test_a_fit_is_drawn_in_its_own_series_color(view):
    plot_fit_series(view)
    view._append_fit_curve(make_fit_curve())

    (container,) = view.canvas.axes.containers
    (fit_line,) = [line for line in view.canvas.axes.lines if line.get_label() == "my_scan fit"]
    assert container.lines[0].get_color() == fit_line.get_color()


# ---------------------------------------------------------------------------
# expanded wildcard channels on the canvas
# ---------------------------------------------------------------------------


def add_expanded_channels(view, channels, scan_name="scan1", y_name="detector*", normalized_by="monitor*"):
    """Draw the curves one wildcard series expands into, as the presenter hands them over."""
    resolved = []
    for index, (y_channel, norm_channel) in enumerate(channels):
        series = _series(scan_name=scan_name, y_name=y_name, normalized_by=normalized_by).model_copy(
            update={"y_channel": y_channel, "normalized_by_channel": norm_channel}
        )
        resolved.append(
            (
                np.array([1.0, 2.0, 3.0]),
                np.array([1.0, 2.0, 3.0]) + index,
                np.array([0.1, 0.1, 0.1]),
                series,
            )
        )
    add_plots(view, resolved)


def test_expanded_channels_of_one_scan_each_get_their_own_color(view):
    """Curves off one wildcard share a scan, so the per-scan color would make them one blur."""
    add_expanded_channels(view, [("detector_1", "monitor_1"), ("detector_2", "monitor_2")])

    colors = [container[0].get_color() for container in view.canvas.axes.containers]
    assert len(set(colors)) == 2


def test_expanded_channels_are_labelled_by_y_axis_over_preset_channel(view):
    add_expanded_channels(view, [("detector_1", "monitor_1"), ("detector_2", "monitor_2")])

    labels = [line.get_label() for line in view.canvas.axes.get_legend_handles_labels()[0]]
    assert labels == ["scan1 detector_1/monitor_1", "scan1 detector_2/monitor_2"]


def test_expanded_channels_keep_the_axis_label_the_user_typed(view):
    add_expanded_channels(view, [("detector_1", "monitor_1"), ("detector_2", "monitor_2")])

    assert view.canvas.axes.get_ylabel() == "detector* / monitor*"


def test_a_fit_on_a_scan_drawn_as_expanded_channels_still_renders(view):
    add_expanded_channels(view, [("detector_1", None), ("detector_2", None)], normalized_by=None)
    view._append_fit_curve(make_fit_curve(uuid_val="scan1"))

    assert [line.get_label() for line in view.canvas.axes.lines if line.get_label() == "my_scan fit"]


# ---------------------------------------------------------------------------
# 2D histogram map
# ---------------------------------------------------------------------------


def _meshes(view):
    return [c for c in view.canvas.axes.collections if isinstance(c, QuadMesh)]


def test_render_histogram_draws_a_colour_mesh_with_a_colorbar(view):
    view._render_histogram(make_histogram())

    (mesh,) = _meshes(view)
    # pcolormesh takes the grid transposed, rows along y.
    np.testing.assert_array_equal(mesh.get_array().reshape(2, 2), np.array([[4.0, np.nan], [np.nan, 9.0]]).T)
    assert len(view.canvas.figure.axes) == 2
    assert view.canvas.figure.axes[1].get_ylabel() == "detector / monitor"


def test_render_histogram_labels_the_map_axes_and_title(view):
    view._render_histogram(make_histogram())

    ax = view.canvas.axes
    assert (ax.get_xlabel(), ax.get_ylabel()) == ("qh", "en")
    assert ax.get_title() == "scan1+scan2_hist_normmonitor"


def test_hide_label_drops_the_map_title(view):
    view._render_histogram(make_histogram())

    view.hide_label_check.setChecked(True)

    assert view.canvas.axes.get_title() == ""
    assert len(_meshes(view)) == 1


def test_a_new_selection_clears_the_map_and_its_colorbar(view):
    view._render_histogram(make_histogram())

    view._render_plots([])

    assert _meshes(view) == []
    assert view.canvas.figure.axes == [view.canvas.axes]


def test_rendering_a_second_map_keeps_one_colorbar(view):
    view._render_histogram(make_histogram())
    view._render_histogram(make_histogram("hist-002"))

    assert len(_meshes(view)) == 1
    assert len(view.canvas.figure.axes) == 2


def test_a_map_takes_the_canvas_over_1d_series(view):
    view._render_histogram(make_histogram())

    append_plot(view, [1, 2], [3, 4], [0.1, 0.1], "scan1", None, "qh", "detector", "err")

    assert len(_meshes(view)) == 1
    assert len(view.canvas.axes.lines) == 0
    assert view.canvas.axes.containers == []


def test_clear_histogram_drops_the_map_and_redraws_the_1d_series(view):
    append_plot(view, [1, 2], [3, 4], [0.1, 0.1], "scan1", None, "qh", "detector", "err")
    view._render_histogram(make_histogram())

    view._clear_histogram()

    assert _meshes(view) == []
    assert view.canvas.figure.axes == [view.canvas.axes]
    assert len(view.canvas.axes.containers) == 1


# ---------------------------------------------------------------------------
# Group fit summaries
# ---------------------------------------------------------------------------


def make_fit_summary(uuid_val="summary-001", name="peak1 center vs temp", y_err=0.1) -> FitSummary:
    points = [
        FitSummaryPoint(source_scan_uuid=UUID(value=f"s{i}"), scan_name=f"s{i}", x=t, x_err=0.5, y=c, y_err=y_err)
        for i, (t, c) in enumerate(((10.0, 1.0), (20.0, 1.5), (30.0, 2.0)))
    ]
    return FitSummary(uuid=UUID(value=uuid_val), name=name, x_label="temp", y_label="peak1 center", points=points)


def test_fit_summary_draws_its_points_with_both_error_bars(view):
    view._add_fit_summaries([make_fit_summary()])

    ax = view.canvas.axes
    container = ax.containers[0]
    np.testing.assert_allclose(container.lines[0].get_xdata(), [10.0, 20.0, 30.0])
    np.testing.assert_allclose(container.lines[0].get_ydata(), [1.0, 1.5, 2.0])
    assert container.has_xerr and container.has_yerr
    assert (ax.get_xlabel(), ax.get_ylabel()) == ("temp", "peak1 center")
    assert [text.get_text() for text in ax.get_legend().get_texts()] == ["peak1 center vs temp"]


def test_fit_summary_without_uncertainty_still_draws(view):
    view._add_fit_summaries([make_fit_summary(y_err=None)])

    np.testing.assert_allclose(view.canvas.axes.containers[0].lines[0].get_ydata(), [1.0, 1.5, 2.0])


def test_fit_summaries_overlay_in_their_own_colors(view):
    view._add_fit_summaries([make_fit_summary(), make_fit_summary("summary-002", name="other")])

    lines = [container.lines[0] for container in view.canvas.axes.containers]
    assert len(lines) == 2
    assert lines[0].get_color() != lines[1].get_color()


def test_fit_summary_takes_the_canvas_from_1d_series(view):
    append_plot(view, [1.0, 2.0], [3.0, 4.0], [0.1, 0.1], "scan-a", None, "qh", "detector", "error")

    view._add_fit_summaries([make_fit_summary()])

    assert len(view.canvas.axes.containers) == 1
    assert view.canvas.axes.get_xlabel() == "temp"


def test_removing_the_last_summary_redraws_the_1d_series(view):
    append_plot(view, [1.0, 2.0], [3.0, 4.0], [0.1, 0.1], "scan-a", None, "qh", "detector", "error")
    view._add_fit_summaries([make_fit_summary()])

    view._remove_fit_summary(UUID(value="summary-001"))

    assert view._summaries == []
    assert view.canvas.axes.get_xlabel() == "qh"


def test_clearing_the_focus_drops_the_summaries(view):
    view._add_fit_summaries([make_fit_summary()])

    view._render_plots([])

    assert view._summaries == []
    assert view.canvas.axes.containers == []


def test_fit_summary_points_are_not_connected(view):
    view._add_fit_summaries([make_fit_summary()])

    assert view.canvas.axes.containers[0].lines[0].get_linestyle() == "None"


def test_title_edit_emits_its_stripped_text_on_editing_finished(view):
    received = []
    view.title_changed.connect(received.append)

    view.title_edit.setText("  samplename ")
    view.title_edit.editingFinished.emit()

    assert received == ["samplename"]


def test_title_edit_does_not_re_emit_unchanged_text(view):
    received = []
    view.title_changed.connect(received.append)

    view.title_edit.setText("samplename")
    view.title_edit.editingFinished.emit()
    view.title_edit.editingFinished.emit()
    view.title_edit.setText("")
    view.title_edit.editingFinished.emit()

    assert received == ["samplename", ""]


def test_title_edit_is_not_a_plot_field(view):
    received = []
    view.fields_focus_changed.connect(lambda: received.append(True))

    view.title_edit.setText("samplename")
    view.title_edit.editingFinished.emit()

    assert received == []
