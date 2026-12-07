"""Tests for CombineRequest: what pydantic refuses as a combination request is built."""

import math

import pytest
from pydantic import ValidationError

from tavi.library.data.combine_recipe import AppendSettings, HistogramSettings, ToleranceSettings
from tavi.library.data.combine_request import (
    REQUEST_CATEGORY,
    AxisGrid,
    CombineRequest,
    EqualStepRequest,
    HistogramGridRequest,
    ToleranceRequest,
)
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.normalization import Normalization
from tavi.library.data.scan import UUID

MONITOR = Normalization(column="monitor")


def make_request(**overrides) -> CombineRequest:
    """A request for one scan, appended, unless overridden."""
    defaults = dict(source_scan_uuids=[UUID(value="scan-001")], x_axis="qh", y_axis="detector")
    defaults.update(overrides)
    return CombineRequest(**defaults)


def test_a_request_defaults_to_an_append():
    request = make_request()

    assert request.settings == AppendSettings()
    assert request.rebin_mode is RebinMode.NONE


def test_axis_names_are_trimmed():
    request = make_request(x_axis=" qh ", y_axis="detector\t")

    assert (request.x_axis, request.y_axis) == ("qh", "detector")


@pytest.mark.parametrize("axis", ["x_axis", "y_axis"])
def test_a_blank_axis_is_refused(axis):
    with pytest.raises(ValidationError, match=axis):
        make_request(**{axis: "  "})


def test_a_request_needs_at_least_one_scan():
    with pytest.raises(ValidationError, match="source_scan_uuids"):
        make_request(source_scan_uuids=[])


def test_the_mode_is_read_from_the_settings():
    request = make_request(settings=ToleranceRequest(tol=0.1, normalization=MONITOR))

    assert request.rebin_mode is RebinMode.TOLERANCE


@pytest.mark.parametrize("tol", [0, -0.1, math.nan, math.inf])
def test_a_tolerance_must_be_positive_and_finite(tol):
    with pytest.raises(ValidationError, match="tol"):
        ToleranceRequest(tol=tol, normalization=MONITOR)


@pytest.mark.parametrize("step", [0, -1, math.nan])
def test_a_step_must_be_positive_and_finite(step):
    with pytest.raises(ValidationError, match="step"):
        EqualStepRequest(step=step, normalization=MONITOR)


def test_a_step_is_required():
    with pytest.raises(ValidationError, match="step"):
        EqualStepRequest(step=None, normalization=MONITOR)


def test_equal_step_stop_must_lie_above_start():
    with pytest.raises(ValidationError, match="Stop must be greater than Start"):
        EqualStepRequest(step=0.1, start=2.0, finish=2.0, normalization=MONITOR)


def test_equal_step_edges_may_each_be_left_out():
    settings = EqualStepRequest(step=0.1, finish=2.0, normalization=MONITOR)

    assert (settings.start, settings.finish) == (None, 2.0)


def test_a_rebin_needs_a_normalization_column():
    with pytest.raises(ValidationError, match="normalization column"):
        ToleranceRequest(tol=0.1, normalization=Normalization(column="  "))


def test_a_rebin_normalization_column_is_trimmed():
    settings = ToleranceRequest(tol=0.1, normalization=Normalization(column=" mcu ", value=10))

    assert settings.normalization == Normalization(column="mcu", value=10)


@pytest.mark.parametrize("value", [0, -10, math.inf])
def test_a_rebin_multiplication_must_be_positive_and_finite(value):
    with pytest.raises(ValidationError, match="Multiplication"):
        ToleranceRequest(tol=0.1, normalization=Normalization(column="monitor", value=value))


def test_a_raw_scan_normalization_may_still_be_blank_or_zero():
    """Only a rebin's weighting is constrained; a loader's preset is whatever the file says."""
    assert Normalization(column="", value=0).value == 0


def test_an_axis_grid_may_be_left_wholly_blank():
    assert AxisGrid() == AxisGrid(start=None, stop=None, step=None)


def test_an_axis_grid_stop_must_lie_above_start():
    with pytest.raises(ValidationError, match="Stop must be greater than Start"):
        AxisGrid(start=1.0, stop=0.5)


def test_an_axis_grid_step_must_be_positive():
    with pytest.raises(ValidationError, match="step"):
        AxisGrid(step=0)


def test_a_histogram_needs_a_z_axis():
    with pytest.raises(ValidationError, match="z_axis"):
        HistogramGridRequest(z_axis=" ", normalization=MONITOR)


def test_a_histogram_request_names_its_mode():
    request = make_request(settings=HistogramGridRequest(z_axis="detector", normalization=MONITOR))

    assert request.rebin_mode is RebinMode.HISTOGRAM


def test_a_request_round_trips_through_json_as_its_own_mode():
    request = make_request(
        settings=HistogramGridRequest(z_axis="detector", normalization=MONITOR, x=AxisGrid(step=0.5))
    )

    assert CombineRequest.model_validate_json(request.model_dump_json()) == request


def test_recorded_histogram_edges_must_bound_bins():
    with pytest.raises(ValidationError, match="strictly increasing"):
        HistogramSettings(x_edges=[0.0, 0.0, 1.0], y_edges=[0.0, 1.0])


def test_a_recipe_loaded_from_disk_is_held_to_the_same_rules():
    with pytest.raises(ValidationError):
        ToleranceSettings.model_validate_json('{"mode": "tolerance", "tol": 0}')


# --- as metadata -------------------------------------------------------------------------


def test_as_metadata_records_every_value_of_a_tolerance_request():
    request = make_request(settings=ToleranceRequest(tol=0.1, normalization=Normalization(column="monitor", value=10)))

    metadata = request.as_metadata(["HB1A_scan0001"])

    assert metadata.data == {
        "source_scan_uuids": ["scan-001"],
        "source_scan_names": ["HB1A_scan0001"],
        "x_axis": "qh",
        "y_axis": "detector",
        "mode": "tolerance",
        "tol": 0.1,
        "normalization.column": "monitor",
        "normalization.value": 10.0,
    }
    assert metadata.categories == {REQUEST_CATEGORY: list(metadata.data)}


def test_as_metadata_keeps_a_histograms_blank_grid_values():
    request = make_request(
        x_axis="qh",
        y_axis="en",
        settings=HistogramGridRequest(z_axis="detector", normalization=MONITOR, x=AxisGrid(start=0.5, step=1.0)),
    )

    data = request.as_metadata(["HB1A_scan0001"]).data

    assert data["z_axis"] == "detector"
    assert (data["x.start"], data["x.stop"], data["x.step"]) == (0.5, None, 1.0)
    assert (data["y.start"], data["y.stop"], data["y.step"]) == (None, None, None)


def test_as_metadata_needs_one_name_per_source():
    with pytest.raises(ValueError, match="one name per source scan"):
        make_request().as_metadata([])
