"""Tests for the recipe a combination records on its result, and for rerunning and serializing that result."""

import json

import numpy as np
import pytest
from pydantic import ValidationError

from tavi.backend.model.combine_model import ops_for
from tavi.library.data.algorithms.histogram import Histogram
from tavi.library.data.combine import CombineOps
from tavi.library.data.combine_recipe import (
    AppendSettings,
    CombineRecipe,
    CombineSource,
    EqualStepSettings,
    HistogramSettings,
    ToleranceSettings,
    sources_in_order,
)
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.enum.scan_dimension import ScanDimension
from tavi.library.data.normalization import Normalization
from tavi.library.data.scan import (
    UUID,
    HistogramData,
    ProcessedScan,
    Provenance,
    RawScan,
    ScanData,
    ScanMetadata,
    TaviMetadata,
)
from tavi.library.data.tavi_data import TaviData

COLUMNS = ["qh", "detector", "monitor"]
HISTOGRAM_COLUMNS = ["qh", "en", "detector", "monitor"]


def make_raw_scan(uuid_val="scan-001", name="scan0001", qh=None, en=None, detector=None) -> RawScan:
    """A raw scan carrying an x, a second map axis, raw counts and a monitor."""
    qh = qh if qh is not None else [1.0, 1.4, 2.1]
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(
            data={
                "qh": qh,
                "en": en if en is not None else [0.0] * len(qh),
                "detector": detector if detector is not None else [10.0, 20.0, 30.0][: len(qh)],
                "monitor": [1000.0] * len(qh),
            }
        ),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(
            default_axis=("qh", "detector"),
            friendly_name=name,
            friendly_path="/IPTS-1",
            normalization=Normalization(column="time", value=10),
        ),
        prov=Provenance(raw_file=f"{name}.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_tavi_data(*scans: RawScan) -> TaviData:
    """Put scans in the pool the ops resolve uuids against."""
    return TaviData(raw_scans={scan.uuid: scan for scan in scans})


def make_two_scans() -> tuple[TaviData, list[UUID]]:
    """Two raw scans over overlapping qh, so a rebin has something to merge."""
    first = make_raw_scan("scan-001", "scan0001", qh=[1.0, 2.0], en=[0.0, 1.0], detector=[10.0, 20.0])
    second = make_raw_scan("scan-002", "scan0002", qh=[1.02, 3.0], en=[0.0, 1.0], detector=[30.0, 40.0])
    return make_tavi_data(first, second), [first.uuid, second.uuid]


# --- what each mode records -------------------------------------------------------------


def test_append_records_its_origins_columns_and_mode():
    tavi_data, uuids = make_two_scans()

    result = CombineOps(tavi_data, uuids, ["qh", "detector"]).exec()

    assert result.recipe == CombineRecipe(
        sources=sources_in_order(uuids), columns=["qh", "detector"], settings=AppendSettings()
    )
    assert result.recipe.mode is RebinMode.NONE
    assert not result.recipe.is_2d


def test_tolerance_rebin_records_its_tolerance_and_normalization():
    tavi_data, uuids = make_two_scans()

    result = CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", tol=0.1, multiplication=1e4).exec()

    assert result.recipe.columns == COLUMNS
    assert result.recipe.settings == ToleranceSettings(tol=0.1)
    assert result.tavimeta.normalization == Normalization(column="monitor", value=1e4)


def test_equal_step_rebin_records_its_grid_as_given():
    tavi_data, uuids = make_two_scans()

    result = CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", step=0.5, start=0.75).exec()

    assert result.recipe.settings == EqualStepSettings(step=0.5, start=0.75, finish=None)
    assert result.tavimeta.normalization == Normalization(column="monitor")


def test_histogram_records_the_edges_it_laid_rather_than_the_bin_count_it_was_given():
    tavi_data, uuids = make_two_scans()

    result = Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[2, 2], multiplication=10).exec()

    settings = result.recipe.settings
    assert isinstance(settings, HistogramSettings)
    assert settings.x_edges == pytest.approx(result.x_edges.tolist())
    assert settings.y_edges == pytest.approx(result.y_edges.tolist())
    assert result.tavimeta.normalization == Normalization(column="monitor", value=10)
    assert result.recipe.columns == HISTOGRAM_COLUMNS
    assert result.recipe.is_2d


def test_histogram_keeps_the_summed_norm_apart_from_its_normalization():
    tavi_data, uuids = make_two_scans()

    result = Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[2, 2]).exec()

    assert result.tavimeta.normalization == Normalization(column="monitor")
    assert result.norm_sums.shape == result.intensity.shape


# --- rerunning a recipe ------------------------------------------------------------------


@pytest.mark.parametrize(
    "ops_args",
    [
        dict(columns=["qh", "detector"]),
        dict(columns=COLUMNS, norm="monitor", tol=0.1, multiplication=1e4),
        dict(columns=COLUMNS, norm="monitor", step=0.5),
        dict(columns=COLUMNS, norm="monitor", step=0.5, start=0.5, finish=3.5, multiplication=2),
    ],
    ids=["append", "tolerance", "equal_step", "equal_step_with_edges"],
)
def test_rerunning_a_1d_recipe_reproduces_the_result(ops_args):
    tavi_data, uuids = make_two_scans()
    columns = ops_args.pop("columns")
    original = CombineOps(tavi_data, uuids, columns, **ops_args).exec()

    rerun = ops_for(tavi_data, original.recipe, original.tavimeta.normalization).exec()

    assert rerun.uuid != original.uuid
    assert rerun.data == original.data
    assert rerun.tavimeta == original.tavimeta
    assert rerun.recipe == original.recipe


def test_rerunning_a_histogram_recipe_reproduces_the_map():
    tavi_data, uuids = make_two_scans()
    original = Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, multiplication=10).exec()

    rerun = ops_for(tavi_data, original.recipe, original.tavimeta.normalization).exec()

    assert isinstance(rerun, HistogramData)
    np.testing.assert_array_equal(rerun.x_edges, original.x_edges)
    np.testing.assert_array_equal(rerun.y_edges, original.y_edges)
    np.testing.assert_array_equal(rerun.intensity, original.intensity)
    np.testing.assert_array_equal(rerun.error, original.error)
    np.testing.assert_array_equal(rerun.norm_sums, original.norm_sums)
    assert rerun.recipe == original.recipe


def test_rerunning_a_rebin_without_its_normalization_is_refused():
    tavi_data, uuids = make_two_scans()
    original = CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", tol=0.1).exec()

    with pytest.raises(ValueError, match="needs a normalization"):
        ops_for(tavi_data, original.recipe, None)


def test_an_append_refuses_a_normalization():
    tavi_data, uuids = make_two_scans()
    original = CombineOps(tavi_data, uuids, ["qh", "detector"]).exec()

    with pytest.raises(ValueError, match="applies no normalization"):
        ops_for(tavi_data, original.recipe, Normalization(column="monitor"))


# --- JSON --------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "settings",
    [
        AppendSettings(),
        ToleranceSettings(tol=0.1),
        EqualStepSettings(step=0.5, start=None, finish=2.0),
        HistogramSettings(x_edges=[0.0, 1.0], y_edges=[0.0, 0.5, 1.0]),
    ],
    ids=["append", "tolerance", "equal_step", "histogram"],
)
def test_recipe_round_trips_through_json_as_its_own_mode(settings):
    recipe = CombineRecipe(
        sources=sources_in_order([UUID(value="a"), UUID(value="b")]), columns=COLUMNS, settings=settings
    )

    restored = CombineRecipe.model_validate_json(recipe.model_dump_json())

    assert restored == recipe
    assert type(restored.settings) is type(settings)


def test_processed_scan_round_trips_through_json():
    tavi_data, uuids = make_two_scans()
    original = CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", tol=0.1).exec()

    restored = ProcessedScan.model_validate_json(original.model_dump_json())

    assert restored == original
    assert list(restored.prov.contributing_scans) == uuids


def test_histogram_round_trips_through_json_keeping_empty_bins_nan():
    tavi_data, uuids = make_two_scans()
    original = Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[3, 2]).exec()
    assert np.isnan(original.intensity).any()

    restored = HistogramData.model_validate_json(original.model_dump_json())

    for grid in ("x_edges", "y_edges", "x_centers", "y_centers", "intensity", "error", "counts", "norm_sums"):
        np.testing.assert_array_equal(getattr(restored, grid), getattr(original, grid))
    assert restored.counts.dtype.kind == "i"
    assert restored.recipe == original.recipe
    assert restored.tavimeta == original.tavimeta


def test_tavi_data_round_trips_its_raw_and_processed_scans_through_json():
    tavi_data, uuids = make_two_scans()
    for result in (
        CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", step=0.5).exec(),
        Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[2, 2]).exec(),
    ):
        tavi_data.processed_scans[result.uuid] = result

    restored = TaviData.model_validate_json(tavi_data.model_dump_json())

    assert restored.raw_scans == tavi_data.raw_scans
    assert list(restored.processed_scans) == list(tavi_data.processed_scans)
    assert [type(scan) for scan in restored.processed_scans.values()] == [ProcessedScan, HistogramData]


# --- dimension ---------------------------------------------------------------------------


def test_processed_scans_name_their_dimension_on_disk():
    tavi_data, uuids = make_two_scans()
    scan = CombineOps(tavi_data, uuids, COLUMNS, norm="monitor", step=0.5).exec()
    histogram = Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[2, 2]).exec()

    assert json.loads(scan.model_dump_json())["dimension"] == "1d"
    assert json.loads(histogram.model_dump_json())["dimension"] == "2d"
    assert scan.recipe.dimension is ScanDimension.ONE_D
    assert histogram.recipe.dimension is ScanDimension.TWO_D


def test_a_histogram_is_a_processed_scan():
    tavi_data, uuids = make_two_scans()

    assert isinstance(Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[2, 2]).exec(), ProcessedScan)


def test_tavi_data_loads_each_processed_scan_by_its_stored_dimension():
    tavi_data, uuids = make_two_scans()
    histogram = Histogram(tavi_data, uuids, HISTOGRAM_COLUMNS, bins=[2, 2]).exec()
    tavi_data.processed_scans[histogram.uuid] = histogram
    stored = json.loads(tavi_data.model_dump_json())
    stored["processed_scans"][histogram.uuid.value]["dimension"] = "1d"

    # told apart by the tag, not by the fields: a map relabelled 1d is refused rather than
    # silently read as a ProcessedScan with its grids dropped.
    with pytest.raises(ValidationError):
        TaviData.model_validate(stored)


def test_a_processed_scan_refuses_a_recipe_of_the_other_dimension():
    tavi_data, uuids = make_two_scans()
    scan = CombineOps(tavi_data, uuids, ["qh", "detector"]).exec()
    histogram_recipe = CombineRecipe(
        sources=sources_in_order(uuids),
        columns=HISTOGRAM_COLUMNS,
        settings=HistogramSettings(x_edges=[0.0, 1.0], y_edges=[0.0, 1.0]),
    )

    with pytest.raises(ValidationError, match="1d processed scan cannot carry a 2d"):
        ProcessedScan(
            uuid=scan.uuid,
            data=scan.data,
            metadata=scan.metadata,
            tavimeta=scan.tavimeta,
            prov=scan.prov,
            recipe=histogram_recipe,
        )


def test_settings_refuse_another_modes_tag():
    with pytest.raises(ValidationError, match="mode"):
        ToleranceSettings(mode=RebinMode.EQUAL_STEP, tol=0.1)


def test_a_processed_scan_refuses_the_2d_tag():
    tavi_data, uuids = make_two_scans()
    scan = CombineOps(tavi_data, uuids, ["qh", "detector"]).exec()

    with pytest.raises(ValidationError, match="dimension"):
        ProcessedScan(**{**dict(scan), "dimension": ScanDimension.TWO_D})


def test_the_dimension_tag_cannot_be_reassigned():
    tavi_data, uuids = make_two_scans()
    scan = CombineOps(tavi_data, uuids, ["qh", "detector"]).exec()

    with pytest.raises(ValidationError):
        scan.dimension = ScanDimension.TWO_D


def test_a_recipe_without_a_mode_tag_is_refused():
    with pytest.raises(ValidationError):
        CombineRecipe.model_validate({"sources": [], "columns": [], "settings": {"tol": 0.1}})


# --- order -------------------------------------------------------------------------------


def test_each_source_states_its_order_on_disk():
    tavi_data, uuids = make_two_scans()
    result = CombineOps(tavi_data, uuids, ["qh", "detector"]).exec()

    stored = json.loads(result.model_dump_json())["recipe"]["sources"]

    assert stored == [{"order": 0, "uuid": uuids[0].value}, {"order": 1, "uuid": uuids[1].value}]


def test_sources_are_read_by_their_order_not_their_place_in_the_list():
    first, second = UUID(value="a"), UUID(value="b")

    recipe = CombineRecipe(
        sources=[CombineSource(order=1, uuid=second), CombineSource(order=0, uuid=first)],
        columns=["qh", "detector"],
        settings=AppendSettings(),
    )

    assert recipe.source_scan_uuids == [first, second]


def test_rerunning_follows_the_stated_order():
    tavi_data, uuids = make_two_scans()
    reversed_order = CombineRecipe(
        sources=[CombineSource(order=0, uuid=uuids[1]), CombineSource(order=1, uuid=uuids[0])],
        columns=["qh", "detector"],
        settings=AppendSettings(),
    )

    result = ops_for(tavi_data, reversed_order, None).exec()

    assert result.data.data["qh"] == [1.02, 3.0, 1.0, 2.0]
    assert result.tavimeta.friendly_name == "scan0002+scan0001"


@pytest.mark.parametrize("orders", [[0, 2], [1, 2], [0, 0]], ids=["gap", "not_from_zero", "repeat"])
def test_orders_must_count_up_from_zero_once_each(orders):
    with pytest.raises(ValidationError, match="orders must be 0 to 1"):
        CombineRecipe(
            sources=[CombineSource(order=order, uuid=UUID(value=str(order))) for order in orders],
            columns=["qh", "detector"],
            settings=AppendSettings(),
        )
