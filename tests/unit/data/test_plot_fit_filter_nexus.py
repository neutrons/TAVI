"""Tests for the models that only point at scans - plots, fits and filters - saving themselves to NeXus."""

import math

import h5py
import pytest

from tavi.library.data.enum.filter_operator import FilterOperator
from tavi.library.data.enum.filter_scope import FilterScope
from tavi.library.data.filter import FilterCriterion, ScanFilter
from tavi.library.data.fit_entry import (
    FitEntry,
    FitMember,
    FitResultSummary,
    FitSummary,
    FitSummaryPoint,
    ParamField,
    PeakField,
    PeakResult,
)
from tavi.library.data.nexus_io import make_group
from tavi.library.data.plot import Plot, PlotSeries
from tavi.library.data.scan import UUID


def make_series(uuid_val="scan-001") -> PlotSeries:
    """A detector-vs-qh series of one scan, normalized by monitor."""
    return PlotSeries(
        source_scan_uuid=UUID(value=uuid_val),
        scan_name="scan0001",
        friendly_name="scan0001",
        normalized_by="monitor",
        normalized_by_value=1000.0,
        x_name="qh",
        y_name="detector",
        error_name="detector_err",
    )


def make_plot() -> Plot:
    """A renamed two-series plot with a fit overlaid."""
    return Plot(series=[make_series("scan-001"), make_series("scan-002")], fits=[UUID(value="fit-1")], name="mine")


def make_param(value="1") -> ParamField:
    """One parameter row as the panel holds it, raw text."""
    return ParamField(value=value, fixed=False, minimum="", maximum="10")


def make_fit_entry(chi_squared=1.2) -> FitEntry:
    """A one-member Gaussian fit with its result."""
    member = FitMember(
        range_min="0.5",
        range_max="2.5",
        background="Linear",
        background_constant=make_param("0"),
        peaks=[PeakField(shape="Gaussian", amplitude=make_param(), center=make_param("1.5"), fwhm=make_param("0.1"))],
        series=make_series(),
        result=FitResultSummary(
            reduced_chi_squared=chi_squared,
            peaks=[PeakResult(amplitude=10.0, amplitude_err=0.5, center=1.5, center_err=0.01, fwhm=0.1)],
            background_constant=2.0,
        ),
    )
    return FitEntry(name="fit", members=[member])


def make_fit_summary() -> FitSummary:
    """A peak-centre-vs-temperature trend over two scans, one without an uncertainty."""
    return FitSummary(
        name="center vs temp",
        x_label="temp",
        y_label="peak1 center",
        points=[
            FitSummaryPoint(source_scan_uuid=UUID(value="scan-001"), scan_name="a", x=10.0, x_err=0.1, y=1.5),
            FitSummaryPoint(
                source_scan_uuid=UUID(value="scan-002"), scan_name="b", x=20.0, x_err=0.2, y=1.6, y_err=0.01
            ),
        ],
    )


def make_filter() -> ScanFilter:
    """A two-criterion filter matching any of them."""
    return ScanFilter(
        name="hot",
        criteria=[
            FilterCriterion(scope=FilterScope.META, key="sample", operator=FilterOperator.IS, value="MnO"),
            FilterCriterion(scope=FilterScope.COLUMN_FULL, key="temp", operator=FilterOperator.GREATER, value="100"),
        ],
        criteria_union=False,
    )


@pytest.fixture
def group():
    """An empty group in an in-memory file, as ``TaviData.save_nexus`` hands each item."""
    with h5py.File("in-memory", "w", driver="core", backing_store=False, track_order=True) as root:
        yield make_group(root, "item")


@pytest.mark.parametrize("make", [make_plot, make_fit_entry, make_fit_summary, make_filter])
def test_item_round_trips(group, make):
    item = make()

    item.to_nexus(group)

    assert type(item).from_nexus(group) == item


@pytest.mark.parametrize("make", [make_plot, make_fit_entry, make_fit_summary, make_filter])
def test_item_names_its_uuid_and_classes(group, make):
    item = make()

    item.to_nexus(group)

    assert group.attrs["NX_class"] == "NXcollection"
    assert group.attrs["uuid"] == item.uuid.value
    assert group.attrs["tavi_class"] == type(item).__name__


def test_fit_with_a_nan_chi_squared_round_trips(group):
    fit = make_fit_entry(chi_squared=math.nan)

    fit.to_nexus(group)

    restored = FitEntry.from_nexus(group)
    assert math.isnan(restored.members[0].result.reduced_chi_squared)
