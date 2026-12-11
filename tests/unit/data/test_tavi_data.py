"""Tests for TaviData."""

import pytest

from tavi.library.data.combine_recipe import AppendSettings, CombineRecipe
from tavi.library.data.enum.filter_operator import FilterOperator
from tavi.library.data.enum.filter_scope import FilterScope
from tavi.library.data.filter import FilterCriterion, ScanFilter
from tavi.library.data.fit_entry import FitEntry, FitMember, FitSummary, FitSummaryPoint, ParamField, PeakField
from tavi.library.data.plot import Plot, PlotSeries
from tavi.library.data.scan import UUID, ProcessedScan, Provenance, RawScan, ScanData, ScanMetadata, TaviMetadata
from tavi.library.data.tavi_data import TaviData


def make_raw_scan(uuid_val="scan-001") -> RawScan:
    return RawScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0], "en": [2.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(default_axis=("qh", "en"), friendly_name="test_scan", friendly_path="/exp1"),
        prov=Provenance(raw_file="scan.dat", contributing_scans={UUID(value=uuid_val): 1}),
    )


def make_plot(uuid_val="plot-001") -> Plot:
    series = PlotSeries(
        source_scan_uuid=UUID(value="scan-001"),
        scan_name="test_scan",
        normalized_by=None,
        x_name="qh",
        y_name="en",
        error_name="error",
    )
    return Plot(uuid=UUID(value=uuid_val), series=[series])


def make_param(value=0) -> ParamField:
    return ParamField(value=str(value), fixed=False, minimum="", maximum="")


def make_fit_member(source_uuid="scan-001") -> FitMember:
    return FitMember(
        series=make_series(source_uuid),
        range_min="0",
        range_max="10",
        background="None",
        background_constant=make_param(0),
        peaks=[PeakField(shape="Gaussian", amplitude=make_param(1), center=make_param(0), fwhm=make_param(1))],
    )


def make_fit_entry(uuid_val="fit-001", source_uuids=("scan-001",)) -> FitEntry:
    return FitEntry(uuid=UUID(value=uuid_val), members=[make_fit_member(u) for u in source_uuids])


def make_fit_summary(uuid_val="summary-001", source_uuid="scan-001") -> FitSummary:
    point = FitSummaryPoint(source_scan_uuid=UUID(value=source_uuid), scan_name=source_uuid, x=1, x_err=0, y=2)
    return FitSummary(uuid=UUID(value=uuid_val), x_label="temp", y_label="peak1 center", points=[point])


def test_fetch_by_uuid_returns_raw_scan():
    scan = make_raw_scan()
    data = TaviData(raw_scans={scan.uuid: scan}, plots={})

    assert data.fetch_by_uuid(scan.uuid) is scan


def test_fetch_by_uuid_returns_plot():
    plot = make_plot()
    data = TaviData(raw_scans={}, plots={plot.uuid: plot})

    assert data.fetch_by_uuid(plot.uuid) is plot


def test_fetch_by_uuid_returns_fit():
    fit = make_fit_entry()
    data = TaviData(raw_scans={}, plots={}, fits={fit.uuid: fit})

    assert data.fetch_by_uuid(fit.uuid) is fit


def test_fetch_by_uuid_raises_when_uuid_belongs_to_none():
    """A standard, single-place failure — callers that expect a possible miss catch this themselves."""
    data = TaviData(raw_scans={}, plots={}, fits={})

    with pytest.raises(KeyError):
        data.fetch_by_uuid(UUID(value="not-persisted"))


def make_series(uuid_val="scan-001", scan_name="test_scan") -> PlotSeries:
    return PlotSeries(
        source_scan_uuid=UUID(value=uuid_val),
        scan_name=scan_name,
        normalized_by=None,
        x_name="qh",
        y_name="en",
        error_name="error",
    )


def test_purge_removes_a_raw_scan():
    scan = make_raw_scan()
    data = TaviData(raw_scans={scan.uuid: scan})

    result = data.purge([scan.uuid])

    assert data.raw_scans == {}
    assert result.raw_scans == [scan.uuid]
    assert result.raw_scans_objects == [scan]


def test_purge_ignores_an_unknown_uuid():
    data = TaviData()

    result = data.purge([UUID(value="never-loaded")])

    assert result.raw_scans == []
    assert result.plots == []
    assert result.fits == []


def test_purge_reports_a_duplicated_uuid_once():
    """A folder and a scan inside it can both be selected, so the same uuid can arrive twice."""
    scan = make_raw_scan()
    data = TaviData(raw_scans={scan.uuid: scan})

    result = data.purge([scan.uuid, scan.uuid])

    assert result.raw_scans == [scan.uuid]


def test_purge_mutates_the_stores_in_place():
    """The models hold these dicts by reference — rebinding them would strand those handles."""
    scan = make_raw_scan()
    data = TaviData(raw_scans={scan.uuid: scan})
    handle = data.raw_scans

    data.purge([scan.uuid])

    assert handle is data.raw_scans
    assert handle == {}


def test_purge_removes_a_plot_whose_only_series_loses_its_scan():
    scan = make_raw_scan()
    plot = make_plot()
    data = TaviData(raw_scans={scan.uuid: scan}, plots={plot.uuid: plot})

    result = data.purge([scan.uuid])

    assert data.plots == {}
    assert result.plots == [plot.uuid]


def test_purge_prunes_but_keeps_a_multi_series_plot():
    """Removing one run must not destroy the other series of a fused plot."""
    gone = make_raw_scan(uuid_val="scan-gone")
    kept = make_raw_scan(uuid_val="scan-kept")
    plot = Plot(uuid=UUID(value="plot-001"), series=[make_series("scan-gone"), make_series("scan-kept")])
    data = TaviData(raw_scans={gone.uuid: gone, kept.uuid: kept}, plots={plot.uuid: plot})

    result = data.purge([gone.uuid])

    assert result.plots == []
    assert [s.source_scan_uuid for s in data.plots[plot.uuid].series] == [kept.uuid]


def test_purge_leaves_an_unrelated_plot_alone():
    gone = make_raw_scan(uuid_val="scan-gone")
    plot = Plot(uuid=UUID(value="plot-001"), series=[make_series("scan-other")])
    data = TaviData(raw_scans={gone.uuid: gone}, plots={plot.uuid: plot})

    data.purge([gone.uuid])

    assert data.plots[plot.uuid] is plot


def test_purge_removes_a_fit_whose_source_scan_goes():
    """A fit whose last member's scan goes has nothing left to survive on."""
    scan = make_raw_scan()
    fit = make_fit_entry()
    data = TaviData(raw_scans={scan.uuid: scan}, fits={fit.uuid: fit})

    result = data.purge([scan.uuid])

    assert data.fits == {}
    assert result.fits == [fit.uuid]


def test_purge_prunes_but_keeps_a_two_member_fit():
    """Removing one run must not destroy the other member of a multi-scan fit."""
    gone = make_raw_scan(uuid_val="scan-gone")
    kept = make_raw_scan(uuid_val="scan-kept")
    fit = make_fit_entry(source_uuids=("scan-gone", "scan-kept"))
    data = TaviData(raw_scans={gone.uuid: gone, kept.uuid: kept}, fits={fit.uuid: fit})
    handle = data.fits

    result = data.purge([gone.uuid])

    assert result.fits == []
    assert handle is data.fits
    assert [m.source_scan_uuid for m in data.fits[fit.uuid].members] == [kept.uuid]


def test_purge_removes_a_fit_once_its_last_members_scan_goes():
    gone = make_raw_scan(uuid_val="scan-gone")
    kept = make_raw_scan(uuid_val="scan-kept")
    fit = make_fit_entry(source_uuids=("scan-gone", "scan-kept"))
    data = TaviData(raw_scans={gone.uuid: gone, kept.uuid: kept}, fits={fit.uuid: fit})

    data.purge([gone.uuid])
    result = data.purge([kept.uuid])

    assert data.fits == {}
    assert result.fits == [fit.uuid]


def test_purge_leaves_an_unrelated_fit_alone():
    gone = make_raw_scan(uuid_val="scan-gone")
    fit = make_fit_entry(source_uuids=("scan-other",))
    data = TaviData(raw_scans={gone.uuid: gone}, fits={fit.uuid: fit})

    data.purge([gone.uuid])

    assert data.fits[fit.uuid] is fit


def test_purge_removes_a_fit_selected_directly():
    fit = make_fit_entry()
    data = TaviData(fits={fit.uuid: fit})

    result = data.purge([fit.uuid])

    assert data.fits == {}
    assert result.fits == [fit.uuid]


def test_purge_reports_a_fit_once_when_it_and_its_scan_both_go():
    scan = make_raw_scan()
    fit = make_fit_entry()
    data = TaviData(raw_scans={scan.uuid: scan}, fits={fit.uuid: fit})

    result = data.purge([fit.uuid, scan.uuid])

    assert result.fits == [fit.uuid]


def test_purge_cascades_to_plots_and_fits_together():
    scan = make_raw_scan()
    plot = make_plot()
    fit = make_fit_entry()
    data = TaviData(raw_scans={scan.uuid: scan}, plots={plot.uuid: plot}, fits={fit.uuid: fit})

    result = data.purge([scan.uuid])

    assert (result.raw_scans, result.plots, result.fits) == ([scan.uuid], [plot.uuid], [fit.uuid])
    assert (data.raw_scans, data.plots, data.fits) == ({}, {}, {})


# ---------------------------------------------------------------------------
# filter_raw_scans
# ---------------------------------------------------------------------------


def make_numbered_scan(uuid_val: str, scan_number: str) -> RawScan:
    return make_raw_scan(uuid_val).model_copy(update={"metadata": ScanMetadata(data={"scan": scan_number})})


def make_scan_filter(operator: FilterOperator, value: str) -> ScanFilter:
    return ScanFilter(
        name="Filter", criteria=[FilterCriterion(scope=FilterScope.META, key="scan", operator=operator, value=value)]
    )


def test_filter_raw_scans_without_filters_returns_every_scan_in_load_order():
    scans = [make_numbered_scan("b", "2"), make_numbered_scan("a", "1")]
    data = TaviData(raw_scans={scan.uuid: scan for scan in scans})

    assert data.filter_raw_scans([]) == [UUID(value="b"), UUID(value="a")]


def test_filter_raw_scans_keeps_only_scans_passing_every_filter():
    scans = [make_numbered_scan(f"s{n}", str(n)) for n in range(1, 6)]
    data = TaviData(raw_scans={scan.uuid: scan for scan in scans})
    at_least_two = make_scan_filter(FilterOperator.GREATER_EQUAL, "2")
    below_four = make_scan_filter(FilterOperator.LESS, "4")

    assert data.filter_raw_scans([at_least_two, below_four]) == [UUID(value="s2"), UUID(value="s3")]


def test_exclude_filter_raw_scans_keeps_only_scans_failing_filters():
    scans = [make_numbered_scan(f"s{n}", str(n)) for n in range(1, 6)]
    data = TaviData(raw_scans={scan.uuid: scan for scan in scans})
    at_least_two = make_scan_filter(FilterOperator.GREATER_EQUAL, "2")
    below_four = make_scan_filter(FilterOperator.LESS, "4")

    assert data.filter_excluded_raw_scans([at_least_two, below_four]) == [UUID(value="s1"), UUID(value="s4"), UUID(value="s5")]


def make_processed_scan(uuid_val="combined-001") -> ProcessedScan:
    return ProcessedScan(
        uuid=UUID(value=uuid_val),
        data=ScanData(data={"qh": [1.0], "en": [2.0]}),
        metadata=ScanMetadata(),
        tavimeta=TaviMetadata(default_axis=("qh", "en"), friendly_name="scan1+scan2", friendly_path=""),
        prov=Provenance(raw_file="", contributing_scans={UUID(value="scan-001"): 1}),
        recipe=CombineRecipe(sources=[], columns=[], settings=AppendSettings()),
    )


def test_purge_removes_a_combined_scan():
    combined = make_processed_scan()
    data = TaviData(processed_scans={combined.uuid: combined})

    result = data.purge([combined.uuid])

    assert data.processed_scans == {}
    assert result.processed_scans == [combined.uuid]


def test_purge_cascades_a_combined_scan_to_the_plots_and_fits_drawn_from_it():
    combined = make_processed_scan()
    plot = Plot(uuid=UUID(value="plot-001"), series=[make_series(uuid_val="combined-001")])
    fit = make_fit_entry(source_uuids=("combined-001",))
    data = TaviData(processed_scans={combined.uuid: combined}, plots={plot.uuid: plot}, fits={fit.uuid: fit})

    result = data.purge([combined.uuid])

    assert (result.plots, result.fits) == ([plot.uuid], [fit.uuid])


def test_purge_of_a_raw_scan_keeps_the_combination_made_from_it():
    """A combined scan holds its own copy of its origins' data."""
    scan = make_raw_scan()
    combined = make_processed_scan()
    data = TaviData(raw_scans={scan.uuid: scan}, processed_scans={combined.uuid: combined})

    result = data.purge([scan.uuid])

    assert combined.uuid in data.processed_scans
    assert result.processed_scans == []


def test_purge_keeps_a_fit_summary_whose_source_scan_goes():
    scan = make_raw_scan()
    summary = make_fit_summary()
    data = TaviData(raw_scans={scan.uuid: scan}, fits={summary.uuid: summary})

    result = data.purge([scan.uuid])

    assert data.fits == {summary.uuid: summary}
    assert result.fits == []


def test_purge_removes_a_fit_summary_selected_directly():
    summary = make_fit_summary()
    data = TaviData(fits={summary.uuid: summary})

    result = data.purge([summary.uuid])

    assert data.fits == {}
    assert result.fits == [summary.uuid]


def test_stores_names_every_dict_field():
    assert set(TaviData.STORES) == set(TaviData.model_fields)
