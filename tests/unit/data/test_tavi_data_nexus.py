"""Tests for saving a whole project to a ``.nxstas`` NeXus file and loading it back."""

import h5py
import numpy as np
import pytest
from test_plot_fit_filter_nexus import make_filter, make_fit_entry, make_fit_summary, make_plot
from test_scan_nexus import make_histogram, make_metadata, make_processed_scan, make_raw_scan

from tavi.library.data.scan import HistogramData, ProcessedScan, RawScan
from tavi.library.data.tavi_data import FORMAT_VERSION, PROJECT_ENTRY, TaviData
from tavi.meta.exception.nonrecoverable.project_file_error import ProjectFileError


def make_project() -> TaviData:
    """A project with something in every store, each store filled out of alphabetical order."""
    raw = [make_raw_scan("scan-b", "scan0002", metadata=make_metadata()), make_raw_scan("scan-a", "scan0001")]
    processed = [make_histogram(), make_processed_scan()]
    fits = [make_fit_summary(), make_fit_entry()]
    plots = [make_plot(), make_plot()]
    filters = [make_filter(), make_filter()]
    return TaviData(
        raw_scans={scan.uuid: scan for scan in raw},
        processed_scans={scan.uuid: scan for scan in processed},
        plots={plot.uuid: plot for plot in plots},
        fits={fit.uuid: fit for fit in fits},
        filters={item.uuid: item for item in filters},
    )


def test_empty_project_round_trips(tmp_path):
    path = tmp_path / "empty.nxstas"

    TaviData().save_nexus(path)

    assert TaviData.load_nexus(path) == TaviData()


def test_full_project_round_trips_in_store_order(tmp_path):
    project = make_project()
    path = tmp_path / "project.nxstas"

    project.save_nexus(path)
    restored = TaviData.load_nexus(path)

    for store in TaviData.STORES:
        assert list(getattr(restored, store)) == list(getattr(project, store)), store
    assert restored.plots == project.plots
    assert restored.fits == project.fits
    assert restored.filters == project.filters
    assert [type(scan) for scan in restored.raw_scans.values()] == [RawScan, RawScan]
    assert [type(scan) for scan in restored.processed_scans.values()] == [HistogramData, ProcessedScan]
    for uuid, scan in project.raw_scans.items():
        assert restored.raw_scans[uuid].data == scan.data
        assert restored.raw_scans[uuid].tavimeta == scan.tavimeta
    for uuid, scan in project.processed_scans.items():
        assert restored.processed_scans[uuid].recipe == scan.recipe
        assert restored.processed_scans[uuid].data == scan.data
    histogram = next(iter(project.processed_scans.values()))
    np.testing.assert_array_equal(restored.processed_scans[histogram.uuid].intensity, histogram.intensity)


def test_file_is_a_tavi_nexus_file(tmp_path):
    project = make_project()
    path = tmp_path / "project.nxstas"

    project.save_nexus(path)

    with h5py.File(path, "r") as root:
        assert root.attrs["tavi_format"] == "nxstas"
        assert root.attrs["tavi_format_version"] == FORMAT_VERSION
        assert root.attrs["creator"] == "TAVI"
        assert root.attrs["file_name"] == "project.nxstas"
        assert root.attrs["default"] == "scan-b"
        assert root["scan-b"].attrs["NX_class"] == "NXentry"
        assert root["scan-b"].attrs["tavi_store"] == "raw_scans"
        assert root[PROJECT_ENTRY].attrs["NX_class"] == "NXentry"
        assert list(root[PROJECT_ENTRY]) == ["plots", "fits", "filters"]


def test_every_group_in_the_file_has_a_nexus_class(tmp_path):
    path = tmp_path / "project.nxstas"
    make_project().save_nexus(path)
    unclassed = []

    def collect(name, item):
        if isinstance(item, h5py.Group) and "NX_class" not in item.attrs:
            unclassed.append(name)

    with h5py.File(path, "r") as root:
        root.visititems(collect)

    assert unclassed == []


def test_saving_over_a_project_replaces_it(tmp_path):
    path = tmp_path / "project.nxstas"
    make_project().save_nexus(path)

    TaviData().save_nexus(path)

    assert TaviData.load_nexus(path) == TaviData()


def test_a_failed_save_leaves_the_previous_project_untouched(tmp_path, monkeypatch):
    path = tmp_path / "project.nxstas"
    make_project().save_nexus(path)
    before = path.read_bytes()

    def broken(*_args, **_kwargs):
        raise RuntimeError("disk full")

    monkeypatch.setattr(ProcessedScan, "to_nexus", broken)
    with pytest.raises(RuntimeError, match="disk full"):
        make_project().save_nexus(path)

    assert path.read_bytes() == before
    assert list(tmp_path.iterdir()) == [path]


def test_loading_a_missing_file_raises_a_project_file_error(tmp_path):
    with pytest.raises(ProjectFileError, match="Cannot open"):
        TaviData.load_nexus(tmp_path / "missing.nxstas")


def test_loading_a_file_that_is_not_hdf5_raises_a_project_file_error(tmp_path):
    path = tmp_path / "scan.nxstas"
    path.write_text("# scan = 1\n")

    with pytest.raises(ProjectFileError, match="Cannot open"):
        TaviData.load_nexus(path)


def test_loading_an_hdf5_file_that_is_not_a_project_raises_a_project_file_error(tmp_path):
    path = tmp_path / "other.h5"
    with h5py.File(path, "w") as root:
        root.create_group("entry")

    with pytest.raises(ProjectFileError, match="not a TAVI project"):
        TaviData.load_nexus(path)


def test_loading_a_project_from_a_newer_tavi_raises_a_project_file_error(tmp_path):
    path = tmp_path / "future.nxstas"
    TaviData().save_nexus(path)
    with h5py.File(path, "a") as root:
        root.attrs["tavi_format_version"] = FORMAT_VERSION + 1

    with pytest.raises(ProjectFileError, match="newer TAVI"):
        TaviData.load_nexus(path)


def test_a_broken_item_is_reported_by_where_it_sits(tmp_path):
    project = make_project()
    path = tmp_path / "project.nxstas"
    project.save_nexus(path)
    plot_uuid = next(iter(project.plots)).value
    with h5py.File(path, "a") as root:
        del root[f"{PROJECT_ENTRY}/plots/{plot_uuid}/model"]
        root[f"{PROJECT_ENTRY}/plots/{plot_uuid}"].create_dataset("model", data='{"series": "not a list"}')

    with pytest.raises(ProjectFileError, match=f"/{PROJECT_ENTRY}/plots/{plot_uuid}"):
        TaviData.load_nexus(path)
