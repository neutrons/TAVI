"""Plot data model."""

from collections.abc import Container
from typing import Optional

from pydantic import BaseModel, ConfigDict

from tavi.library.data.enum.preset_type import PresetType
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.nexus_io import NexusJsonModel
from tavi.library.data.scan import UUID, UUIDFactory


class PlotSeries(BaseModel):
    """One scan's contribution to a Plot: which scan, and which columns of it to display."""

    source_scan_uuid: UUID
    """uuid of the scan (e.g. RawScan) this series is derived from."""
    scan_name: str
    """The scan's name. Plots saved while the plotter had a "Show Title" toggle may hold the
    instrument's scan title here instead, which is not unique per scan."""
    title: Optional[str] = None
    """The plotter's "Set Title" label - a metadata value, or the key as typed. When set the legend
    shows it alone, in place of ``display_label``'s usual run name and ``scan_name``."""
    friendly_name: Optional[str] = None
    """The source scan's own friendly name, whatever ``scan_name`` holds. Optional only so a series
    saved before this field existed still loads - ``run_name`` falls back to ``scan_name`` then."""
    normalized_by: Optional[str]
    normalized_by_value: Optional[float] = None
    x_name: str
    y_name: str
    error_name: str
    y_channel: Optional[str] = None
    """Which single column of a wildcard ``y_name`` this copy draws. Set only on the copies
    ``expand_series`` makes for the canvas; the series the models own keeps the name as typed."""
    normalized_by_channel: Optional[str] = None
    """Which single column of a wildcard ``normalized_by`` this copy divides by - see ``y_channel``."""

    model_config = ConfigDict(arbitrary_types_allowed=True, str_strip_whitespace=True)

    @property
    def run_name(self) -> str:
        """Name that tells this series' scan apart from every other one, unlike a shared scan title."""
        return self.friendly_name or self.scan_name

    @property
    def plotted_y_name(self) -> str:
        """The one column this series' y values come from - the expanded channel, or ``y_name`` itself."""
        return self.y_channel or self.y_name

    @property
    def plotted_normalized_by(self) -> Optional[str]:
        """The one column this series is divided by, if any - the expanded channel, or ``normalized_by`` itself."""
        return self.normalized_by_channel or self.normalized_by

    @property
    def channel_label(self) -> Optional[str]:
        """
        What tells one expanded curve from its siblings - ``"y-axis/preset channel"`` - or None when nothing does.

        Several curves off one wildcard share a scan, so the run name alone names all of them;
        only the channel pair they were expanded to is theirs.
        """
        if self.y_channel is None and self.normalized_by_channel is None:
            return None
        if self.plotted_normalized_by:
            return f"{self.plotted_y_name}/{self.plotted_normalized_by}"
        return self.plotted_y_name

    @property
    def display_label(self) -> str:
        """
        Label for legends and the Current Plot dropdown: the run's own name, then its title if that differs.

        ``scan_name`` alone isn't enough: in plots saved with the old "Show Title" toggle it's the
        instrument's scan title, which many scans share (e.g. every "sample alignment" run). A
        "Set Title" ``title`` is the user's explicit choice of label, so it replaces both - unless
        the field it named is blank in this scan, which would leave the series with no label.
        """
        if self.title:
            label = self.title
        elif self.scan_name and self.scan_name != self.run_name:
            label = f"{self.run_name} - {self.scan_name}"
        else:
            label = self.run_name
        if self.channel_label is not None:
            return f"{label} {self.channel_label}"
        return label


class Plot(NexusJsonModel, BaseModel):
    """Composition of one or more PlotSeries displayed together. Holds no data itself, only pointers to it."""

    uuid: UUID = UUIDFactory()
    series: list[PlotSeries]
    fits: list[UUID] = []
    """uuids of FitEntry objects that were overlaid on this plot when it was saved - re-focused
    (and recomputed fresh, never replayed) whenever this plot is focused again."""
    name: Optional[str] = None
    """The name the user gave this plot, if any. None means it is still named after its series -
    see ``display_name``. Renaming is one-way: there is no going back to the derived name."""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    @property
    def display_name(self) -> str:
        """
        What the project tree calls this plot: the user's name, or one derived from its series.

        A plot that was never renamed is named afresh every time it is asked for, so dropping a
        series (see ``without_scans``) leaves it named after the runs it actually still covers.
        """
        if self.name:
            return self.name
        return "_".join(series.run_name for series in self.series) + "_Plot"

    def without_scans(self, scan_uuids: Container[UUID]) -> Optional["Plot"]:
        """
        Return this plot with every series derived from ``scan_uuids`` dropped.

        Returns ``self`` when nothing matched, so callers can detect a no-op by identity, and
        ``None`` once no series is left - a plot is only its series, so an empty one has no
        meaning and its caller is expected to drop it entirely.
        """
        surviving = [series for series in self.series if series.source_scan_uuid not in scan_uuids]
        if len(surviving) == len(self.series):
            return self
        if not surviving:
            return None
        return self.model_copy(update={"series": surviving})


class PlotFields(BaseModel):
    """Snapshot of the plotter view's control fields, as passed from the presenter to the model."""

    y_axis: str
    x_axis: str
    rebin_mode: RebinMode
    rebin_start: str
    rebin_stop: str
    rebin_step: str
    preset_type: PresetType
    preset_channel: str
    preset_value: str
