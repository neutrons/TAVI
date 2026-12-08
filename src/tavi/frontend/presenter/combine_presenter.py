"""Presenter for the combine panel."""

from typing import Callable

from pydantic import ValidationError

from tavi.backend.model.interface.combine_model_interface import CombineModelInterface
from tavi.frontend.presenter.abstract_presenter import AbstractPresenter
from tavi.frontend.view.combine_view import CombineView
from tavi.library.data.combine_recipe import AppendSettings, ModeSettings
from tavi.library.data.combine_request import (
    AxisGrid,
    CombineRequest,
    EqualStepRequest,
    HistogramGridRequest,
    ToleranceRequest,
)
from tavi.library.data.enum.rebin_mode import RebinMode
from tavi.library.data.normalization import Normalization
from tavi.library.data.scan import UUID
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.exception_event import ReportErrorEvent
from tavi.meta.event.type.model_event import RemoveRawScanEvent
from tavi.meta.event.type.presenter_event import ClearFocusEvent, FocusRawScanEvent
from tavi.meta.exception.nonrecoverable.base import NonRecoverableError


class CombinePresenter(AbstractPresenter):
    """Mediates between the raw scans staged in the combine panel and CombineModel."""

    def __init__(self, model: CombineModelInterface) -> None:
        """Create the view, subscribe to the focus events, and hook up the panel's buttons."""
        super().__init__()
        self._model = model
        # The focused raw scans' names, by uuid - what Add Scans stages. Names, not scans: a
        # presenter holds uuids and what its view has to render, never a domain object.
        self._focused_names: dict[UUID, str] = {}
        # What the list shows, in the order it shows it. The view works in names, the model in
        # uuids, so the pairing is kept here rather than being looked back up from either side.
        self._staged: dict[UUID, str] = {}

        self._event_broker = EventBroker()
        self._event_broker.register(ClearFocusEvent, self.handle_clear_focus)
        self._event_broker.register(FocusRawScanEvent, self.handle_raw_scan_focus)
        self._event_broker.register(RemoveRawScanEvent, self.handle_raw_scan_removed)

        self._view: CombineView
        self._view.add_scans_clicked.connect(self.handle_add_scans_clicked)
        self._view.remove_scans_clicked.connect(self.handle_scans_removed)
        self._view.append_clicked.connect(self.handle_append_clicked)
        self._view.combine_clicked.connect(self.handle_combine_clicked)

    def init_view(self) -> None:
        """Create the combine view."""
        self._view = CombineView()

    def handle_clear_focus(self, _: ClearFocusEvent) -> None:
        """Forget the old selection; the staged scans are the user's own list and outlive it."""
        self._focused_names = {}

    def handle_raw_scan_focus(self, e: FocusRawScanEvent) -> None:
        """Track which raw scans Add Scans would stage, and point the column fields at their columns."""
        self._focused_names.update({scan.uuid: scan.tavimeta.friendly_name for scan in e.scans})
        if not e.scans:
            return
        lead = e.scans[0]
        self._view.set_column_options_signal.emit(list(lead.data.data.keys()))
        # Seeded from the selection, as the plotter's axis fields are: a panel still naming the
        # last experiment's columns would combine into an error nothing in it explains.
        self._view.set_axes_signal.emit(*lead.tavimeta.default_axis)

    def handle_raw_scan_removed(self, e: RemoveRawScanEvent) -> None:
        """Unstage a scan that has left the project, so the list never names data nothing can resolve."""
        self._focused_names.pop(e.uuid, None)
        name = self._staged.pop(e.uuid, None)
        if name is not None:
            self._view.remove_scans([name])

    def handle_add_scans_clicked(self) -> None:
        """Stage every focused raw scan; the view lists the ones it did not already hold."""
        self._staged.update(self._focused_names)
        self._view.add_scans(list(self._focused_names.values()))

    def handle_scans_removed(self, names: list[str]) -> None:
        """Unstage the scans the user removed from the list, which has already dropped them."""
        removed = set(names)
        self._staged = {uuid: name for uuid, name in self._staged.items() if name not in removed}

    def handle_append_clicked(self) -> None:
        """Lay the staged scans end to end, with no rebin."""
        # An append applies no weighting, so the panel's normalization and scale are not sent with it.
        self._combine(AppendSettings)

    def handle_combine_clicked(self) -> None:
        """Combine the staged scans with the rebin the panel's visible tab describes."""
        self._combine(self._visible_tab_settings)

    def _visible_tab_settings(self) -> ModeSettings:
        """The settings the visible tab describes - only its fields, so another tab's leftovers are never sent."""
        view = self._view
        normalization = Normalization(column=view.normalization(), value=view.multiplication())
        mode = view.rebin_mode()
        if mode is RebinMode.TOLERANCE:
            return ToleranceRequest(tol=view.rebin_tolerance(), normalization=normalization)
        if mode is RebinMode.EQUAL_STEP:
            return EqualStepRequest(
                step=view.rebin_step(), start=view.rebin_start(), finish=view.rebin_stop(), normalization=normalization
            )
        if mode is RebinMode.HISTOGRAM:
            return HistogramGridRequest(
                z_axis=view.histogram_z_axis(),
                normalization=normalization,
                x=AxisGrid(start=view.histogram_x_start(), stop=view.histogram_x_stop(), step=view.histogram_x_step()),
                y=AxisGrid(start=view.histogram_y_start(), stop=view.histogram_y_stop(), step=view.histogram_y_step()),
            )
        # A tab the panel gained without a branch here is a bug, not a histogram.
        raise ValueError(f"Unrecognized mode value: {mode=}")

    def _combine(self, settings: Callable[[], ModeSettings]) -> None:
        """Build the request the panel describes and ask the model to run it; a request pydantic refuses is reported."""
        try:
            request = CombineRequest(
                source_scan_uuids=list(self._staged),
                x_axis=self._view.x_axis(),
                y_axis=self._view.y_axis(),
                settings=settings(),
            )
        except ValidationError as error:
            # Refused as it is built, before the model sees it, so the presenter is the one left
            # to tell the user rather than letting it escape into the Qt slot.
            self._event_broker.publish(ReportErrorEvent(error=NonRecoverableError(validation_message(error), "")))
            return
        self._model.combine(request)


def validation_message(error: ValidationError) -> str:
    """One line per refused value, naming the field it was typed in."""
    lines = []
    for detail in error.errors():
        # the union tag (e.g. "equal_step") is how pydantic got there, not a field the user typed in.
        field = ".".join(str(part) for part in detail["loc"] if str(part) not in set(RebinMode))
        message = detail["msg"].removeprefix("Value error, ")
        lines.append(f"{field}: {message}" if field else message)
    return "\n".join(lines)
