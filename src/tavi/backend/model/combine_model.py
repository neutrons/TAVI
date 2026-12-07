"""Model for combining raw scans into one derived scan."""

import math
from typing import Optional

import numpy as np

from tavi.backend.model.interface.combine_model_interface import CombineModelInterface
from tavi.library.data.algorithms.histogram import POSITION_TOL, Histogram, measured_positions
from tavi.library.data.combine import CombineOps
from tavi.library.data.combine_recipe import (
    AppendSettings,
    CombineRecipe,
    EqualStepSettings,
    HistogramSettings,
    ModeSettings,
    ToleranceSettings,
    sources_in_order,
)
from tavi.library.data.combine_request import (
    AxisGrid,
    CombineRequest,
    EqualStepRequest,
    HistogramGridRequest,
    ToleranceRequest,
)
from tavi.library.data.model_response import ModelResponse, ResponseCode
from tavi.library.data.normalization import Normalization
from tavi.library.data.scan import UUID, ProcessedScan
from tavi.library.data.tavi_data import TaviData
from tavi.meta.event.event_broker import EventBroker
from tavi.meta.event.type.exception_event import ReportErrorEvent
from tavi.meta.event.type.presenter_event import FocusEvent, SaveProcessedScanEvent
from tavi.meta.exception.nonrecoverable.base import NonRecoverableError


class CombineModel(CombineModelInterface):
    """
    Turns a user's combination request into a ``CombineOps`` run, and announces what it produced.

    The combining itself belongs to the library, and the request arrives already validated: its
    numbers are typed and checked by pydantic as it is built. This model's own work is what needs
    the data - the request turned into a ``CombineRecipe``, a histogram's Start/Stop/Step read
    off the points into edges - running it through ``ops_for``, and a failure anywhere in that
    run turned into one message the user sees.

    It holds the project's whole ``TaviData`` rather than a store handle, because a combination
    resolves its origins across every store and writes the result back into one.
    """

    def __init__(self, tavi_data: TaviData) -> None:
        """Initialize with the project's TaviData - the scans a combination draws from and registers into."""
        super().__init__()

        self._tavi_data = tavi_data
        self._event_broker = EventBroker()

    def combine(self, request: CombineRequest) -> ModelResponse:
        """Run the combination ``request`` describes, register the result, announce it, and focus it."""
        try:
            ops = self._build_ops(request)
            processed_scan = ops.exec()
        except (ValueError, KeyError) as error:
            # Every refusal the ops raise is about what the user asked for - a column no origin
            # carries, a grid edge that holds none of the points - so each
            # is reported to them rather than raised into a worker thread nothing is watching.
            return self._report_error(_message_of(error))

        # The op records what a rerun reads; the metadata keeps what the user asked for, as typed,
        # and the sources' names, beside any metadata the op gave the result.
        names = [self._tavi_data.fetch_by_uuid(uuid).tavimeta.friendly_name for uuid in request.source_scan_uuids]
        metadata = request.as_metadata(names)
        metadata.data.update(processed_scan.metadata.data)
        metadata.categories.update(processed_scan.metadata.categories)
        processed_scan = processed_scan.model_copy(update={"metadata": metadata})
        self._publish_save_processed_scan(processed_scan)
        # Through the generic FocusEvent, as a tree selection would, so the new scan replaces the old
        # focus and is routed by type - a 1D result previewed and staged, a 2D map drawn.
        self._event_broker.publish(FocusEvent(ids=[processed_scan.uuid]))
        return ModelResponse(code=ResponseCode.OK)

    def _build_ops(self, request: CombineRequest) -> CombineOps | Histogram:
        """Translate a request into the op it describes, raising ValueError on anything unusable."""
        normalization = getattr(request.settings, "normalization", None)
        return ops_for(self._tavi_data, self._recipe(request), normalization)

    def _recipe(self, request: CombineRequest) -> CombineRecipe:
        """Turn a request into the recipe it describes - what the result records and a rerun reads."""
        requested = request.settings
        columns = [request.x_axis, request.y_axis]
        settings: ModeSettings
        if isinstance(requested, HistogramGridRequest):
            # Always submit all four columns; a column given in two roles is refused by name
            # downstream rather than leaving the histogram a column short.
            columns += [requested.z_axis, requested.normalization.column]
            settings = self._histogram_settings(request, requested)
        elif isinstance(requested, (ToleranceRequest, EqualStepRequest)):
            # Make sure the normalization column is carried: an axis can also be the normalization
            # column, so it is only appended if not already present. The append drops every column
            # it was not asked for, so one left out would be gone before the rebin weighs by it.
            if requested.normalization.column not in columns:
                columns.append(requested.normalization.column)
            settings = _recipe_settings(requested)
        else:
            settings = requested
        return CombineRecipe(sources=sources_in_order(request.source_scan_uuids), columns=columns, settings=settings)

    def _histogram_settings(self, request: CombineRequest, grid: HistogramGridRequest) -> HistogramSettings:
        """Resolve each map axis's Start/Stop/Step against the data into the edges the histogram is laid on."""
        # Histogram lays grids by bin count, so the panel's Start/Stop/Step become explicit
        # edges here - which also keeps a typed edge exactly where the user put it.
        x_edges = self._histogram_edges(request.source_scan_uuids, request.x_axis, "X", grid.x)
        y_edges = self._histogram_edges(request.source_scan_uuids, request.y_axis, "Y", grid.y)
        return HistogramSettings(x_edges=x_edges.tolist(), y_edges=y_edges.tolist())

    def _histogram_edges(self, uuids: list[UUID], column: str, label: str, grid: AxisGrid) -> np.ndarray:
        """
        Lay one map axis's bin edges from Start/Stop/Step, as the 1D equal-step rebin lays its grid.

        A blank Start is read off the data half a step below its smallest value, centring the first
        bin on it. A typed Stop is an edge to cover: the last edge is the first one at or past it.
        A blank Stop instead ends the grid at the bin holding the largest value.
        """
        start, stop, step = grid.start, grid.stop, grid.step
        if step is None:
            return self._position_edges(uuids, column, label, start, stop)

        largest = None
        if start is None or stop is None:
            values = self._column_values(uuids, column)
            if start is None:
                start = float(values.min()) - step / 2
            if stop is None:
                largest = float(values.max())
                stop = largest + step / 2
        if stop <= start:
            raise ValueError(f"{label} Stop must be greater than {label} Start, got start={start!r}, stop={stop!r}.")

        if largest is not None:
            # Covering the padded max + step/2 as if it were an edge adds a bin whenever the data's
            # span is not a whole number of steps - readback jitter (l at 1.6499 and 1.8001, step
            # 0.15) makes that nearly always - and that bin is empty. Stop at the one holding max.
            count = math.floor((largest - start) / step + 1e-9) + 1
        else:
            # float noise can put a whole number of steps just past an integer (0.15 / 0.05 is
            # 3.0000000000000004), which a bare ceil would turn into an extra, empty bin.
            count = math.ceil((stop - start) / step - 1e-9)
        return start + step * np.arange(max(count, 1) + 1)

    def _position_edges(
        self, uuids: list[UUID], column: str, label: str, start: Optional[float], stop: Optional[float]
    ) -> np.ndarray:
        """
        Lay one bin per measured position along one map axis, for a Step left blank.

        Values within ``POSITION_TOL`` are one position, so readback jitter does not split a
        setpoint. Each inner edge sits midway between neighbouring positions - so unevenly spaced
        setpoints still get a bin each - and each outer edge mirrors its neighbour, centring the
        outer bins. A typed Start or Stop limits which values count and replaces that outer edge.
        """
        values = self._column_values(uuids, column)
        if start is not None:
            values = values[values >= start]
        if stop is not None:
            values = values[values <= stop]
        if values.size == 0:
            raise ValueError(f"{label} Start/Stop hold none of the {column!r} values.")

        positions = measured_positions(values, POSITION_TOL)
        inner = [(high + next_low) / 2 for (_, high), (next_low, _) in zip(positions, positions[1:])]
        (first_low, first_high), (last_low, last_high) = positions[0], positions[-1]
        if inner:
            low_edge = first_low - (inner[0] - first_high)
            high_edge = last_high + (last_low - inner[-1])
        else:
            # one position leaves no spacing to size its bin by; numpy's own choice for a single value.
            centre = (first_low + first_high) / 2
            low_edge, high_edge = centre - 0.5, centre + 0.5
        if start is not None:
            low_edge = start
        if stop is not None:
            high_edge = stop
        return np.array([low_edge, *inner, high_edge])

    def _column_values(self, uuids: list[UUID], column: str) -> np.ndarray:
        """Every finite value of ``column`` across the origins, for reading a blank grid edge off the data."""
        if not uuids:
            raise ValueError("Histogram needs at least one scan to bin.")
        arrays = []
        for uuid in uuids:
            scan = self._tavi_data.fetch_by_uuid(uuid)
            if column not in scan.data.data:
                raise KeyError(f"Column {column!r} is not in {scan.tavimeta.friendly_name!r}.")
            arrays.append(np.asarray(scan.data.data[column], dtype=float))
        values = np.concatenate(arrays)
        values = values[np.isfinite(values)]
        if values.size == 0:
            raise ValueError(f"Histogram column {column!r} has no finite values to lay a grid on.")
        return values

    def _publish_save_processed_scan(self, scan: ProcessedScan) -> None:
        self._event_broker.publish(SaveProcessedScanEvent(processed_scan=scan))

    def _report_error(self, message: str) -> ModelResponse:
        """Surface a combination failure to the user instead of failing silently."""
        self._event_broker.publish(ReportErrorEvent(error=NonRecoverableError(message, "")))
        return ModelResponse(code=ResponseCode.ERROR, message=message)


def ops_for(
    tavi_data: TaviData, recipe: CombineRecipe, normalization: Optional[Normalization]
) -> CombineOps | Histogram:
    """
    Build the op that runs ``recipe`` against ``tavi_data``'s scans, weighted by ``normalization``.

    Every combination, whether the Combine panel asked for it or it is being rerun from a
    result's own ``recipe``, goes through here, so a recipe that reproduces a result is the
    same recipe that made it. A rerun passes the result's ``tavimeta.normalization``, which is
    where a rebin's normalization is recorded; an append takes none.
    """
    settings = recipe.settings
    uuids, columns = recipe.source_scan_uuids, recipe.columns
    if isinstance(settings, AppendSettings):
        if normalization is not None:
            raise ValueError("An append applies no normalization; pass None.")
        return CombineOps(tavi_data, uuids, columns)
    if normalization is None:
        raise ValueError(f"A {settings.mode} rebin needs a normalization to weigh by.")
    if isinstance(settings, HistogramSettings):
        return Histogram(
            tavi_data,
            uuids,
            columns,
            bins=[np.asarray(settings.x_edges), np.asarray(settings.y_edges)],
            multiplication=normalization.value,
        )
    if isinstance(settings, ToleranceSettings):
        return CombineOps(
            tavi_data,
            uuids,
            columns,
            norm=normalization.column,
            tol=settings.tol,
            multiplication=normalization.value,
        )
    if isinstance(settings, EqualStepSettings):
        return CombineOps(
            tavi_data,
            uuids,
            columns,
            norm=normalization.column,
            step=settings.step,
            start=settings.start,
            finish=settings.finish,
            multiplication=normalization.value,
        )
    raise TypeError(f"No combine op runs {type(settings).__name__}.")


def _recipe_settings(requested: ToleranceRequest | EqualStepRequest) -> ToleranceSettings | EqualStepSettings:
    """The recipe's settings for a 1D rebin request: everything asked for but the normalization."""
    recorded = ToleranceSettings if isinstance(requested, ToleranceRequest) else EqualStepSettings
    return recorded.model_validate(requested.model_dump(exclude={"normalization"}))


def _message_of(error: Exception) -> str:
    """The message an exception carries, without the quotes ``str()`` puts around a KeyError's."""
    return str(error.args[0]) if error.args else str(error)
