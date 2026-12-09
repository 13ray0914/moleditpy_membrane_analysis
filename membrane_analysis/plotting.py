from collections import defaultdict
from dataclasses import dataclass, field, fields, replace
from io import BytesIO
import json
from math import ceil, floor, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import get_args

from matplotlib import rc_context
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.ticker import FixedLocator
import numpy as np

from .model import save_settings_json


@dataclass
class SeriesStyle:
    line_color: str = ""
    fill: bool = False
    fill_color: str = ""
    fill_opacity: int = 25


@dataclass
class PlotStyle:
    xlabel: str
    ylabel: str
    family: str
    weight: str = "normal"
    font_style: str = "normal"
    label_size: float = 11
    tick_size: float = 10
    tick_length: float = 3.5
    axis_width: float = 0.8
    show_frame: bool = True
    show_legend: bool = True
    x_labels: bool = True
    y_labels: bool = True
    top_labels: bool = False
    right_labels: bool = False
    bottom_ticks: bool = True
    left_ticks: bool = True
    top_ticks: bool = False
    right_ticks: bool = False
    x_ticks_inside: bool = False
    x_ticks_outside: bool = True
    y_ticks_inside: bool = False
    y_ticks_outside: bool = True
    x_min: float | None = None
    x_max: float | None = None
    y_min: float | None = None
    y_max: float | None = None
    x_start: float | None = None
    y_start: float | None = None
    x_spacing: float | None = None
    y_spacing: float | None = None
    line_width: float = 1.5
    line_color: str = ""
    marker: str | None = "."
    marker_size: float = 6.0
    marker_filled: bool = True
    marker_color: str = ""
    width_cm: float = 15.24
    height_cm: float = 10.16
    dpi: int = 300
    transparent: bool = False
    series_styles: dict[str, SeriesStyle] = field(default_factory=dict)

    def save(self, path):
        save_settings_json(path, "plot_style", self)

    @classmethod
    def load(cls, path, defaults):
        data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        values = data.get("plot_style") if isinstance(data, dict) else None
        if not isinstance(values, dict) or not values:
            raise ValueError("Choose a JSON file created with Save Plot Settings.")

        allowed = {field.name: get_args(field.type) or (field.type,) for field in fields(cls)}
        for name, value in values.items():
            if name not in allowed:
                raise ValueError(f"Unknown plot setting {name}.")
            if name == "series_styles":
                values[name] = load_series_styles(value)
                continue
            types = allowed[name]
            if type(value) is int and float in types:
                try:
                    value = float(value)
                except OverflowError as exc:
                    raise ValueError(f"Plot setting {name} must be finite.") from exc
            if type(value) not in types or (type(value) is float and not isfinite(value)):
                raise ValueError(f"Invalid value for plot setting {name}.")
            values[name] = value
        return replace(defaults, **values)


def load_series_styles(data):
    if not isinstance(data, dict):
        raise ValueError("Series settings must be an object keyed by curve name.")
    settings = {}
    types = {item.name: item.type for item in fields(SeriesStyle)}
    for label, values in data.items():
        if not isinstance(values, dict) or any(
            key not in types or type(value) is not types[key] for key, value in values.items()
        ):
            raise ValueError(f"Invalid series settings for {label!r}.")
        series = SeriesStyle(**values)
        if not 0 <= series.fill_opacity <= 100:
            raise ValueError(f"Fill opacity for {label!r} must be between 0 and 100.")
        settings[label] = series
    return settings


def installed_plot_font(requested):
    for family in dict.fromkeys((requested, "Arial", "Liberation Sans", "DejaVu Sans")):
        try:
            findfont(FontProperties(family=[family]), fallback_to_default=False)
        except ValueError:
            continue
        return family
    raise ValueError("No usable plot font was found.")


def set_axis_range(axis, set_limits, minimum, maximum, start, interval):
    low, high = axis.get_view_interval()
    low = low if minimum is None else minimum
    high = high if maximum is None else maximum
    if high <= low:
        raise ValueError(f"The {axis.axis_name.upper()}-axis maximum must be greater than its minimum.")
    if minimum is not None or maximum is not None:
        set_limits(low, high)
    if interval is None:
        if start is not None:
            raise ValueError(f"Enter a {axis.axis_name.upper()} tick interval to use a custom tick start.")
        return
    if interval <= 0:
        raise ValueError("The tick interval must be greater than zero.")

    origin = 0 if start is None else start
    begin = (low - origin) / interval
    end = (high - origin) / interval
    if not isfinite(begin) or not isfinite(end):
        raise ValueError("Use a larger tick interval or a tick start closer to the axis range.")
    # Allow for roundoff when an endpoint falls exactly on a tick.
    first, last = ceil(begin - 1e-9), floor(end + 1e-9)
    if start is not None:
        first = max(first, 0)
    if last - first + 1 > 250:
        raise ValueError("The tick interval is too small for the axis range. Use a larger interval or Auto.")
    positions = [min(high, max(low, origin + i * interval)) for i in range(first, last + 1)]
    axis.set_major_locator(FixedLocator(positions))


def grouped_series(table):
    groups = defaultdict(list)
    for row in table.rows:
        groups[tuple(row[i] for i in table.group_by)].append(row)
    labels = table.series_labels or tuple(table.columns[column] for column in table.series)
    for group, rows in groups.items():
        name = " ".join(part for part in group if part)
        if name:
            curve_labels = (name,) if len(labels) == 1 else tuple(f"{name} / {label}" for label in labels)
        else:
            curve_labels = labels
        yield rows, tuple(zip(table.series, curve_labels))


def tick_direction(inside, outside):
    if inside and outside:
        return "inout"
    return "in" if inside else "out"


def apply_tick_style(ax, style, font):
    x_marks = style.x_ticks_inside or style.x_ticks_outside
    y_marks = style.y_ticks_inside or style.y_ticks_outside
    if style.top_labels and not style.x_labels:
        ax.xaxis.set_ticks_position("top")
    if style.right_labels and not style.y_labels:
        ax.yaxis.set_offset_position("right")
    ax.tick_params(length=style.tick_length, width=style.axis_width, which="both")
    ax.tick_params(axis="x", which="both", direction=tick_direction(style.x_ticks_inside, style.x_ticks_outside),
                   bottom=style.bottom_ticks and x_marks, top=style.top_ticks and x_marks,
                   labelbottom=style.x_labels, labeltop=style.top_labels)
    ax.tick_params(axis="y", which="both", direction=tick_direction(style.y_ticks_inside, style.y_ticks_outside),
                   left=style.left_ticks and y_marks, right=style.right_ticks and y_marks,
                   labelleft=style.y_labels, labelright=style.right_labels)
    for axis, labels in ((ax.xaxis, style.x_labels or style.top_labels),
                         (ax.yaxis, style.y_labels or style.right_labels)):
        for item in axis.get_ticklabels(which="both"):
            item.set_fontproperties(font)
        offset = axis.get_offset_text()
        offset.set_fontproperties(font)
        offset.set_visible(labels)


def draw_table(figure, table, style=None):
    figure.clear()
    ax = figure.subplots()
    x_values = {row[table.x] for row in table.rows}
    categories = {}
    if any(isinstance(value, str) for value in x_values):
        ordered = sorted(x_values, key=lambda value: (isinstance(value, str), value))
        categories = {value: i for i, value in enumerate(ordered)}
        step = max(1, (len(ordered) + 15) // 16)
        ax.set_xticks(range(0, len(ordered), step), ordered[::step], rotation=45, ha="right")
    elif table.group_by and len(x_values) <= 16:
        ax.set_xticks(sorted(x_values))
    for rows, curves in grouped_series(table):
        x = [categories.get(row[table.x], row[table.x]) for row in rows]
        if table.group_by:
            x, rows = zip(*sorted(zip(x, rows), key=lambda item: item[0]))
        if style is None:
            line_style = {"marker": "." if len(x) <= 80 else None}
        else:
            line_style = {
                "linewidth": style.line_width,
                "marker": style.marker or "None", "markersize": style.marker_size,
                "markeredgecolor": style.marker_color or "auto",
                "markerfacecolor": (style.marker_color or "auto") if style.marker_filled else "none",
            }
        for column, label in curves:
            y = [row[column] for row in rows]
            line, = ax.plot(x, y, label=label, **line_style)
            if style is None:
                continue
            series = style.series_styles.get(label)
            color = (series.line_color if series else "") or style.line_color
            if color:
                line.set_color(color)
            if series and series.fill:
                ax.fill_between(x, np.asarray(y, dtype=float), 0.0,
                                facecolor=series.fill_color or line.get_color(),
                                alpha=series.fill_opacity / 100, linewidth=0,
                                zorder=line.get_zorder() - 1)
    legend = len(ax.lines) > 1
    if style is None:
        ax.set(xlabel=table.columns[table.x], ylabel=table.ylabel)
        if legend:
            ax.legend()
        return

    label_font = FontProperties(family=[style.family], weight=style.weight,
                                style=style.font_style, size=style.label_size)
    tick_font = label_font.copy()
    tick_font.set_size(style.tick_size)
    ax.set_xlabel(style.xlabel, fontproperties=label_font)
    ax.set_ylabel(style.ylabel, fontproperties=label_font)
    for spine in ax.spines.values():
        spine.set_linewidth(style.axis_width)
    ax.spines["top"].set_visible(style.show_frame)
    ax.spines["right"].set_visible(style.show_frame)
    if not categories:
        set_axis_range(ax.xaxis, ax.set_xlim, style.x_min, style.x_max, style.x_start, style.x_spacing)
    set_axis_range(ax.yaxis, ax.set_ylim, style.y_min, style.y_max, style.y_start, style.y_spacing)
    apply_tick_style(ax, style, tick_font)
    if legend and style.show_legend:
        ax.legend(prop=tick_font)


def render_plot(table, style, destination=None):
    """Render the same layout for the preview and the named PNG or SVG."""
    style = replace(style, family=installed_plot_font(style.family))

    def font_pattern(weight, slant):
        props = FontProperties(family=[style.family], weight=weight, style=slant)
        return props.get_fontconfig_pattern()

    options = {
        "text.usetex": False,
        "mathtext.fontset": "custom",
        "mathtext.default": "regular",
        "mathtext.rm": font_pattern(style.weight, style.font_style),
        "mathtext.it": font_pattern("normal", "italic"),
        "mathtext.bf": font_pattern("bold", "normal"),
        "mathtext.bfit": font_pattern("bold", "italic"),
        "savefig.bbox": None,
        "svg.fonttype": "path",
    }
    width, height = style.width_cm / 2.54, style.height_cm / 2.54
    with rc_context(options):
        figure = Figure(figsize=(width, height), layout="constrained")
        draw_table(figure, table, style)
        if destination is None:
            preview = BytesIO()
            dpi = min(560 / width, 400 / height)
            figure.savefig(preview, format="png", dpi=dpi, transparent=style.transparent)
            return preview.getvalue()

        destination = Path(destination)
        if destination.suffix.lower() == ".png" and width * height * style.dpi**2 > 30_000_000:
            raise ValueError("The PNG exceeds 30 megapixels. Reduce the plot size or resolution.")
        with TemporaryDirectory(dir=destination.parent) as temp:
            stage = Path(temp) / destination.name
            figure.savefig(stage, dpi=style.dpi, transparent=style.transparent)
            stage.replace(destination)
