from math import isfinite

from PySide6 import QtCore, QtGui, QtWidgets as W
from matplotlib.font_manager import get_font_names

from .plotting import PlotStyle, SeriesStyle, grouped_series, installed_plot_font, render_plot


AXIS_VALUES = (("min", "Minimum"), ("max", "Maximum"), ("start", "First Tick"), ("spacing", "Tick Interval"))
MARKERS = (("None", None), ("Point", "."), ("Circle", "o"), ("Square", "s"), ("Diamond", "D"),
           ("Triangle Up", "^"), ("Triangle Down", "v"), ("Star", "*"), ("Plus", "+"), ("Cross", "x"))
JSON_FILTER = "JSON Files (*.json)"


class PlotExportDialog(W.QDialog):
    def __init__(self, parent, table, suggested_path):
        super().__init__(parent)
        self.table = table
        self.suggested_path = suggested_path
        self.destination = None
        self.setWindowTitle("Export Plot")
        self.resize(950, 540)

        x_label = table.columns[table.x]
        self.defaults = PlotStyle(
            xlabel="r (nm)" if x_label == "r_nm" else x_label,
            ylabel=r"$|S_{\mathrm{CD}}|$" if table.ylabel == "|S_CD|" else table.ylabel,
            family="Arial",
            marker="." if len(table.rows) <= 80 or table.group_by else None,
        )
        layout = W.QVBoxLayout(self)
        presets = W.QHBoxLayout()
        self.load_settings_button = W.QPushButton("Load Plot Settings…")
        self.save_settings_button = W.QPushButton("Save Plot Settings…")
        self.load_settings_button.clicked.connect(self.load_plot_settings)
        self.save_settings_button.clicked.connect(self.save_plot_settings)
        presets.addWidget(self.load_settings_button)
        presets.addWidget(self.save_settings_button)
        presets.addStretch()
        layout.addLayout(presets)
        body = W.QHBoxLayout()
        layout.addLayout(body)
        self.fields = {}
        self.axis_numbers = {}
        options = W.QTabWidget()
        options.setMinimumWidth(350)
        body.addWidget(options)

        axes = self.page(options, "Axes")
        categorical = any(isinstance(row[table.x], str) for row in table.rows)
        for axis in ("x", "y"):
            self.text_field(axes, f"{axis}label", f"{axis.upper()}-axis Label")
        self.note(axes, r"Use $S_{CD}$ for a subscript or $x^{2}$ for a superscript.")
        self.axis_row(axes, "", W.QLabel("X Axis"), W.QLabel("Y Axis"))
        for suffix, label in AXIS_VALUES:
            row = []
            for axis in ("x", "y"):
                key = f"{axis}_{suffix}"
                field = W.QLineEdit()
                field.setPlaceholderText("Auto")
                self.fields[key] = field
                self.axis_numbers[key] = f"{axis.upper()} {label}"
                if categorical and axis == "x":
                    field.setEnabled(False)
                    field.setToolTip("The X axis uses category labels.")
                row.append(field)
            self.axis_row(axes, label, *row)
        for label, x_key, y_key in (
            ("Bottom / Left Ticks", "bottom_ticks", "left_ticks"),
            ("Top / Right Ticks", "top_ticks", "right_ticks"),
            ("Ticks Inside", "x_ticks_inside", "y_ticks_inside"),
            ("Ticks Outside", "x_ticks_outside", "y_ticks_outside"),
            ("Bottom / Left Tick Labels", "x_labels", "y_labels"),
            ("Top / Right Tick Labels", "top_labels", "right_labels"),
        ):
            row = []
            for axis, key in (("X", x_key), ("Y", y_key)):
                field = self.fields[key] = W.QCheckBox()
                field.setChecked(getattr(self.defaults, key))
                field.setAccessibleName(f"{axis} Axis: {label}")
                row.append(field)
            self.axis_row(axes, label, *row)
        self.number(axes, "tick_length", "Tick Length (pt)", 0., 20., 2)
        self.number(axes, "axis_width", "Axis and Tick Width (pt)", 0.1, 10., 2)
        self.checkbox(axes, "show_frame", "Show Frame (Top and Right)")
        self.note(axes, "Enter a tick interval to use a custom first tick. Blank limits use the data range.")

        form = self.page(options, "Appearance")
        self.checkbox(form, "show_legend", "Show Legend")

        self.family = W.QComboBox()
        self.family.setEditable(True)
        self.family.setSizeAdjustPolicy(W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.family.setMinimumContentsLength(16)
        self.family.addItems(list(dict.fromkeys(["Arial", "Helvetica", *sorted(get_font_names())])))
        form.addRow("Font Family", self.family)
        self.font_style = W.QComboBox()
        for label, font in (("Regular", ("normal", "normal")),
                            ("Bold", ("bold", "normal")),
                            ("Italic", ("normal", "italic")),
                            ("Bold Italic", ("bold", "italic"))):
            self.font_style.addItem(label, font)
        form.addRow("Font Style", self.font_style)

        self.number(form, "label_size", "Axis Label Size (pt)", 4., 72., 1)
        self.number(form, "tick_size", "Tick and Legend Font Size (pt)", 4., 72., 1)
        self.number(form, "line_width", "Line Width (pt)", 0.1, 15., 2)
        self.color_field(form, "line_color", "Default Line Color")
        marker = self.fields["marker"] = W.QComboBox()
        for name, symbol in MARKERS:
            marker.addItem(name, symbol)
        marker.setCurrentIndex(marker.findData(self.defaults.marker))
        form.addRow("Marker Shape", marker)
        self.number(form, "marker_size", "Marker Size (pt)", 0.1, 72., 2)
        self.checkbox(form, "marker_filled", "Fill Markers")
        self.color_field(form, "marker_color", "Marker Color")

        self.series_fields = {}
        self.series_page(options)

        form = self.page(options, "Image Size")
        self.number(form, "width_cm", "Width (cm)", 5., 50.8, 2)
        self.number(form, "height_cm", "Height (cm)", 5., 50.8, 2)
        self.number(form, "dpi", "PNG Resolution (dpi)", 72, 1200)
        self.checkbox(form, "transparent", "Transparent Background")

        self.preview = W.QLabel()
        self.preview.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
        self.preview.setMinimumSize(560, 400)
        body.addWidget(self.preview, 1)
        self.status = W.QLabel()
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        buttons = W.QDialogButtonBox(W.QDialogButtonBox.StandardButton.Close)
        self.export_button = buttons.addButton("Export…", W.QDialogButtonBox.ButtonRole.ActionRole)
        self.export_button.clicked.connect(self.export_plot)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

        self.preview_timer = QtCore.QTimer(self)
        self.preview_timer.setSingleShot(True)
        self.preview_timer.setInterval(200)
        self.preview_timer.timeout.connect(self.update_preview)
        for field in self.fields.values():
            if isinstance(field, W.QLineEdit):
                signal = field.textChanged
            elif isinstance(field, W.QCheckBox):
                signal = field.toggled
            elif isinstance(field, W.QComboBox):
                signal = field.currentIndexChanged
            else:
                signal = field.valueChanged
            signal.connect(self.queue_preview)
        self.family.currentTextChanged.connect(self.queue_preview)
        self.font_style.currentIndexChanged.connect(self.queue_preview)
        for line_color, fill, fill_color, opacity in self.series_fields.values():
            line_color.textChanged.connect(self.queue_preview)
            fill.toggled.connect(self.queue_preview)
            fill_color.textChanged.connect(self.queue_preview)
            opacity.valueChanged.connect(self.queue_preview)
        self.update_preview()

    def series_page(self, options):
        form = self.page(options, "Series")
        choices = W.QComboBox()
        choices.setAccessibleName("Data Series")
        choices.setSizeAdjustPolicy(W.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        choices.setMinimumContentsLength(20)
        form.addRow("Data Series", choices)
        editors = W.QStackedWidget()
        form.addRow(editors)
        choices.currentIndexChanged.connect(editors.setCurrentIndex)
        for _, curves in grouped_series(self.table):
            for _, label in curves:
                page = W.QWidget()
                settings = W.QFormLayout(page)
                settings.setContentsMargins(0, 0, 0, 0)
                line_color = self.color_editor(settings, "Line Color", "Use default")
                fill = W.QCheckBox("Fill to X Axis (y = 0)")
                settings.addRow(fill)
                fill_color = self.color_editor(settings, "Fill Color", "Use line color")
                opacity = W.QSpinBox()
                opacity.setRange(0, 100)
                opacity.setValue(SeriesStyle().fill_opacity)
                opacity.setSuffix("%")
                settings.addRow("Fill Opacity", opacity)
                editors.addWidget(page)
                choices.addItem(label)
                self.series_fields[label] = (line_color, fill, fill_color, opacity)

    def page(self, tabs, name):
        widget = W.QWidget()
        editor = W.QScrollArea()
        editor.setWidgetResizable(True)
        editor.setWidget(widget)
        tabs.addTab(editor, name)
        return W.QFormLayout(widget)

    def note(self, form, text):
        label = W.QLabel(text)
        label.setWordWrap(True)
        form.addRow(label)

    def axis_row(self, form, label, x_field, y_field):
        row = W.QHBoxLayout()
        for field in (x_field, y_field):
            row.addWidget(field, 1)
        form.addRow(label, row)

    def text_field(self, form, key, label):
        field = self.fields[key] = W.QLineEdit(getattr(self.defaults, key))
        form.addRow(label, field)

    def checkbox(self, form, key, label):
        field = self.fields[key] = W.QCheckBox(label)
        field.setChecked(getattr(self.defaults, key))
        form.addRow(field)

    def color_field(self, form, key, label):
        self.fields[key] = self.color_editor(form, label)

    def color_editor(self, form, label, placeholder="Auto"):
        field = W.QLineEdit()
        field.setPlaceholderText(placeholder)
        field.setToolTip("Enter a color name or hex code, such as #2464a0.")
        button = W.QPushButton("Choose…")
        row = W.QHBoxLayout()
        row.addWidget(field)
        row.addWidget(button)
        form.addRow(label, row)

        def choose():
            current = QtGui.QColor(field.text().strip())
            if not current.isValid():
                current = QtGui.QColor("#1f77b4")
            selected = W.QColorDialog.getColor(current, self, label)
            if selected.isValid():
                field.setText(selected.name())
        button.clicked.connect(choose)
        return field

    def number(self, form, key, label, low, high, decimals=None):
        field = W.QSpinBox() if decimals is None else W.QDoubleSpinBox()
        if decimals is not None:
            field.setDecimals(decimals)
        field.setRange(low, high)
        field.setValue(getattr(self.defaults, key))
        self.fields[key] = field
        form.addRow(label, field)
        return field

    def style(self):
        values = {}
        for key, field in self.fields.items():
            if isinstance(field, W.QLineEdit):
                value = field.text()
                if key in self.axis_numbers:
                    value = self.axis_number(field, self.axis_numbers[key])
                elif key.endswith("_color"):
                    value = value.strip()
            elif isinstance(field, W.QCheckBox):
                value = field.isChecked()
            elif isinstance(field, W.QComboBox):
                value = field.currentData()
            else:
                value = field.value()
            values[key] = value
        family = self.family.currentText().strip() or self.defaults.family
        weight, slant = self.font_style.currentData()
        series_styles = {}
        empty_series = SeriesStyle()
        for label, (line_color, fill, fill_color, opacity) in self.series_fields.items():
            series = SeriesStyle(line_color.text().strip(), fill.isChecked(), fill_color.text().strip(), opacity.value())
            if series != empty_series:
                series_styles[label] = series
        return PlotStyle(**values, family=family, weight=weight, font_style=slant, series_styles=series_styles)

    def axis_number(self, field, label):
        text = field.text().strip()
        if not text:
            return None
        try:
            value = float(text)
            if isfinite(value):
                return value
        except ValueError:
            pass
        raise ValueError(f"{label} must be a finite number or blank for Auto.")

    def apply_style(self, style):
        marker = self.fields["marker"]
        marker_index = 0 if style.marker is None else marker.findData(style.marker)
        if marker_index < 0:
            raise ValueError("The settings file contains an unsupported marker shape.")
        face = (style.weight, style.font_style)
        font_index = next((i for i in range(self.font_style.count()) if self.font_style.itemData(i) == face), -1)
        if font_index < 0:
            raise ValueError("The settings file contains an unsupported font style.")
        for key, field in self.fields.items():
            if isinstance(field, (W.QSpinBox, W.QDoubleSpinBox)):
                if not field.minimum() <= getattr(style, key) <= field.maximum():
                    raise ValueError(f"Plot setting {key} must be between {field.minimum()} and {field.maximum()}.")

        self.family.setCurrentText(style.family)
        self.font_style.setCurrentIndex(font_index)
        for key, field in self.fields.items():
            value = getattr(style, key)
            if isinstance(field, W.QLineEdit):
                field.setText("" if value is None else str(value))
            elif isinstance(field, W.QCheckBox):
                field.setChecked(value)
            elif isinstance(field, W.QComboBox):
                field.setCurrentIndex(marker_index)
            else:
                field.setValue(value)
        empty_series = SeriesStyle()
        for label, (line_color, fill, fill_color, opacity) in self.series_fields.items():
            series = style.series_styles.get(label, empty_series)
            line_color.setText(series.line_color)
            fill.setChecked(series.fill)
            fill_color.setText(series.fill_color)
            opacity.setValue(series.fill_opacity)

    def load_plot_settings(self):
        filename, _ = W.QFileDialog.getOpenFileName(self, "Load Plot Settings", "", JSON_FILTER)
        if not filename:
            return
        try:
            self.apply_style(PlotStyle.load(filename, self.defaults))
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Load Plot Settings Error", str(exc))
            return
        self.update_preview()
        if not self.status.text():
            self.status.setText(f"Plot settings loaded from {filename}")

    def save_plot_settings(self):
        filename, _ = W.QFileDialog.getSaveFileName(self, "Save Plot Settings", "plot-settings.json", JSON_FILTER)
        destination = self.parent().save_destination(filename, ".json")
        if destination is None:
            return
        try:
            self.style().save(destination)
            self.status.setText(f"Plot settings saved to {destination}")
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Save Plot Settings Error", str(exc))

    def queue_preview(self):
        self.preview_timer.start()

    def update_preview(self):
        self.preview_timer.stop()
        try:
            style = self.style()
            png = render_plot(self.table, style)
            family = installed_plot_font(style.family)
        except (ValueError, RuntimeError) as exc:
            self.status.setText(str(exc))
            return
        pixmap = QtGui.QPixmap()
        pixmap.loadFromData(png)
        self.preview.setPixmap(pixmap)
        if family.casefold() != style.family.casefold():
            self.status.setText(f"{style.family} is unavailable. The plot uses {family}.")
        else:
            self.status.clear()

    def export_plot(self):
        png = "PNG Image (*.png)"
        svg = "SVG Vector Image (*.svg)"
        filename, choice = W.QFileDialog.getSaveFileName(
            self, "Export Plot", str(self.suggested_path), f"{png};;{svg}"
        )
        destination = self.parent().save_destination(filename, ".svg" if choice == svg else ".png")
        if destination is None:
            return
        try:
            render_plot(self.table, self.style(), destination)
        except (OSError, ValueError, RuntimeError) as exc:
            W.QMessageBox.warning(self, "Plot Export Error", str(exc))
            return
        self.destination = destination
        self.status.setText(f"Plot exported to {destination}")
