import logging
import sys
from os.path import abspath
from pathlib import Path

from PySide6 import QtCore, QtWidgets as W

from .model import DensityProfile, Settings


logger = logging.getLogger(__name__)
LABELS = {"apl": "Area per Lipid (APL)", "thickness": "Membrane Thickness",
          "scd": "Deuterium Order Parameter (SCD)", "density": "Density Profile",
          "diffusion": "Lateral Diffusion and MSD", "rdf": "2D Radial Distribution Function"}
TABLE_NAMES = {"area_per_lipid": "Area per Lipid", "apl_species": "Area per Lipid by Species",
               "apl_residue": "Mean Area per Residue", "thickness": "Membrane Thickness", "scd": "SCD",
               "density": "Density Profile", "rdf_2d": "2D RDF",
               "msd": "Lateral MSD", "diffusion": "Diffusion Coefficient and Fit"}
SETTINGS_FILTER = "JSON Files (*.json)"


class AnalysisJob(QtCore.QThread):
    progress = QtCore.Signal(int, int)
    ready = QtCore.Signal(object)
    failed = QtCore.Signal(str)
    cancelled = QtCore.Signal()

    def __init__(self, settings, parent):
        super().__init__(parent)
        self.settings = settings

    def check(self):
        if self.isInterruptionRequested():
            raise InterruptedError

    def run(self):
        try:
            from .analysis import analyze
            result = analyze(self.settings, self.progress.emit, self.check)
            self.check()
        except InterruptedError:
            self.cancelled.emit()
        except ImportError as exc:
            self.failed.emit(f"{exc}\n\nCheck the dependencies in MoleditPy's Python environment.\n{sys.executable}")
        except Exception as exc:
            self.failed.emit(f"{type(exc).__name__}: {exc}")
        else:
            self.ready.emit(result)


class AnalysisDialog(W.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Membrane Analysis")
        self.resize(790, 680)
        self.fields = {}
        self.defaults = Settings()
        self.job = self.result_data = self.canvas = None
        outer = W.QVBoxLayout(self)
        self.tabs = W.QTabWidget()
        outer.addWidget(self.tabs)
        form = self.page("Input and Analyses")
        settings_buttons = W.QHBoxLayout()
        self.load_settings_button = W.QPushButton("Load Settings…")
        self.save_settings_button = W.QPushButton("Save Settings…")
        self.load_settings_button.clicked.connect(self.load_settings)
        self.save_settings_button.clicked.connect(self.save_settings)
        settings_buttons.addWidget(self.load_settings_button)
        settings_buttons.addWidget(self.save_settings_button)
        settings_buttons.addStretch()
        form.addRow("Settings File", settings_buttons)
        self.file_field(form, "topology", "Structure / Topology",
                        "Supported Structures (*.pdb *.psf *.gro *.tpr *.prmtop *.parm7);;"
                        "PDB (*.pdb);;CHARMM / NAMD PSF (*.psf);;GROMACS GRO (*.gro);;"
                        "GROMACS TPR (*.tpr);;AMBER (*.prmtop *.parm7);;All Files (*)")
        self.file_field(form, "trajectory", "Trajectory",
                        "Supported Trajectories (*.trr *.xtc *.dcd *.nc *.mdcrd *.pdb);;"
                        "GROMACS TRR (*.trr);;GROMACS XTC (*.xtc);;DCD (*.dcd);;"
                        "NetCDF (*.nc);;AMBER MDCRD (*.mdcrd);;PDB (*.pdb);;All Files (*)")
        viewer_buttons = W.QHBoxLayout()
        self.viewer_files_button = W.QPushButton("Use Viewer Files")
        self.viewer_files_button.setToolTip(
            "Replace both file fields with the files open in Large System Viewer or MD Trajectory Viewer."
        )
        self.viewer_files_button.clicked.connect(self.use_viewer_files)
        viewer_buttons.addWidget(self.viewer_files_button)
        viewer_buttons.addStretch()
        form.addRow("Main Window", viewer_buttons)
        self.text_field(form, "heads", "Lipid Reference Atoms", "Select one atom per lipid residue. "
                        "For a mixed bilayer, try (resname POPC POPE and name P) or (resname CHOL and name O3).")
        self.fields["axis"] = W.QComboBox()
        self.fields["axis"].addItems(["Z", "Y", "X"])
        form.addRow("Membrane Normal", self.fields["axis"])
        self.number(form, "center_fraction", "Initial Midplane (Box Fraction)", 0., 1., decimals=3)
        self.number(form, "start", "First Frame (0-based)", 0, 2_000_000_000)
        self.number(form, "stop", "Stop Frame (Exclusive)", -1, 2_000_000_000)
        self.fields["stop"].setSpecialValueText("Through Last Frame")
        self.number(form, "stride", "Frame Stride", 1, 2_000_000_000)
        self.number(form, "dt_ps", "Saved Frame Interval (ps)", 0., 1e9, decimals=6)
        self.fields["dt_ps"].setSpecialValueText("Use Trajectory Timing")
        grid = W.QGridLayout()
        self.checks = {}
        for i, (key, label) in enumerate(LABELS.items()):
            box = W.QCheckBox(label)
            box.setChecked(key in self.defaults.analyses)
            self.checks[key] = box
            grid.addWidget(box, i//2, i%2)
        form.addRow("Analyses", grid)
        self.fields["voronoi_apl"] = W.QCheckBox("Calculate periodic Voronoi areas by species and residue")
        form.addRow("APL Options", self.fields["voronoi_apl"])
        self.note(form, "Use a planar bilayer in an orthorhombic periodic box. "
                  "For whole-membrane area, include all lipid species in both leaflets. "
                  "Set the initial midplane near 0 if the bilayer starts across the periodic boundary.")

        form = self.page("SCD")
        self.text_field(form, "carbons", "Acyl Chain Carbons", "MDAnalysis selection within the chosen lipid residues.")
        self.text_field(form, "hydrogens", "Hydrogen / Deuterium",
                        "MDAnalysis selection within the chosen lipid residues.")
        self.fields["named_pairs"] = W.QPlainTextEdit()
        self.fields["named_pairs"].setPlaceholderText("DPPC C32 H2X H2Y\nDPPC C33 H3X H3Y")
        form.addRow("Atom Name Pairs (Optional)", self.fields["named_pairs"])
        self.note(form, "The initial selections target the CHARMM DPPC sn-1 chain. SCD requires explicit H or D atoms. "
                  "Atom name pairs override the selections. Enter one line per carbon using "
                  "RESNAME CARBON HYDROGEN [HYDROGEN ...].")
        form = self.page("Density and RDF")
        self.density_table = W.QTableWidget(0, 2)
        self.density_table.setHorizontalHeaderLabels(["Legend Label", "MDAnalysis Selection"])
        self.density_table.verticalHeader().hide()
        self.density_table.setColumnWidth(0, 172)
        self.density_table.horizontalHeader().setStretchLastSection(True)
        self.density_table.setSelectionBehavior(W.QAbstractItemView.SelectionBehavior.SelectRows)
        self.density_table.setSelectionMode(W.QAbstractItemView.SelectionMode.SingleSelection)
        self.density_table.setMinimumHeight(140)
        self.density_table.setAccessibleName("Density profiles")
        form.addRow(self.density_table)
        profile_buttons = W.QHBoxLayout()
        self.add_profile_button = W.QPushButton("Add Profile")
        self.remove_profile_button = W.QPushButton("Remove Profile")
        self.add_profile_button.clicked.connect(self.add_density_profile)
        self.remove_profile_button.clicked.connect(self.remove_density_profile)
        profile_buttons.addWidget(self.add_profile_button)
        profile_buttons.addWidget(self.remove_profile_button)
        profile_buttons.addStretch()
        form.addRow(profile_buttons)
        self.set_density_profiles(self.defaults.density_groups())
        self.note(form, "Add one row per curve. Double-click to edit a cell. "
                  "A blank legend label uses the selection as the name.")
        self.fields["mass_density"] = W.QCheckBox("Calculate mass density (kg/m³)")
        form.addRow("Density Type", self.fields["mass_density"])
        self.number(form, "density_half_nm", "Density Half-Range (nm)", 0.001, 1e4, decimals=3)
        self.number(form, "bins", "Density Bins", 1, 10000)
        self.text_field(form, "rdf_a", "RDF Group A", "Select from the lipid reference atoms, e.g. resname POPC.")
        self.text_field(form, "rdf_b", "RDF Group B", "Select from the lipid reference atoms, e.g. resname CHOL.")
        self.number(form, "rdf_radius_nm", "Maximum RDF Radius (nm)", 0.001, 1e4, decimals=3)
        self.number(form, "rdf_bins", "RDF Bins", 1, 10000)
        self.note(form, "Number density is reported in atoms/nm³. The 2D RDF uses in-plane distances between "
                  "reference atoms in the same leaflet.")
        form = self.page("Lateral Diffusion")
        self.text_field(form, "diff_selection", "Lipids to Track", "Select from the lipid reference atoms, e.g. resname POPC.")
        self.fields["remove_drift"] = W.QCheckBox("Subtract the mean displacement of all selected lipid reference atoms")
        self.fields["remove_drift"].setChecked(True)
        form.addRow("Drift Correction", self.fields["remove_drift"])
        for key, label in [("fit_start_ps", "Fit Start Lag (ps)"), ("fit_stop_ps", "Fit End Lag (ps)")]:
            self.number(form, key, label, 0., 1e12, decimals=6)
            self.fields[key].setSpecialValueText("Auto")
        self.note(form, "Displacements across periodic boundaries are reconstructed from every saved frame. "
                  "The automatic fit spans about 10–50% of the analyzed duration. "
                  "Use the MSD plot to choose a lag range where the MSD is linear.")

        result_page = W.QWidget()
        self.results_index = self.tabs.addTab(result_page, "Results")
        self.tabs.setTabEnabled(self.results_index, False)
        self.result_layout = W.QVBoxLayout(result_page)
        self.summary = W.QLabel()
        self.summary.setWordWrap(True)
        self.result_layout.addWidget(self.summary)
        self.selector = W.QComboBox()
        self.selector.currentIndexChanged.connect(self.show_table)
        self.export_plot_button = W.QPushButton("Export Plot…")
        self.export_plot_button.setEnabled(False)
        self.export_plot_button.clicked.connect(self.export_plot)
        result_actions = W.QHBoxLayout()
        result_actions.addWidget(self.selector, 1)
        result_actions.addWidget(self.export_plot_button)
        self.result_layout.addLayout(result_actions)
        self.plot_area = W.QVBoxLayout()
        self.result_layout.addLayout(self.plot_area, 2)
        self.table = W.QTableWidget()
        self.table.setEditTriggers(W.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.result_layout.addWidget(self.table, 1)
        self.status = W.QLabel("Choose your input files and analyses.")
        self.status.setWordWrap(True)
        outer.addWidget(self.status)
        buttons = W.QHBoxLayout()
        outer.addLayout(buttons)
        self.bar = W.QProgressBar()
        self.bar.setValue(0)
        buttons.addWidget(self.bar, 1)
        self.start_button = W.QPushButton("Run Analysis")
        self.cancel_button = W.QPushButton("Cancel")
        self.save_button = W.QPushButton("Save Results…")
        self.cancel_button.setEnabled(False)
        self.save_button.setEnabled(False)
        for button, callback in [(self.start_button, self.start), (self.cancel_button, self.cancel),
                                 (self.save_button, self.save)]:
            buttons.addWidget(button)
            button.clicked.connect(callback)
        W.QApplication.instance().aboutToQuit.connect(self.shutdown)

    def page(self, name):
        page = W.QWidget()
        form = W.QFormLayout(page)
        form.setFieldGrowthPolicy(W.QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        scroll = W.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(page)
        self.tabs.addTab(scroll, name)
        return form

    def note(self, form, message):
        label = W.QLabel(message)
        label.setWordWrap(True)
        form.addRow(label)

    def text_field(self, form, key, label, tip):
        field = W.QLineEdit(getattr(self.defaults, key))
        field.setToolTip(tip)
        form.addRow(label, field)
        self.fields[key] = field

    def file_field(self, form, key, label, filters):
        row = W.QHBoxLayout()
        field = self.fields[key] = W.QLineEdit()
        if key == "trajectory":
            field.setPlaceholderText("Optional if the structure contains coordinates, e.g. a multi-model PDB")
        browse = W.QPushButton("Browse…")

        def choose():
            initial = field.text() or self.fields["topology"].text()
            path, _ = W.QFileDialog.getOpenFileName(self, label, initial, filters)
            if path:
                field.setText(path)
        browse.clicked.connect(choose)
        row.addWidget(field)
        row.addWidget(browse)
        form.addRow(label, row)

    def use_viewer_files(self, *, only_if_empty=False):
        topology = self.fields["topology"]
        trajectory = self.fields["trajectory"]
        if self.job is not None or (only_if_empty and (topology.text().strip() or trajectory.text().strip())):
            return

        try:
            structure_path, trajectory_path = self.current_viewer_paths()
        except Exception:
            logger.exception("Unable to read the files open in the viewer")
            if not only_if_empty:
                self.status.setText("Could not read the files open in the viewer.")
            return

        if not structure_path:
            if not only_if_empty:
                self.status.setText("Open a structure in Large System Viewer or MD Trajectory Viewer first.")
            return

        topology.setText(structure_path)
        trajectory.setText(trajectory_path)
        self.status.setText("Copied the file paths from the main window.")

    def current_viewer_paths(self):
        window = self.parentWidget()
        # MD Trajectory Viewer opens its paired files through the same public hub.
        hub = getattr(window, "moleditpy_trajectory", None)
        current = getattr(hub, "current", None)
        if not callable(current):
            return "", ""

        info = current() or {}
        topology = info.get("topology") or ""
        trajectory = info.get("trajectory") or ""

        # Small standalone structures can open without replacing the hub's session.
        get_main_file = getattr(window, "get_current_file_path", None)
        main_file = get_main_file() if callable(get_main_file) else None
        if main_file and Path(main_file).suffix.lower() in {".pdb", ".ent", ".gro", ".xyz", ".sdf"}:
            main_file = abspath(main_file)
            mol = getattr(window, "current_mol", None)
            replaced_molecule = (info.get("mode") == "hybrid" and mol is not None
                                 and not mol.HasProp("moleditpy_trajectory"))
            if not topology or Path(main_file) != Path(topology) or replaced_molecule:
                return main_file, ""
        return topology, trajectory

    def number(self, form, key, label, low, high, decimals=None):
        field = W.QSpinBox() if decimals is None else W.QDoubleSpinBox()
        if decimals is not None:
            field.setDecimals(decimals)
        field.setRange(low, high)
        field.setValue(getattr(self.defaults, key))
        form.addRow(label, field)
        self.fields[key] = field

    def append_density_profile(self, profile):
        row = self.density_table.rowCount()
        self.density_table.insertRow(row)
        for column, text in enumerate((profile.label, profile.selection)):
            self.density_table.setItem(row, column, W.QTableWidgetItem(text))
        self.remove_profile_button.setEnabled(self.density_table.rowCount() > 1)
        return row

    def set_density_profiles(self, profiles):
        self.density_table.setRowCount(0)
        for profile in profiles:
            self.append_density_profile(profile)
        self.density_table.setCurrentCell(0, 1)

    def add_density_profile(self):
        row = self.append_density_profile(DensityProfile(""))
        self.density_table.setCurrentCell(row, 0)
        self.density_table.editItem(self.density_table.item(row, 0))

    def remove_density_profile(self):
        row = self.density_table.currentRow()
        if row >= 0 and self.density_table.rowCount() > 1:
            self.density_table.removeRow(row)
            self.remove_profile_button.setEnabled(self.density_table.rowCount() > 1)

    def settings(self):
        values = {}
        for key, field in self.fields.items():
            if isinstance(field, W.QLineEdit):
                value = field.text().strip()
            elif isinstance(field, W.QComboBox):
                value = field.currentText()
            elif isinstance(field, W.QCheckBox):
                value = field.isChecked()
            elif isinstance(field, W.QPlainTextEdit):
                value = field.toPlainText()
            else:
                value = field.value()
            values[key] = value
        profiles = tuple(
            DensityProfile(selection=self.density_table.item(row, 1).text().strip(),
                           label=self.density_table.item(row, 0).text().strip())
            for row in range(self.density_table.rowCount())
        )
        return Settings(**values, analyses=tuple(k for k, box in self.checks.items() if box.isChecked()),
                        density_selection=profiles[0].selection,
                        density_profiles=profiles if len(profiles) > 1 or profiles[0].label else ())

    def apply_settings(self, settings):
        for key, field in self.fields.items():
            if isinstance(field, (W.QSpinBox, W.QDoubleSpinBox)):
                value = getattr(settings, key)
                if not field.minimum() <= value <= field.maximum():
                    raise ValueError(f"Setting {key} must be between {field.minimum()} and {field.maximum()}.")

        for key, field in self.fields.items():
            value = getattr(settings, key)
            if isinstance(field, W.QLineEdit):
                field.setText(value)
            elif isinstance(field, W.QComboBox):
                field.setCurrentText(value)
            elif isinstance(field, W.QCheckBox):
                field.setChecked(value)
            elif isinstance(field, W.QPlainTextEdit):
                field.setPlainText(value)
            else:
                field.setValue(value)
        for key, box in self.checks.items():
            box.setChecked(key in settings.analyses)
        self.set_density_profiles(settings.density_groups())

    def load_settings(self):
        filename, _ = W.QFileDialog.getOpenFileName(self, "Load Settings", "", SETTINGS_FILTER)
        if not filename:
            return
        try:
            self.apply_settings(Settings.load(filename))
            self.status.setText(f"Settings loaded from {filename}")
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Load Settings Error", str(exc))

    def save_settings(self):
        filename, _ = W.QFileDialog.getSaveFileName(
            self, "Save Settings", "membrane-settings.json", SETTINGS_FILTER
        )
        destination = self.save_destination(filename, ".json")
        if destination is None:
            return
        try:
            self.settings().save(destination)
            self.status.setText(f"Settings saved to {destination}")
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Save Settings Error", str(exc))

    def start(self):
        if self.job is not None:
            return
        settings = self.settings()
        self.job = AnalysisJob(settings, self)
        self.start_button.setEnabled(False)
        self.cancel_button.setEnabled(True)
        self.save_button.setEnabled(False)
        self.tabs.setEnabled(False)
        self.status.setText("Running analysis…")
        self.bar.setValue(0)
        self.job.progress.connect(self.update_progress)
        self.job.ready.connect(self.receive)
        self.job.failed.connect(self.error)
        self.job.cancelled.connect(lambda: self.status.setText("Analysis canceled."))
        self.job.finished.connect(self.job_finished)
        self.job.start()

    def update_progress(self, done, total):
        self.bar.setValue(round(100*done/total))

    def cancel(self):
        if self.job:
            self.job.requestInterruption()
            self.cancel_button.setEnabled(False)
            self.status.setText("Canceling analysis…")

    def shutdown(self):
        if self.job:
            self.job.requestInterruption()
            self.job.wait()

    def reject(self):
        if self.job:
            self.cancel()
        else:
            super().reject()

    def closeEvent(self, event):
        if self.job:
            self.cancel()
            event.ignore()
        else:
            super().closeEvent(event)

    def job_finished(self):
        self.job.deleteLater()
        self.job = None
        self.tabs.setEnabled(True)
        self.start_button.setEnabled(True)
        self.cancel_button.setEnabled(False)
        self.save_button.setEnabled(self.result_data is not None)

    def error(self, message):
        status = "Analysis failed."
        if self.result_data:
            status += " The Results tab shows the previous run."
        self.status.setText(status)
        W.QMessageBox.warning(self, "Analysis Error", message)

    def receive(self, result):
        self.result_data = result
        meta = result.metadata
        counts = ", ".join(f"{name} × {count}" for name, count in meta["lipid_counts"].items())
        frame_label = "frame" if meta["frames"] == 1 else "frames"
        self.summary.setText(f"{Path(meta['settings']['topology']).name}  |  {meta['frames']} {frame_label}  |  {counts}")
        self.selector.blockSignals(True)
        self.selector.clear()
        for key in result.tables:
            self.selector.addItem(TABLE_NAMES[key], key)
        self.selector.blockSignals(False)
        self.tabs.setTabEnabled(self.results_index, True)
        self.tabs.setCurrentIndex(self.results_index)
        self.show_table()
        message = "Analysis complete. Tables show up to 300 rows. CSV exports include all rows."
        if meta["reader_assumed_dt"]:
            message += " The trajectory reader supplied a default time interval."
        self.status.setText(message)

    def show_table(self, *_):
        if not self.result_data or not self.selector.currentData():
            return
        table = self.result_data.tables[self.selector.currentData()]
        self.export_plot_button.setEnabled(bool(table.series))
        self.table.clear()
        self.table.setColumnCount(len(table.columns))
        self.table.setHorizontalHeaderLabels(table.columns)
        self.table.setRowCount(min(300, len(table.rows)))
        for i, row in enumerate(table.rows[:300]):
            for j, value in enumerate(row):
                display = "" if value is None else format(value, ".7g") if isinstance(value, float) else str(value)
                self.table.setItem(i, j, W.QTableWidgetItem(display))
        self.table.resizeColumnsToContents()
        if not self.canvas and table.series:
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            from matplotlib.figure import Figure
            self.canvas = FigureCanvasQTAgg(Figure(figsize=(6, 3), layout="constrained"))
            self.plot_area.addWidget(self.canvas)
        if self.canvas:
            self.canvas.setVisible(bool(table.series))
        if table.series:
            from .plotting import draw_table
            draw_table(self.canvas.figure, table)
            self.canvas.draw_idle()

    def export_plot(self):
        from .plot_export import PlotExportDialog

        name = self.selector.currentData()
        settings = self.result_data.metadata["settings"]
        source = Path(settings["trajectory"] or settings["topology"])
        suggested = source.with_name(f"{source.stem}_{name}")
        dialog = PlotExportDialog(self, self.result_data.tables[name], suggested)
        try:
            dialog.exec()
            if dialog.destination is not None:
                self.status.setText(f"Plot exported to {dialog.destination}")
        finally:
            dialog.deleteLater()

    def save(self):
        table_name = self.selector.currentData()
        settings = self.result_data.metadata["settings"]
        source = Path(settings["trajectory"] or settings["topology"])
        suggested = source.with_name(f"{source.stem}_{table_name}")
        csv_filter = "CSV (Current Table) (*.csv)"
        zip_filter = "ZIP (All Tables and Settings) (*.zip)"
        filename, file_filter = W.QFileDialog.getSaveFileName(
            self, "Save Results", str(suggested), f"{csv_filter};;{zip_filter}"
        )
        archive = file_filter == zip_filter
        destination = self.save_destination(filename, ".zip" if archive else ".csv")
        if destination is None:
            return
        try:
            final = self.result_data.export(destination, None if archive else table_name)
            self.status.setText(f"Results saved to {final}")
        except (OSError, ValueError) as exc:
            W.QMessageBox.warning(self, "Save Error", str(exc))

    def save_destination(self, filename, extension):
        if not filename:
            return None
        destination = Path(filename)
        if destination.suffix.lower() != extension:
            destination = destination.with_name(destination.name + extension)
            # The file dialog checks only the path it returns.
            if destination.exists():
                answer = W.QMessageBox.question(
                    self, "Replace Existing File",
                    f"Replace the existing file {destination.name}?",
                    W.QMessageBox.StandardButton.Yes | W.QMessageBox.StandardButton.No,
                    W.QMessageBox.StandardButton.No,
                )
                if answer != W.QMessageBox.StandardButton.Yes:
                    return None
        return destination
