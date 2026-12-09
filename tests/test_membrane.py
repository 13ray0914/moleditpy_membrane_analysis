import csv
from dataclasses import asdict, replace
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from xml.etree import ElementTree
import zipfile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import MDAnalysis as mda
import numpy as np

from membrane_analysis.analysis import analyze, analyze_universe
from membrane_analysis.model import DensityProfile, Settings, Table
from membrane_analysis.observables import BondOrder, diffusion_tables, rdf_counts, voronoi_areas


def make_bilayer(directory):
    pdb = directory / "bilayer.pdb"
    xtc = directory / "motion.xtc"
    lines = ["CRYST1   40.000   40.000   60.000  90.00  90.00  90.00 P 1           1"]
    xyz, bonds = [], []
    for i in range(8):
        x, y, z = 5 + 10*(i % 2), 5 + 10*((i//2) % 2), 10 if i < 4 else 50
        species = "AAA" if i % 2 == 0 else "BBB"
        positions = [(x, y, z), (x, y, z-1), (x, y, z-2) if i%2 == 0 else (x+1, y, z-1)]
        for name, pos in zip(["P", "C22", "H1"], positions):
            serial = len(xyz)+1
            xyz.append(pos)
            lines.append(f"ATOM  {serial:5d} {name:4s} {species} A{i+1:4d}    "
                         + "".join(f"{v:8.3f}" for v in pos) + f"  1.00  0.00          {name[0]:>2s}")
        bonds.append(f"CONECT{3*i+2:5d}{3*i+3:5d}")
    pdb.write_text("\n".join(lines+bonds+["END", ""]), encoding="ascii")
    u = mda.Universe(str(pdb))
    with mda.Writer(str(xtc), n_atoms=len(xyz)) as writer:
        for k in range(16):
            coords = np.array(xyz, dtype=float)
            coords[:12, 0] += 8*k
            coords[12:, 0] -= 8*k
            u.atoms.positions = coords % [40, 40, 60]
            u.trajectory.ts.time = 2*k
            writer.write(u.atoms)
    u.trajectory.close()
    return Settings(str(pdb), str(xtc), ("apl", "thickness", "scd", "density", "rdf", "diffusion"),
                    heads="name P", carbons="name C22", center_fraction=0, stride=3,
                    density_selection="name P", voronoi_apl=True,
                    bins=4, rdf_radius_nm=1.8, rdf_bins=4)


class Analyses(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.s = make_bilayer(self.root)

    def test_all_files_and_units(self):
        result = analyze(self.s)
        t = result.tables
        self.assertEqual(result.metadata["frames"], 6)
        self.assertEqual(result.metadata["lipid_counts"], {"AAA": 4, "BBB": 4})
        np.testing.assert_allclose(np.array(t["area_per_lipid"].rows)[:, 2:], [[16, 4, 4, 4, 4, 4]]*6)
        np.testing.assert_allclose(np.array(t["thickness"].rows)[:, 2], 2, atol=1e-6)
        np.testing.assert_allclose(np.array(t["apl_species"].rows)[:, 2:], 4, atol=1e-6)
        np.testing.assert_allclose([r[-1] for r in t["apl_residue"].rows], 4, atol=1e-6)
        np.testing.assert_allclose([r[-1] for r in t["scd"].rows], [1, 0.5])
        self.assertAlmostEqual(sum(r[1] for r in t["density"].rows)*16, 8)
        self.assertEqual(sum(r[2] for r in t["rdf_2d"].rows), 24*6)
        rdf = np.array(t["rdf_2d"].rows)
        np.testing.assert_allclose(rdf[:, 3], np.pi*np.diff(np.linspace(0, 1.8, 5)**2)*24*6/16)
        msd = np.array([r[:3] for r in t["msd"].rows])
        np.testing.assert_allclose(msd[:, 1], (msd[:, 0]*0.4)**2, atol=1e-5)
        slope = np.polyfit(msd[1:, 0], msd[1:, 1], 1)[0]
        self.assertAlmostEqual(t["diffusion"].rows[0][0], slope/4)
        self.assertAlmostEqual(t["diffusion"].rows[0][1], slope/400)
        saved = result.save(self.root)
        self.assertEqual(json.loads((saved/"analysis.json").read_text(encoding="utf8"))["frames"], 6)
        self.assertEqual(Settings.load(saved/"analysis.json"), self.s)
        for name, table in t.items():
            with (saved/f"{name}.csv").open(encoding="utf-8-sig", newline="") as handle:
                rows = list(csv.reader(handle))
            self.assertEqual(len(rows), len(table.rows)+1)
            self.assertEqual(rows[0], list(table.columns))

    def test_structure_and_trajectory_formats(self):
        u = mda.Universe(self.s.topology, self.s.trajectory)
        self.addCleanup(u.trajectory.close)
        gro = self.root/"bilayer.gro"
        psf = self.root/"bilayer.psf"
        u.atoms.write(str(gro))
        atom_lines = [f"{a.index+1} LIP {a.resid} {a.resname} {a.name} {a.type} 0.0 {a.mass} 0"
                      for a in u.atoms]
        psf.write_text("\n".join(["PSF NAMD", "", "0 !NTITLE", "", f"{len(u.atoms)} !NATOM",
                                  *atom_lines, ""]), encoding="ascii")
        paths = [self.s.trajectory]
        for suffix in ("trr", "dcd"):
            path = str(self.root/f"motion.{suffix}")
            with mda.Writer(path, n_atoms=len(u.atoms)) as writer:
                for ts in u.trajectory:
                    writer.write(u.atoms)
            paths.append(path)
        for structure in (self.s.topology, str(gro), str(psf)):
            for trajectory in paths:
                with self.subTest(structure=Path(structure).suffix, trajectory=Path(trajectory).suffix):
                    s = replace(self.s, topology=structure, trajectory=trajectory, analyses=("thickness",))
                    result = analyze(s)
                    self.assertEqual(result.metadata["last_frame"], 15)
                    np.testing.assert_allclose([row[-1] for row in result.tables["thickness"].rows], 2)
        with self.assertRaisesRegex(ValueError, "PSF.*coordinate trajectory"):
            analyze(replace(self.s, topology=str(psf), trajectory=""))

    def test_selection_and_mass(self):
        s = replace(self.s, analyses=("scd", "density"), mass_density=True,
                    named_pairs="AAA C22 H1", dt_ps=10)
        r = analyze(s)
        self.assertEqual(r.tables["scd"].rows[0][:4], (22, "AAA", "C22", ""))
        self.assertAlmostEqual(sum(v for _, v in r.tables["density"].rows)*16,
                               8*30.974*1.66053906660, places=3)
        self.assertEqual(r.metadata["last_time_ps"], 150)
        with self.assertRaisesRegex(ValueError, "RDF"):
            analyze(replace(self.s, rdf_radius_nm=3))
        with self.assertRaisesRegex(ValueError, "exactly one reference atom"):
            analyze(replace(self.s, heads="all"))

    def test_density_profiles_match_independent_calculations(self):
        profiles = (
            DensityProfile("resname AAA and name P", "AAA"),
            DensityProfile("resname BBB and name P", "BBB"),
            DensityProfile("name P", "All headgroups"),
        )
        for mass_density, unit in ((False, "atoms/nm³"), (True, "kg/m³")):
            with self.subTest(mass_density=mass_density):
                settings = replace(self.s, analyses=("density",), mass_density=mass_density)
                table = analyze(replace(settings, density_profiles=profiles)).tables["density"]
                self.assertEqual(table.columns, ("z_nm", *(f"{p.label} [{unit}]" for p in profiles)))
                self.assertEqual(table.series_labels, tuple(p.label for p in profiles))
                combined = np.asarray(table.rows)
                for index, profile in enumerate(profiles, start=1):
                    single = analyze(replace(settings, density_selection=profile.selection)).tables["density"]
                    np.testing.assert_allclose(combined[:, [0, index]], single.rows)
                np.testing.assert_allclose(combined[:, 1] + combined[:, 2], combined[:, 3])

        duplicate = (profiles[0], replace(profiles[1], label=profiles[0].label))
        with self.assertRaisesRegex(ValueError, "labels must be unique"):
            analyze(replace(self.s, analyses=("density",), density_profiles=duplicate))

    def test_numerical_methods(self):
        rng = np.random.default_rng(541)
        xy = rng.random((35, 2))*[4, 8]
        np.testing.assert_allclose(sum(voronoi_areas(xy, np.array([4., 8.]))), 32)
        positions = rng.normal(size=(97, 44, 2)).cumsum(axis=0)
        table, _ = diffusion_tables(positions, np.arange(97), 5, 32, lambda: None)
        for lag in (1, 5, 20, 48):
            msd = np.sum((positions[lag:] - positions[:-lag])**2, axis=2).mean()
            self.assertAlmostEqual(table.rows[lag][1], msd)
        a = np.array([True, True, False, True])
        b = np.array([False, True, True, True])
        side = np.array([True, True, True, False])
        hist, scale = rdf_counts(np.array([[.1,0],[1,0],[3.9,0],[2,0]]), np.array([4,4]),
                                 side, a, b, np.array([0, .5, 2]))
        np.testing.assert_array_equal(hist, [1, 2])
        self.assertEqual(scale, 3/16)

    def test_scd_carbon_numbers_and_absolute_mean(self):
        names = ["P", "C21", "O21", "C31", "O31", "C22", "H2R", "C32", "H2X", "C310", "H10X"]
        u = mda.Universe.empty(len(names), n_residues=1, atom_resindex=np.zeros(len(names), dtype=int))
        u.add_TopologyAttr("names", names)
        u.add_TopologyAttr("resnames", ["DPPC"])
        settings = replace(self.s, named_pairs="DPPC C22 H2R\nDPPC C32 H2X\nDPPC C310 H10X")
        order = BondOrder(u, u.atoms[:1], settings)
        coords = np.zeros((len(names), 3))
        coords[[6, 8, 10], 2] = 1
        order.sample(coords, np.array([10, 10, 10]), 2)
        coords[[6, 8, 10]] = [1, 0, 0]
        order.sample(coords, np.array([10, 10, 10]), 2)
        rows = order.table().rows
        self.assertEqual([r[:4] for r in rows], [(2, "DPPC", "C22", "sn-2"),
                                                (2, "DPPC", "C32", "sn-1"),
                                                (10, "DPPC", "C310", "sn-1")])
        self.assertEqual([r[-1] for r in rows], [0.25, 0.25, 0.25])

    def test_changing_box_and_rotated_normal(self):
        u = mda.Universe(self.s.topology)
        original = u.atoms.positions.copy()
        frames, boxes = [], []
        for i in range(8):
            coords = original.copy()
            coords[:, 0] = (coords[:, 0] + 9*i) % (40+i)
            frames.append(coords[:, [2, 0, 1]])
            boxes.append([60, 40+i, 40, 90, 90, 90])
        u.load_new(np.array(frames), dimensions=np.array(boxes), dt=2)
        s = replace(self.s, axis="X", stride=1, rdf_radius_nm=1.8, remove_drift=False)
        r = analyze_universe(u, s, lambda *args: None, lambda: None)
        expected_area = np.array([4*(4+i/10) for i in range(8)])
        np.testing.assert_allclose([row[2] for row in r.tables["area_per_lipid"].rows], expected_area)
        np.testing.assert_allclose([row[2] for row in r.tables["thickness"].rows], 2)
        self.assertAlmostEqual(sum(row[1] for row in r.tables["density"].rows), (8/expected_area).mean())
        # Sites that crossed at the previous step carry an image jump of one
        # old box. TOR sums minimum-image increments in each current box.
        wrapped = np.array(frames)[:, ::3, 1]/10
        expected = np.zeros_like(wrapped)
        for i in range(1, len(wrapped)):
            delta = wrapped[i] - wrapped[i-1]
            length = (40+i)/10
            expected[i] = expected[i-1] + delta - length*np.round(delta/length)
        for lag, row in enumerate(r.tables["msd"].rows[1:], 1):
            self.assertAlmostEqual(row[1], ((expected[lag:] - expected[:-lag])**2).mean(), places=5)
        u.trajectory.close()

    def test_import_current_viewer_files(self):
        from PySide6 import QtCore, QtWidgets
        from moleditpy.plugins.plugin_interface import PluginContext
        from moleditpy.plugins.plugin_manager import PluginManager
        from rdkit import Chem

        from membrane_analysis import PLUGIN_NAME, initialize

        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        host = QtWidgets.QMainWindow()

        def close_host():
            host.close()
            host.deleteLater()
            app.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)

        self.addCleanup(close_host)
        manager = PluginManager(host)
        initialize(PluginContext(manager, PLUGIN_NAME))
        action = next(a for a in manager.menu_actions if a["path"] == "Plugin/Analysis/Membrane Analysis")
        info = {"topology": self.s.topology, "trajectory": self.s.trajectory, "mode": "hybrid"}
        main_file = self.s.topology
        host.moleditpy_trajectory = SimpleNamespace(current=lambda: info)
        host.get_current_file_path = lambda: main_file
        host.current_mol = Chem.Mol()
        host.current_mol.SetProp("moleditpy_trajectory", "{}")
        action["callback"]()
        dialog = manager.get_window(PLUGIN_NAME, "membrane_analysis")
        self.addCleanup(dialog.close)
        topology = dialog.fields["topology"]
        trajectory = dialog.fields["trajectory"]
        self.assertEqual((topology.text(), trajectory.text()), (self.s.topology, self.s.trajectory))

        # A small file opened again on its own can leave the old hub session in place.
        host.current_mol = Chem.Mol()
        dialog.viewer_files_button.click()
        self.assertEqual((topology.text(), trajectory.text()), (self.s.topology, ""))

        topology.setText("manual.psf")
        trajectory.setText(self.s.trajectory)
        info = None
        main_file = str(self.root / "structure.gro")
        dialog.fields["stride"].setValue(7)
        action["callback"]()
        self.assertEqual((topology.text(), trajectory.text()), ("manual.psf", self.s.trajectory))

        dialog.viewer_files_button.click()
        self.assertEqual((topology.text(), trajectory.text()), (main_file, ""))
        self.assertEqual(dialog.settings().stride, 7)

        last_topology = main_file
        main_file = None
        dialog.viewer_files_button.click()
        self.assertEqual((topology.text(), trajectory.text()), (last_topology, ""))
        self.assertIn("Open a structure", dialog.status.text())
        app.processEvents()

    def test_host_menu_worker_plots_and_export(self):
        from PySide6 import QtCore, QtWidgets
        from moleditpy.plugins.plugin_manager import PluginManager
        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        host = QtWidgets.QMainWindow()
        manager = PluginManager(host)
        manager.plugin_dir = str(self.root/"plugins")
        package = self.root/"membrane.zip"
        with zipfile.ZipFile(package, "w") as archive:
            for source in (Path(__file__).resolve().parents[1]/"membrane_analysis").glob("*.py"):
                archive.write(source, f"membrane_analysis/{source.name}")
        ok, message = manager.install_plugin(str(package))
        self.assertTrue(ok, message)
        manager.discover_plugins()
        action = next(a for a in manager.menu_actions if a["path"] == "Plugin/Analysis/Membrane Analysis")
        action["callback"]()
        dialog = manager.get_window("Membrane Analysis", "membrane_analysis")
        action["callback"]()
        self.assertTrue(dialog.isVisible())
        defaults = dialog.settings()
        self.assertEqual(defaults.analyses, ("scd",))
        self.assertEqual(defaults.heads, "resname DPPC and name P")
        self.assertEqual(defaults.carbons, "name C3[2-9] C31[0-6]")
        self.assertEqual(defaults.hydrogens, "name H*")
        self.assertEqual(defaults.named_pairs, "")
        self.assertEqual((defaults.axis, defaults.start, defaults.stop, defaults.stride), ("Z", 0, -1, 1))
        self.assertEqual(dialog.tabs.tabText(0), "Input and Analyses")
        self.assertEqual(dialog.start_button.text(), "Run Analysis")
        dialog.fields["topology"].setText(self.s.topology)
        dialog.fields["trajectory"].setText(self.s.trajectory)
        dialog.fields["heads"].setText(self.s.heads)
        dialog.fields["carbons"].setText(self.s.carbons)
        dialog.fields["center_fraction"].setValue(0)
        dialog.set_density_profiles((
            DensityProfile("resname AAA", "Species A"),
            DensityProfile("resname BBB", "Species B"),
        ))
        for cb in dialog.checks.values():
            cb.setChecked(True)
        dialog.start_button.click()
        loop = QtCore.QEventLoop()
        dialog.job.finished.connect(loop.quit)
        QtCore.QTimer.singleShot(30000, loop.quit)
        with patch.object(QtWidgets.QMessageBox, "warning") as warning:
            loop.exec()
            app.processEvents()
        warning.assert_not_called()
        self.assertIsNotNone(dialog.result_data)
        for i in range(dialog.selector.count()):
            dialog.selector.setCurrentIndex(i)
            self.assertTrue(dialog.table.rowCount())
        dialog.selector.setCurrentIndex(dialog.selector.findData("density"))
        axis = dialog.canvas.figure.axes[0]
        self.assertEqual([line.get_label() for line in axis.lines], ["Species A", "Species B"])
        self.assertEqual(len({line.get_color() for line in axis.lines}), 2)
        self.assertEqual(dialog.table.columnCount(), 3)
        dialog.selector.setCurrentIndex(dialog.selector.findData("scd"))
        axis = dialog.canvas.figure.axes[0]
        self.assertEqual(axis.get_xlabel(), "Carbon Number")
        self.assertEqual(axis.get_ylabel(), "|S_CD|")
        self.assertEqual([line.get_label() for line in axis.lines], ["AAA", "BBB"])
        self.assertEqual([float(line.get_ydata()[0]) for line in axis.lines], [1, 0.5])
        csv_filter = "CSV (Current Table) (*.csv)"
        zip_filter = "ZIP (All Tables and Settings) (*.zip)"
        csv_path = self.root/"My SCD results.csv"
        with patch.object(QtWidgets.QFileDialog, "getSaveFileName",
                          return_value=(str(csv_path.with_suffix("")), csv_filter)) as chooser:
            dialog.save_button.click()
        self.assertIn("motion_scd", chooser.call_args.args[2])
        self.assertEqual(chooser.call_args.args[3], f"{csv_filter};;{zip_filter}")
        original_csv = csv_path.read_bytes()
        rows = list(csv.reader(original_csv.decode("utf-8-sig").splitlines()))
        table = dialog.result_data.tables["scd"]
        self.assertEqual(rows[0], list(table.columns))
        self.assertEqual(len(rows), len(table.rows) + 1)

        with (patch.object(QtWidgets.QFileDialog, "getSaveFileName",
                           return_value=(str(csv_path.with_suffix("")), csv_filter)),
              patch.object(QtWidgets.QMessageBox, "question",
                           return_value=QtWidgets.QMessageBox.StandardButton.No) as question,
              patch.object(dialog.result_data, "export") as export):
            dialog.save_button.click()
        question.assert_called_once()
        export.assert_not_called()

        archive_path = self.root/"All membrane results.zip"
        with patch.object(QtWidgets.QFileDialog, "getSaveFileName", return_value=(str(archive_path), zip_filter)):
            dialog.save_button.click()
        with zipfile.ZipFile(archive_path) as saved:
            self.assertIsNone(saved.testzip())
            self.assertEqual(set(saved.namelist()),
                             {"analysis.json"} | {f"{name}.csv" for name in dialog.result_data.tables})
            self.assertEqual(saved.read("scd.csv"), original_csv)
            self.assertEqual(json.loads(saved.read("analysis.json"))["frames"], 16)

        from PIL import Image
        from matplotlib.figure import Figure
        from PySide6.QtTest import QTest
        from membrane_analysis.plot_export import PlotExportDialog
        from membrane_analysis.plotting import PlotStyle, draw_table
        dialog.selector.setCurrentIndex(dialog.selector.findData("diffusion"))
        self.assertFalse(dialog.export_plot_button.isEnabled())
        dialog.selector.setCurrentIndex(dialog.selector.findData("rdf_2d"))
        self.assertTrue(dialog.export_plot_button.isEnabled())

        path = self.root / "Styled RDF"

        def configure_plot(export_dialog):
            export_dialog.show()
            initial_preview = export_dialog.preview.pixmap().cacheKey()
            export_dialog.fields["xlabel"].setText("Distance (nm)")
            export_dialog.fields["ylabel"].setText(r"$g_{AB}(r)$")
            export_dialog.fields["width_cm"].setValue(12.7)
            export_dialog.fields["height_cm"].setValue(7.62)
            export_dialog.fields["dpi"].setValue(144)
            export_dialog.fields["transparent"].setChecked(True)
            export_dialog.fields["marker"].setCurrentText("Square")
            export_dialog.fields["marker_size"].setValue(9.5)
            export_dialog.fields["marker_filled"].setChecked(False)
            export_dialog.fields["marker_color"].setText("#ff0000")
            export_dialog.fields["line_color"].setText("#123456")
            export_dialog.fields["line_width"].setValue(2.4)
            export_dialog.fields["x_min"].setText("0.1")
            export_dialog.fields["x_max"].setText("0.9")
            export_dialog.fields["x_start"].setText("0.2")
            export_dialog.fields["x_spacing"].setText("0.2")
            export_dialog.fields["y_min"].setText("0")
            export_dialog.fields["y_max"].setText("6")
            export_dialog.fields["y_spacing"].setText("2")
            export_dialog.fields["y_labels"].setChecked(False)
            export_dialog.fields["tick_length"].setValue(6)
            export_dialog.fields["axis_width"].setValue(1.4)
            export_dialog.fields["show_frame"].setChecked(False)
            export_dialog.family.setCurrentText("DejaVu Sans")
            export_dialog.font_style.setCurrentText("Bold Italic")
            self.assertTrue(export_dialog.preview_timer.isActive())
            QTest.qWait(export_dialog.preview_timer.interval() + 100)
            self.assertFalse(export_dialog.preview.pixmap().isNull())
            self.assertNotEqual(initial_preview, export_dialog.preview.pixmap().cacheKey())
            self.assertFalse(export_dialog.status.text())

            preset = self.root / "RDF Plot Template.json"
            style = export_dialog.style()
            with patch.object(QtWidgets.QFileDialog, "getSaveFileName",
                              return_value=(str(preset.with_suffix("")), "")):
                export_dialog.save_settings_button.click()
            self.assertEqual(PlotStyle.load(preset, export_dialog.defaults), style)
            export_dialog.apply_style(export_dialog.defaults)
            self.assertTrue(export_dialog.fields["show_frame"].isChecked())
            with patch.object(QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(preset), "")):
                export_dialog.load_settings_button.click()
            self.assertEqual(export_dialog.style(), style)
            self.assertFalse(export_dialog.preview_timer.isActive())
            self.assertTrue(export_dialog.status.text().startswith("Plot settings loaded"))

            invalid = self.root / "Invalid plot preset.json"
            invalid.write_text(json.dumps({"plot_style": {"label_size": -3, "show_frame": True}}), encoding="utf-8")
            with (patch.object(QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(invalid), "")),
                  patch.object(QtWidgets.QMessageBox, "warning") as rejected):
                export_dialog.load_settings_button.click()
            rejected.assert_called_once()
            self.assertEqual(export_dialog.style(), style)

            figure = Figure()
            draw_table(figure, export_dialog.table, export_dialog.style())
            axis = figure.axes[0]
            np.testing.assert_allclose(axis.get_xlim(), (0.1, 0.9))
            np.testing.assert_allclose(axis.get_ylim(), (0, 6))
            np.testing.assert_allclose(axis.get_xticks(), (0.2, 0.4, 0.6, 0.8))
            np.testing.assert_allclose(axis.get_yticks(), (0, 2, 4, 6))
            self.assertEqual(len(axis.get_xticklabels()), 4)
            self.assertFalse(axis.get_yticklabels())
            self.assertFalse(axis.yaxis.get_offset_text().get_visible())
            self.assertTrue(axis.spines["bottom"].get_visible())
            self.assertTrue(axis.spines["left"].get_visible())
            self.assertFalse(axis.spines["top"].get_visible())
            self.assertFalse(axis.spines["right"].get_visible())
            line = axis.lines[0]
            self.assertEqual(line.get_linewidth(), 2.4)
            self.assertEqual(line.get_color(), "#123456")
            self.assertEqual(line.get_marker(), "s")
            self.assertEqual(line.get_markersize(), 9.5)
            self.assertEqual(line.get_markerfacecolor(), "none")
            self.assertEqual(line.get_markeredgecolor(), "#ff0000")
            for extension, choice in (("png", "PNG Image (*.png)"), ("svg", "SVG Vector Image (*.svg)")):
                with patch.object(QtWidgets.QFileDialog, "getSaveFileName", return_value=(str(path), choice)):
                    export_dialog.export_button.click()
                destination = path.with_suffix(f".{extension}")
                self.assertTrue(destination.is_file())
                self.assertTrue(export_dialog.isVisible())
                self.assertEqual(export_dialog.status.text(), f"Plot exported to {destination}")
                self.assertEqual(export_dialog.style(), style)

            buttons = export_dialog.findChild(QtWidgets.QDialogButtonBox)
            buttons.button(QtWidgets.QDialogButtonBox.StandardButton.Close).click()
            self.assertFalse(export_dialog.isVisible())
            return export_dialog.result()

        with (patch.object(PlotExportDialog, "exec", configure_plot),
              patch.object(QtWidgets.QMessageBox, "warning") as warning):
            dialog.export_plot_button.click()
        warning.assert_not_called()
        self.assertEqual(dialog.status.text(), f"Plot exported to {path.with_suffix('.svg')}")
        with Image.open(path.with_suffix(".png")) as image:
            self.assertEqual(image.size, (720, 432))
            self.assertEqual(image.getpixel((0, 0))[3], 0)
        svg_path = path.with_suffix(".svg")
        svg = ElementTree.parse(svg_path).getroot()
        self.assertEqual((svg.get("width"), svg.get("height")), ("360pt", "216pt"))
        svg_text = svg_path.read_text(encoding="utf-8")
        self.assertIn("Distance (nm)", svg_text)
        self.assertIn(r"$g_{AB}(r)$", svg_text)
        self.assertIn("DejaVuSans-BoldOblique", svg_text)
        self.assertIn("stroke: #123456", svg_text)
        self.assertIn("stroke: #ff0000", svg_text)
        self.assertEqual(dialog.canvas.figure.axes[0].get_xlabel(), "r_nm")
        dialog.close()
        host.close()

    def test_settings_file_round_trip_and_invalid_load(self):
        from PySide6 import QtWidgets
        from membrane_analysis.dialog import AnalysisDialog

        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        dialog = AnalysisDialog()
        legacy = asdict(self.s)
        legacy.pop("density_profiles")
        old_path = self.root / "old density settings.json"
        old_path.write_text(json.dumps({"settings": legacy}), encoding="utf-8")
        with patch.object(QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(old_path), "")):
            dialog.load_settings_button.click()
        self.assertEqual(dialog.density_table.rowCount(), 1)
        self.assertEqual(dialog.density_table.item(0, 1).text(), self.s.density_selection)

        dialog.add_profile_button.click()
        self.assertEqual(dialog.density_table.rowCount(), 2)
        dialog.remove_profile_button.click()
        self.assertEqual(dialog.density_table.rowCount(), 1)
        preset = replace(self.s, topology="膜 simulation.psf", analyses=("scd", "diffusion", "rdf"),
                         axis="X", center_fraction=0.35, start=2, stop=14, dt_ps=1.25,
                         named_pairs="AAA C22 H1\nBBB C22 H1", mass_density=True,
                         rdf_a="resname AAA", rdf_b="resname BBB", rdf_radius_nm=1.5,
                         diff_selection="resname AAA", remove_drift=False, fit_stop_ps=20,
                         density_profiles=(DensityProfile("name P", "Headgroups"),
                                           DensityProfile("resname AAA", "Species A")))
        dialog.apply_settings(preset)
        self.assertEqual(asdict(dialog.settings()), asdict(preset))
        path = self.root / "Reusable RDF settings.json"
        with patch.object(QtWidgets.QFileDialog, "getSaveFileName", return_value=(str(path.with_suffix("")), "")):
            dialog.save_settings_button.click()
        self.assertEqual(Settings.load(path), preset)

        dialog.apply_settings(Settings())
        with patch.object(QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(path), "")):
            dialog.load_settings_button.click()
        self.assertEqual(asdict(dialog.settings()), asdict(preset))
        self.assertTrue(dialog.status.text().startswith("Settings loaded from"))

        bad_path = self.root / "invalid.json"
        for invalid in ("{", json.dumps({"settings": {"axis": "W"}}),
                        json.dumps({"settings": {"mass_density": "true"}}),
                        json.dumps({"settings": {"density_profiles": [{"selection": 3}]}}),
                        json.dumps({"settings": {**asdict(preset), "rdf_radius_nm": 0, "heads": "all"}})):
            bad_path.write_text(invalid, encoding="utf-8")
            with (patch.object(QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(bad_path), "")),
                  patch.object(QtWidgets.QMessageBox, "warning") as warning):
                dialog.load_settings_button.click()
            warning.assert_called_once()
            self.assertEqual(asdict(dialog.settings()), asdict(preset))
        dialog.close()
        app.processEvents()

    def test_plot_series_colors_fill_and_preset(self):
        from matplotlib.colors import to_rgba
        from matplotlib.figure import Figure
        from PySide6 import QtWidgets
        from PySide6.QtTest import QTest
        from membrane_analysis.dialog import AnalysisDialog
        from membrane_analysis.plot_export import PlotExportDialog
        from membrane_analysis.plotting import PlotStyle, draw_table

        app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        dialog = AnalysisDialog()
        table = Table(("z_nm", "A [kg/m³]", "B [kg/m³]", "C [kg/m³]"),
                      [(-1, 1, None, 2), (0, 3, 2, 2), (1, 2, 3, 2)],
                      0, (1, 2, 3), "Mass density", series_labels=("A", "B", "C"))
        plot = PlotExportDialog(dialog, table, self.root/"profiles")
        choices = next(box for box in plot.findChildren(QtWidgets.QComboBox) if box.accessibleName() == "Data Series")
        self.assertEqual([choices.itemText(index) for index in range(choices.count())], ["A", "B", "C"])
        start_preview = plot.preview.pixmap().cacheKey()
        a_color, a_fill, a_fill_color, a_opacity = plot.series_fields["A"]
        a_color.setText("#123456")
        a_fill.setChecked(True)
        a_fill_color.setText("#7733cc")
        a_opacity.setValue(35)
        choices.setCurrentText("B")
        b_color, b_fill, _, _ = plot.series_fields["B"]
        b_color.setText("#ff6611")
        b_fill.setChecked(True)
        for key, checked in {
            "show_legend": False,
            "top_ticks": True, "right_ticks": True,
            "bottom_ticks": False,
            "top_labels": True, "right_labels": True,
            "x_labels": False, "y_labels": False,
            "x_ticks_inside": True, "x_ticks_outside": False,
            "y_ticks_inside": True,
        }.items():
            plot.fields[key].setChecked(checked)
        QTest.qWait(plot.preview_timer.interval() + 100)
        self.assertFalse(plot.status.text())
        self.assertNotEqual(start_preview, plot.preview.pixmap().cacheKey())
        style = plot.style()

        figure = Figure()
        draw_table(figure, table)
        automatic_color = figure.axes[0].lines[2].get_color()
        self.assertIsNotNone(figure.axes[0].get_legend())
        draw_table(figure, table, style)
        axis = figure.axes[0]
        self.assertEqual([line.get_color() for line in axis.lines], ["#123456", "#ff6611", automatic_color])
        self.assertIsNone(axis.get_legend())
        x_tick = axis.xaxis.get_major_ticks()[0]
        y_tick = axis.yaxis.get_major_ticks()[0]
        self.assertFalse(x_tick.tick1line.get_visible())
        self.assertTrue(x_tick.tick2line.get_visible())
        self.assertFalse(x_tick.label1.get_visible())
        self.assertTrue(x_tick.label2.get_visible())
        self.assertTrue(y_tick.tick1line.get_visible())
        self.assertTrue(y_tick.tick2line.get_visible())
        self.assertFalse(y_tick.label1.get_visible())
        self.assertTrue(y_tick.label2.get_visible())
        self.assertEqual(x_tick.get_tickdir(), "in")
        self.assertEqual(y_tick.get_tickdir(), "inout")
        self.assertTrue(axis.yaxis.get_offset_text().get_visible())
        self.assertEqual(len(axis.collections), 2)
        np.testing.assert_allclose(axis.collections[0].get_facecolors()[0], to_rgba("#7733cc", 0.35))
        np.testing.assert_allclose(axis.collections[1].get_facecolors()[0], to_rgba("#ff6611", 0.25))
        self.assertEqual(axis.collections[0].get_paths()[0].vertices[:, 1].min(), 0)
        draw_table(figure, table, replace(style, x_ticks_inside=False, y_ticks_inside=False))
        axis = figure.axes[0]
        x_tick = axis.xaxis.get_major_ticks()[0]
        y_tick = axis.yaxis.get_major_ticks()[0]
        self.assertFalse(x_tick.tick1line.get_visible())
        self.assertFalse(x_tick.tick2line.get_visible())
        self.assertTrue(x_tick.label2.get_visible())
        self.assertEqual(y_tick.get_tickdir(), "out")

        preset = self.root/"series style.json"
        with patch.object(QtWidgets.QFileDialog, "getSaveFileName", return_value=(str(preset), "")):
            plot.save_settings_button.click()
        self.assertEqual(PlotStyle.load(preset, plot.defaults), style)
        plot.apply_style(plot.defaults)
        self.assertFalse(a_fill.isChecked())
        self.assertTrue(plot.fields["show_legend"].isChecked())
        self.assertFalse(plot.fields["top_ticks"].isChecked())
        with patch.object(QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(preset), "")):
            plot.load_settings_button.click()
        self.assertEqual(plot.style(), style)
        self.assertEqual(plot.series_fields["A"][0].text(), "#123456")

        svg = self.root/"series plot.svg"
        with patch.object(QtWidgets.QFileDialog, "getSaveFileName",
                          return_value=(str(svg), "SVG Vector Image (*.svg)")):
            plot.export_button.click()
        contents = svg.read_text(encoding="utf-8")
        self.assertIn("fill: #7733cc", contents)
        self.assertIn("stroke: #123456", contents)
        self.assertIn("stroke: #ff6611", contents)
        self.assertFalse(any(element.get("id", "").startswith("legend_") for element in ElementTree.parse(svg).iter()))
        plot.close()
        dialog.close()
        app.processEvents()
