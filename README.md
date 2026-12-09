# Membrane Analysis for MoleditPy

Analyze planar lipid bilayers from molecular dynamics structures and trajectories. The plugin calculates deuterium order parameters (SCD), area per lipid, membrane thickness, density profiles, lateral diffusion, and two-dimensional radial distribution functions (RDFs). It was inspired by MEMBPLUGIN. Match the reference atoms and observable definitions when comparing results. [MEMBPLUGIN paper](https://doi.org/10.1093/bioinformatics/btu037)

## Installation

Install `Membrane_Analysis.zip` using the **Plugin Manager** in MoleditPy 5. For a manual installation, copy the `membrane_analysis` folder containing `__init__.py` into `~/.moleditpy/plugins/`. Reload the plugins or restart MoleditPy, then open **Plugin → Analysis → Membrane Analysis**. [MoleditPy plugin documentation](https://hiroyokoyama.github.io/python_molecular_editor/docs/PLUGIN_DEVELOPMENT_MANUAL_V5.html)

Install MDAnalysis, NumPy, SciPy, and Matplotlib in the same Python environment as MoleditPy. On Windows, if the Python launcher points to MoleditPy's Python 3.14 environment, use:

```powershell
py -3.14 -m pip install "MDAnalysis>=2.10,<3" numpy scipy "matplotlib>=3.8"
```

If the launcher does not list that interpreter, use the full path to the Python executable used by MoleditPy.

## Quick start for DPPC sn-1

The plugin opens with **Deuterium Order Parameter (SCD)** selected and is configured for a CHARMM-named DPPC sn-1 chain. Choose a **Structure / Topology** with bonds and its matching **Trajectory**, then click **Run Analysis**. For the local test data, use `step5_input.psf` and `prod7.dcd`.

| Setting | Default |
| --- | --- |
| Analyses | Deuterium Order Parameter (SCD) |
| Lipid Reference Atoms | `resname DPPC and name P` |
| Membrane Normal | Z |
| First Frame / Stop Frame / Frame Stride | 0 / Through Last Frame / 1 |
| Acyl Chain Carbons | `name C3[2-9] C31[0-6]` |
| Hydrogen / Deuterium | `name H*` |
| Atom Name Pairs (Optional) | Blank to use topology bonds |

The selection covers carbons 2–16 (`C32` through `C316`). Carbon 1 (`C31`) is the carbonyl carbon and carries no hydrogen.

## Running other analyses

1. In **Input and Analyses**, browse for the structure and trajectory. Common combinations include PSF + DCD, GRO + TRR, GRO + XTC, and TPR + XTC. A structure that provides coordinates, such as a multi-model PDB, can be used by itself. The topology and trajectory must have matching atom counts and atom order. Each analyzed frame must have a valid orthorhombic periodic box.
2. Set the membrane normal to X, Y, or Z and select **one reference atom per lipid residue** of interest across both leaflets. Include every lipid species for whole-membrane area. Check the lipid species counts in **Results**.
3. Select the analyses and adjust settings in the associated tabs. Frame numbers start at 0 and the stop frame is exclusive. If the trajectory timing is missing or incorrect, enter **Saved Frame Interval (ps)** using the interval between adjacent saved frames. With this override, the time is the original frame index multiplied by the saved interval.
4. Click **Run Analysis**. Use the selector in **Results** to switch between plots and tables. Click **Save Results…** and choose a folder and file name. **CSV (Current Table)** saves all rows of the selected table. **ZIP (All Tables and Settings)** includes every CSV table and an `analysis.json` file containing input paths, selection expressions, frame range, and software versions.

### Use files already open in the main window

Open a structure in **Large System Viewer** (0.6.0 or later), or open a structure and an XTC, TRR, or DCD trajectory using **MD Trajectory Viewer**. When you open **Membrane Analysis** with both file fields empty, it copies the current paths from the viewer.

To copy paths after switching files in the main window, click **Input and Analyses → Use Viewer Files**. The button replaces both file fields. If the viewer has only a structure open, the **Trajectory** field is cleared. You can edit the copied paths, for example to select a matching PSF topology with bond information for SCD.

### Export a plot

Select a plot in **Results** and click **Export Plot…**.

- **Axes** controls the axis titles, minimum and maximum, major tick start and interval, tick length, and axis and tick width. Enable ticks and numeric labels independently on the bottom and top (X) or left and right (Y). **Ticks Inside** and **Ticks Outside** set the direction for each axis. Clear both to hide the tick marks. **Show Frame (Top and Right)** controls the border lines. For X-axis ticks at 0.2, 0.4, 0.6, and 0.8, enter a minimum of 0.1, maximum of 0.9, first tick of 0.2, and interval of 0.2. A blank interval uses automatic spacing. A blank first tick with an explicit interval places ticks at multiples of that interval.
- **Appearance** controls font family, style and size, line width and default color, and marker shape, size in points, fill, and color. Clear **Show Legend** to hide the curve labels. Set **Marker Shape** to **None** for a line-only plot. Leave color fields blank to use the plot's automatic colors.
- **Series** lets you choose a curve and set its own **Line Color**. Enable **Fill to X Axis (y = 0)** to shade the area between that curve and zero. Set the **Fill Color** and **Fill Opacity** for each curve. An empty fill color uses that curve's line color.
- **Image Size** sets width and height in centimeters, PNG resolution, and background transparency.

Use dollar signs around mathematical notation in axis titles. For example, `$S_{CD}$` produces a subscript and `$x^{2}$` produces a superscript. [Matplotlib math text syntax](https://matplotlib.org/stable/users/explain/text/mathtext.html)

The preview updates automatically after you change a setting. Use **Save Plot Settings…** to save the current style as a JSON file, then **Load Plot Settings…** to apply it to a plot. The file stores labels, axes, fonts, colors, markers, and image settings, including line and fill styles matched by series name. Enable **Transparent Background** for a transparent PNG or SVG. PNG resolution is set in dpi. SVG is a vector export that stores lettering as outlines for consistent appearance. Font choices use locally installed fonts. If a requested family such as Helvetica is unavailable, the preview reports which substitute is used.

Use **Export…** to save an image and continue adjusting the plot or exporting more copies in the same window. Click **Close** when finished.

### Save and reuse settings

Use **Save Settings…** in **Input and Analyses** to name a JSON file with the current input paths and every analysis setting, including selections in the **SCD**, **Density and RDF**, and **Lateral Diffusion** tabs. You can save settings before running an analysis.

Use **Load Settings…** to restore the fields from that JSON file or from an `analysis.json` extracted from a results ZIP. If the input files have moved, browse for the new paths before you click **Run Analysis**.

### Plot density profiles together

Enable **Density Profile**, then use **Add Profile** on the **Density and RDF** tab to enter one row per curve. Double-click a cell to edit its **Legend Label** or **MDAnalysis Selection**. An empty label uses the selection text. The selections apply to the entire system, and overlapping selections are allowed.

| Legend Label | MDAnalysis Selection |
| --- | --- |
| Lipids (DOPC + DPPC) | `resname DOPC DPPC` |
| UNK | `resname UNK` |
| Water | `resname TIP3` |
| UNK C41 + C42 | `resname UNK and name C41 C42` |

The density type, membrane reference atoms, frame range, and bins are shared by all profiles. **Results → Density Profile** overlays the curves on the same axes. **Save Results… → CSV (Current Table)** exports one z column and one density column per curve. Use **Export Plot…** for PNG or SVG. **Save Settings…** stores all profile labels and selections, and older single-selection JSON files load as one row.

### Example selections

| Setting | Example | Use |
| --- | --- | --- |
| Lipid Reference Atoms | `resname POPC and name P` | Track the phosphate phosphorus in all-atom POPC |
| Lipid Reference Atoms | `(resname POPC POPE and name P) or (resname CHOL and name O3)` | Include cholesterol in a mixed bilayer |
| Lipid Reference Atoms | `resname POPC and name PO4` | Use Martini headgroup beads |
| Density Selection | `resname SOL and name OW` | Calculate the water oxygen number density |
| RDF Group A / Group B | `resname POPC` / `resname CHOL` | Calculate a within-leaflet cross-species RDF |
| Lipids to Track | `resname POPC` | Calculate lateral diffusion for POPC |

Atom and residue names vary by force field and system builder. Density selections apply to all atoms. RDF and diffusion selections apply to the lipid reference atoms. [MDAnalysis selection syntax](https://docs.mdanalysis.org/stable/documentation_pages/selections.html)

## Observable definitions

| Analysis | Calculation and output |
| --- | --- |
| Area per lipid | Divide the in-plane box area `A` by each leaflet's lipid count. For the bilayer value, divide `2A` by the total lipid count. Results are in nm². |
| Voronoi area | In **APL Options**, enable periodic Voronoi areas to project reference atoms onto the membrane plane and tessellate each leaflet separately. `apl_species.csv` gives per-frame species means, and `apl_residue.csv` gives per-residue time averages. The tessellation assigns area occupied by proteins or other excluded components to the surrounding selected lipid sites. |
| Membrane thickness | Calculate the distance along the membrane normal between the mean reference atom positions of the two leaflets. With phosphorus atoms, the result is the mean P–P distance in nm. |
| SCD | For each explicit C–H or C–D bond, use its minimum-image vector to compute `(3 cos² θ − 1) / 2`, where θ is the angle to the membrane normal. Average over bonds and frames for each residue name and carbon name, then take the absolute value for the plot, table, and `scd.csv`. |
| Density profile | Align the midplane to zero in each frame and bin positions along the normal. Divide the counts or sums of atomic masses by the frame's in-plane area times the bin width, then average over frames. Units are atoms/nm³ or kg/m³. Only atoms within the specified range contribute. |
| Lateral diffusion | Calculate the time-origin-averaged in-plane mean squared displacement of the reference atoms. Fit `MSD = 4Dτ + b` over the selected lag range. `msd.csv` includes the lag, number of time origins, and fitted values. `diffusion.csv` reports D in nm²/ps and cm²/s, along with the slope, intercept, R², and fit limits. |
| 2D RDF | Count ordered A-to-B pairs within each leaflet using their minimum-image in-plane separation and exclude self-pairs. For each annulus and frame, the ideal count per leaflet is `(N_A N_B − N_overlap) × π(r_outer² − r_inner²) / A`. Sum the observed and ideal counts separately over frames and leaflets, then divide the totals to obtain `g(r)`. |

### Membrane midplane and periodic boundaries

**Initial Midplane (Box Fraction)** specifies the position of the membrane center at the first analyzed frame. Set it to `0.5` for a centered membrane or near `0` if the bilayer spans the periodic boundary. The plugin uses minimum-image positions relative to that seed, iteratively identifies the two leaflets, and carries their midpoint to the next analyzed frame. A seed in the middle of the water layer can yield the separation measured across water. Verify the thickness and leaflet counts. The analysis assumes one planar bilayer.

The **Density Half-Range** must fit within half the box length along the membrane normal. The **Maximum RDF Radius** must fit within half the shortest in-plane box length. These conditions apply to every analyzed frame.

### SCD atom and bond selection

**Carbon Number** is the horizontal axis. The plugin recognizes CHARMM acyl chain numbering from the ester atom names. For example, `C32` and `C316` are carbons 2 and 16 of sn-1. The plot shows one curve per lipid species and identified chain, and the table retains the original atom names. For other names consisting of `C` followed by digits, the digits supply the carbon number. Other atom names appear as labels.

For a topology with bonds, such as PSF or TPR, use **Acyl Chain Carbons** and **Hydrogen / Deuterium** to select the sites within the selected lipid residues. The DPPC preset uses the `H*` naming pattern. For a topology with explicit deuterium named with a `D` prefix, include `D*` in the selection, for example `name H* D*`.

For a structure that lacks bonds, such as GRO, enter one line per carbon in **Atom Name Pairs (Optional)**. Each line specifies the residue name, carbon name, and all H or D atoms to include for that carbon. These entries override the carbon and hydrogen selections. Match the names in your topology. For example:

```text
DPPC C32 H2X H2Y
DPPC C33 H3X H3Y
```

SCD requires explicit C–H or C–D vectors. Use an all-atom model with explicit H or D atoms for this calculation.

### Lateral diffusion fitting

The plugin accumulates minimum-image displacements between adjacent **saved frames**. It performs this reconstruction before applying **Frame Stride**. A displacement larger than half the in-plane box length between saved frames is ambiguous. The optional drift correction subtracts the number-weighted mean displacement of all selected lipid reference atoms. [Periodic unwrapping in fluctuating boxes](https://doi.org/10.1021/acs.jctc.3c00308)

The maximum lag is half the number of analyzed frames. The automatic fit spans about 10–50% of the analyzed duration. Inspect the MSD plot and choose a lag range where MSD is proportional to time. Diffusion analysis needs at least four frames at equally spaced times.

## Tests

From the source folder, run `py -3.14 -B -m unittest discover -s tests -v` using the MoleditPy interpreter. The numerical tests check SCD, area, density, RDF, and periodic MSD on generated bilayers. The GUI tests use the MoleditPy plugin loader and check file import from the main window, analysis, plotting, and export.

## License

Copyright © 2026 13ray0914

Membrane Analysis is distributed under the GNU Lesser General Public License, version 3 or any later version (`LGPL-3.0-or-later`). See the [LGPL license](LICENSE) and the [GNU GPL version 3 text](COPYING) incorporated by the LGPL.
