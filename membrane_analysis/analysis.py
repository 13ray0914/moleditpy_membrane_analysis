from dataclasses import asdict
from pathlib import Path
import platform
import warnings

import MDAnalysis as mda
import numpy as np
from MDAnalysis.exceptions import NoDataError

from . import PLUGIN_VERSION
from .model import ANALYSES, Result, Table
from .observables import BondOrder, diffusion_tables, leaflets, minimum_image, rdf_counts, voronoi_areas


def select(group, query, label):
    selected = group.select_atoms(query)
    if not len(selected):
        raise ValueError(f"{label} selection matched no atoms ({query}).")
    return selected


def analyze(settings, progress=lambda done, total: None, check=lambda: None):
    if not settings.topology.strip():
        raise ValueError("Select a structure or topology file.")
    paths = [settings.topology] + ([settings.trajectory] if settings.trajectory else [])
    for path in paths:
        if not Path(path).is_file():
            raise ValueError(f"Input file not found ({path}).")
    if not settings.trajectory and Path(settings.topology).suffix.lower() == ".psf":
        raise ValueError("PSF files require a matching coordinate trajectory such as DCD, TRR, or XTC.")
    universe = mda.Universe(*paths)
    try:
        return analyze_universe(universe, settings, progress, check)
    finally:
        universe.trajectory.close()


def analyze_universe(u, s, progress, check):
    enabled = set(s.analyses)
    if not enabled or enabled - ANALYSES:
        raise ValueError("Select at least one supported analysis.")
    tr = u.trajectory
    stop = len(tr) if s.stop == -1 else s.stop
    if s.stride < 1 or not 0 <= s.start < stop <= len(tr):
        raise ValueError(f"Check the frame range. The trajectory has {len(tr)} frames and the stop frame is exclusive.")
    if s.axis not in ("X", "Y", "Z") or not 0 <= s.center_fraction <= 1:
        raise ValueError("Choose X, Y, or Z for the membrane normal and a midplane fraction between 0 and 1.")
    axis = "XYZ".index(s.axis)
    plane = [i for i in range(3) if i != axis]
    heads = select(u.atoms, s.heads, "Lipid reference atom")
    if len(heads) != len(heads.residues):
        raise ValueError("Select exactly one reference atom per lipid residue.")

    tables = {}
    times = []
    species, counts = np.unique(heads.resnames, return_counts=True)
    voronoi = "apl" in enabled and s.voronoi_apl
    if voronoi:
        species_masks = [heads.resnames == name for name in species]
        site_area_sum = np.zeros(len(heads))
    if "apl" in enabled:
        tables["area_per_lipid"] = Table(
            ("frame", "time_ps", "area_nm2", "n_upper", "n_lower", "upper_nm2", "lower_nm2", "bilayer_nm2"),
            [], 1, (5, 6, 7), "Area per lipid (nm²)")
        if voronoi:
            tables["apl_species"] = Table(("frame", "time_ps", *(f"{name}_nm2" for name in species)),
                                          [], 1, tuple(range(2, 2+len(species))), "Area per lipid (nm²)")
    if "thickness" in enabled:
        tables["thickness"] = Table(("frame", "time_ps", "head_to_head_nm"), [], 1, (2,), "Thickness (nm)")
    if "scd" in enabled:
        order = BondOrder(u, heads, s)
    if "density" in enabled:
        if s.bins < 1 or s.density_half_nm <= 0:
            raise ValueError("The density half-range and bin count must be positive.")
        z_edges = np.linspace(-s.density_half_nm, s.density_half_nm, s.bins+1)
        dz = z_edges[1] - z_edges[0]
        profiles = s.density_groups()
        density = np.zeros((len(profiles), s.bins))
        density_labels = []
        density_groups = []
        for index, profile in enumerate(profiles, start=1):
            query = profile.selection.strip()
            if not query:
                raise ValueError(f"Enter an atom selection for density profile {index}.")
            title = profile.label.strip() or query
            if title in density_labels:
                raise ValueError(f"Density profile labels must be unique. Duplicate label: {title}")
            density_labels.append(title)
            atoms = select(u.atoms, query, f"Density profile {title!r}")
            masses = None
            if s.mass_density:
                try:
                    masses = atoms.masses
                except NoDataError as exc:
                    raise ValueError("Mass density requires atomic masses. Use a topology such as TPR or PSF.") from exc
                if not np.all(np.isfinite(masses) & (masses > 0)):
                    raise ValueError(f"Density profile {title!r} requires finite, positive masses for every atom.")
            density_groups.append((atoms, masses))
    if "rdf" in enabled:
        a = np.isin(heads.indices, select(heads, s.rdf_a, "RDF A").indices)
        b = np.isin(heads.indices, select(heads, s.rdf_b, "RDF B").indices)
        if s.rdf_bins < 1 or s.rdf_radius_nm <= 0:
            raise ValueError("The RDF radius and bin count must be positive.")
        r_edges = np.linspace(0, s.rdf_radius_nm, s.rdf_bins+1)
        observed = np.zeros(s.rdf_bins)
        pair_density = 0.0
    full_walk = "diffusion" in enabled
    sampled = range(s.start, stop, s.stride)
    if full_walk:
        mobile = np.isin(heads.indices, select(heads, s.diff_selection, "Diffusion").indices)
        if s.remove_drift and len(heads) == 1:
            raise ValueError("Drift correction requires more than one lipid reference atom.")
        path = np.empty((len(sampled), int(mobile.sum()), 2))
        previous_xy = None
    indices = range(s.start, sampled[-1]+1) if full_walk else sampled
    center_fraction = s.center_fraction
    need_layers = bool(enabled & {"apl", "thickness", "density", "rdf"})
    time_assumed = False
    for i, ts in enumerate(tr[indices.start:indices.stop:indices.step]):
        check()
        frame = ts.frame
        dims = ts.dimensions
        if (dims is None or not np.all(np.isfinite(dims)) or np.any(dims[:3] <= 0)
                or not np.allclose(dims[3:], 90, atol=1e-3, rtol=0)):
            raise ValueError(f"Frame {frame} requires an orthorhombic periodic box with positive lengths.")
        box = dims[:3].astype(float) / 10
        box_xy = box[plane]
        area = np.prod(box_xy)
        coords = heads.positions.astype(float) / 10
        if not np.isfinite(coords).all():
            raise ValueError(f"Frame {frame} contains non-finite coordinates for the lipid reference atoms.")
        xy = coords[:, plane] % box_xy
        if full_walk:
            if previous_xy is None:
                unwrapped = xy.copy()
            else:
                unwrapped += minimum_image(xy - previous_xy, box_xy)
            previous_xy = xy
        if frame in sampled:
            if s.dt_ps > 0:
                t = frame * s.dt_ps
            else:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always", UserWarning)
                    t = float(ts.time)
                time_assumed |= any("no dt information" in str(w.message).lower() for w in caught)
                if full_walk and time_assumed:
                    raise ValueError("Trajectory timing is unavailable. Enter the saved frame interval in ps.")
            if not np.isfinite(t):
                raise ValueError("The trajectory reports a non-finite time. Enter the saved frame interval in ps.")
            times.append(t)
            if need_layers:
                upper, center, thickness = leaflets(coords[:, axis], box[axis], center_fraction)
                center_fraction = center / box[axis]
            if "apl" in enabled:
                nu, nl = int(upper.sum()), int((~upper).sum())
                tables["area_per_lipid"].rows.append((frame, t, area, nu, nl, area/nu, area/nl, 2*area/(nu+nl)))
                if voronoi:
                    site_area = np.empty(len(heads))
                    for side in (upper, ~upper):
                        site_area[side] = voronoi_areas(xy[side], box_xy)
                    site_area_sum += site_area
                    tables["apl_species"].rows.append((frame, t, *(site_area[m].mean() for m in species_masks)))
            if "thickness" in enabled:
                tables["thickness"].rows.append((frame, t, thickness))
            if "density" in enabled:
                if s.density_half_nm > box[axis]/2 + 1e-7:
                    raise ValueError(f"At frame {frame}, the density half-range exceeds half the box length along the normal.")
                for total, title, (atoms, masses) in zip(density, density_labels, density_groups):
                    z = minimum_image(atoms.positions[:, axis].astype(float)/10 - center, box[axis])
                    if not np.isfinite(z).all():
                        raise ValueError(f"Frame {frame} contains non-finite coordinates for density profile {title!r}.")
                    hist = np.histogram(z, bins=z_edges, weights=masses)[0]
                    total += hist / (area * dz)
            if "rdf" in enabled:
                if s.rdf_radius_nm > min(box_xy)/2 + 1e-7:
                    raise ValueError(f"At frame {frame}, the RDF radius exceeds half the shortest in-plane box length.")
                frame_counts, eligible_density = rdf_counts(xy, box_xy, upper, a, b, r_edges)
                observed += frame_counts
                pair_density += eligible_density
            if "scd" in enabled:
                order.sample(ts.positions, dims[:3], axis)
            if full_walk:
                path[len(times)-1] = unwrapped[mobile]
                if s.remove_drift:
                    path[len(times)-1] -= unwrapped.mean(axis=0)
        if i % max(1, len(indices)//100) == 0:
            progress(i+1, len(indices))
    check()
    if voronoi:
        tables["apl_residue"] = Table(("resindex", "segid", "resid", "resname", "mean_area_nm2"),
                                      list(zip(heads.resindices, heads.segids, heads.resids, heads.resnames,
                                               site_area_sum/len(times))), 0, (4,), "Mean area (nm²)")
    if "scd" in enabled:
        tables["scd"] = order.table()
    if "density" in enabled:
        values = density / len(times) * (1.66053906660 if s.mass_density else 1)
        z_centers = (z_edges[1:] + z_edges[:-1]) / 2
        if len(profiles) == 1 and not profiles[0].label.strip():
            column = "mass_kg_per_m3" if s.mass_density else "number_per_nm3"
            tables["density"] = Table(("z_nm", column), list(zip(z_centers, values[0])), 0, (1,), column)
        else:
            unit = "kg/m³" if s.mass_density else "atoms/nm³"
            ylabel = f"{'Mass density' if s.mass_density else 'Number density'} ({unit})"
            columns = ("z_nm", *(f"{label} [{unit}]" for label in density_labels))
            tables["density"] = Table(columns, list(zip(z_centers, *values)), 0,
                                      tuple(range(1, len(columns))), ylabel, series_labels=tuple(density_labels))
    if "rdf" in enabled:
        if pair_density == 0:
            raise ValueError("The RDF needs at least one pair of distinct atoms in the same leaflet.")
        expected = np.pi * np.diff(r_edges**2) * pair_density
        rows = list(zip((r_edges[1:]+r_edges[:-1])/2, observed/expected, observed, expected))
        tables["rdf_2d"] = Table(("r_nm", "g_2d", "ordered_pairs", "ideal_pairs"), rows, 0, (1,), "g(r)")
    if full_walk:
        tables["msd"], tables["diffusion"] = diffusion_tables(path, times, s.fit_start_ps, s.fit_stop_ps, check)
    metadata = dict(settings=asdict(s), plugin_version=PLUGIN_VERSION, mdanalysis=mda.__version__,
                    python=platform.python_version(), frames=len(times), first_frame=sampled[0],
                    last_frame=sampled[-1], first_time_ps=times[0], last_time_ps=times[-1],
                    reader_assumed_dt=time_assumed, lipid_counts=dict(zip(species, map(int, counts))))
    progress(len(indices), len(indices))
    return Result(tables, metadata)
