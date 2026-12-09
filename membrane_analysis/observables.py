import re

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft
from scipy.spatial import cKDTree, Voronoi

from .model import Table


def minimum_image(delta, lengths):
    return delta - lengths * np.floor(delta / lengths + 0.5)


def leaflets(z, length, previous_fraction):
    """Track the branch of the periodic midplane chosen by the initial seed."""
    reference = previous_fraction * length
    offsets = minimum_image(z - reference, length)
    upper = offsets >= 0
    for _ in range(20):
        if upper.all() or not upper.any():
            raise ValueError("Could not identify both leaflets. Check the lipid reference atoms and initial midplane.")
        hi, lo = offsets[upper].mean(), offsets[~upper].mean()
        middle = (hi + lo) / 2
        updated = offsets >= middle
        if np.array_equal(upper, updated):
            return upper, (reference + middle) % length, hi - lo
        upper = updated
    raise ValueError("Leaflet assignment did not converge. Check the initial midplane.")


def voronoi_areas(xy, box):
    """Periodic Voronoi cells for one marker per lipid in a single leaflet."""
    if len(np.unique(xy, axis=0)) != len(xy):
        raise ValueError("Voronoi areas require distinct in-plane reference atom positions within each leaflet.")
    tiled = [xy]
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            if i or j:
                tiled.append(xy + box * [i, j])
    diagram = Voronoi(np.concatenate(tiled))
    areas = []
    for region in diagram.point_region[:len(xy)]:
        ids = diagram.regions[region]
        if -1 in ids or not ids:
            raise ValueError("A periodic Voronoi cell could not be closed. Check the reference atom coordinates.")
        poly = diagram.vertices[ids]
        x, y = (poly - poly[0]).T
        areas.append(abs(x @ np.roll(y, 1) - y @ np.roll(x, 1)) / 2)
    if not np.isclose(sum(areas), np.prod(box), rtol=1e-6):
        raise ValueError("The sum of Voronoi areas differs from the periodic box area.")
    return areas


def rdf_counts(xy, box, upper, a, b, edges):
    counts = np.zeros(len(edges) - 1)
    eligible = 0
    for side in (upper, ~upper):
        left, right = a & side, b & side
        overlap = np.count_nonzero(left & right)
        pairs = int(left.sum()) * int(right.sum()) - overlap
        if pairs == 0:
            continue
        tree = cKDTree(xy[left], boxsize=box)
        other = cKDTree(xy[right], boxsize=box)
        hist = tree.count_neighbors(other, edges[1:], cumulative=False)
        hist[0] -= overlap
        counts += hist
        eligible += pairs
    return counts, eligible / np.prod(box)


class BondOrder:
    def __init__(self, universe, heads, settings):
        residues = heads.residues
        atoms = residues.atoms
        pairs = []
        if settings.named_pairs.strip():
            for line in settings.named_pairs.splitlines():
                fields = line.split()
                if len(fields) < 3:
                    raise ValueError("Each atom name pair line must be RESNAME CARBON HYDROGEN [HYDROGEN ...].")
                species, carbon, *hydrogens = fields
                if carbon in hydrogens:
                    raise ValueError("Carbon and hydrogen atom names must be different.")
                matches = residues[residues.resnames == species]
                if not len(matches):
                    raise ValueError(f"The lipid reference atom selection matched no residues named {species}.")
                for residue in matches:
                    indices = []
                    for name in [carbon, *hydrogens]:
                        hit = residue.atoms[residue.atoms.names == name]
                        if len(hit) != 1:
                            raise ValueError(f"Residue {residue} must contain exactly one atom named {name}.")
                        indices.append(hit[0].index)
                    pairs.extend((indices[0], h) for h in indices[1:])
        else:
            from MDAnalysis.exceptions import NoDataError
            carbons = atoms.select_atoms(settings.carbons)
            hydrogens = atoms.select_atoms(settings.hydrogens)
            try:
                bonds = universe.bonds.indices
            except NoDataError as exc:
                raise ValueError("SCD requires a topology with bonds, such as TPR or PSF, or explicit atom name pairs.") from exc
            for c, h in (bonds.T, bonds[:, ::-1].T):
                matched = np.isin(c, carbons.indices) & np.isin(h, hydrogens.indices)
                pairs.extend(zip(c[matched], h[matched]))
            if pairs and set(carbons.indices) != {c for c, h in pairs}:
                raise ValueError("Some selected carbons have no selected bonded hydrogens. Check both SCD selections.")
        if not pairs:
            raise ValueError("No C–H or C–D pairs matched. Check the atom names and use lipids with explicit H or D atoms.")
        if len({h for _, h in pairs}) != len(pairs):
            raise ValueError("A hydrogen atom was specified more than once.")
        self.c, self.h = np.asarray(pairs, dtype=int).T
        labels = [(a.resname, a.name) for a in universe.atoms[self.c]]
        natural = lambda s: [int(v) if v.isdigit() else v for v in re.split(r"(\d+)", s)]
        self.labels = sorted(set(labels), key=lambda t: (t[0], natural(t[1])))
        names_by_species = {}
        for residue in residues:
            if residue.resname not in names_by_species:
                names_by_species[residue.resname] = set(residue.atoms.names)
        self.carbon_sites = [self.carbon_site(atom, names_by_species[res])
                             for res, atom in self.labels]
        lookup = {label: i for i, label in enumerate(self.labels)}
        self.ids = np.array([lookup[label] for label in labels])
        self.totals = np.zeros(len(self.labels))
        self.counts = np.bincount(self.ids)
        self.frames = 0

    @staticmethod
    def carbon_site(atom, residue_names):
        # CHARMM acyl atom names combine a chain prefix and a position.
        # Check for the corresponding ester atoms before stripping the prefix.
        charmm = re.fullmatch(r"C([23])([1-9][0-9]*)", atom)
        if charmm:
            prefix, position = charmm.groups()
            if {f"C{prefix}1", f"O{prefix}1"} <= residue_names:
                return int(position), "sn-1" if prefix == "3" else "sn-2"
        numbered = re.fullmatch(r"C([0-9]+)", atom)
        return (int(numbered[1]) if numbered else atom), ""

    def sample(self, positions, box, axis):
        vectors = minimum_image(positions[self.h] - positions[self.c], box)
        squared = np.einsum("ij,ij->i", vectors, vectors)
        if np.any(squared <= 0) or not np.all(np.isfinite(squared)):
            raise ValueError("A selected SCD bond has a zero or non-finite length.")
        order = 0.5 * (3 * vectors[:, axis] ** 2 / squared - 1)
        self.totals += np.bincount(self.ids, weights=order)
        self.frames += 1

    def table(self):
        values = np.abs(self.totals / (self.counts * self.frames))
        rows = [(number, res, atom, chain, count, value)
                for (res, atom), (number, chain), count, value
                in zip(self.labels, self.carbon_sites, self.counts, values)]
        return Table(("Carbon Number", "resname", "carbon", "chain", "bonds_per_frame", "abs_S_CD"),
                     rows, 0, (5,), "|S_CD|", group_by=(1, 3))


def diffusion_tables(positions, times, fit_start, fit_stop, check):
    n = len(times)
    if n < 4:
        raise ValueError("Lateral diffusion requires at least four analyzed frames.")
    steps = np.diff(times)
    dt = (times[-1] - times[0]) / (n - 1)
    if dt <= 0 or not np.allclose(steps, dt, rtol=1e-4, atol=1e-7):
        raise ValueError("Lateral diffusion requires evenly spaced, increasing times. Check the saved frame interval in ps.")
    # FFT autocorrelation and prefix sums give the all-time-origin MSD.
    # Work in lipid blocks to bound the working memory of the FFT.
    lags = np.arange(n // 2 + 1)
    total = np.zeros(len(lags))
    fft_length = next_fast_len(2 * n)
    for first in range(0, positions.shape[1], 32):
        check()
        block = positions[:, first:first + 32]
        centered = block - block.mean(axis=0)
        sq = np.einsum("tij,tij->t", centered, centered)
        prefix = np.r_[0.0, np.cumsum(sq)]
        freq = rfft(centered, n=fft_length, axis=0)
        power = np.sum(freq.real ** 2 + freq.imag ** 2, axis=(1, 2))
        cross = irfft(power, n=fft_length)[:len(lags)]
        total += prefix[n - lags] + prefix[n] - prefix[lags] - 2 * cross
    msd = np.maximum(0, total / ((n - lags) * positions.shape[1]))
    msd[0] = 0
    lag_ps = lags * dt
    start = fit_start or lag_ps[max(1, int(0.1 * (n - 1)))]
    end = fit_stop or lag_ps[-1]
    fit = (lags > 0) & (lag_ps >= start - dt*1e-8) & (lag_ps <= end + dt*1e-8)
    if fit.sum() < 2:
        raise ValueError("The MSD fit range must include at least two positive lags. The maximum lag is about half the analyzed duration.")
    x, y = lag_ps[fit], msd[fit]
    slope, intercept = np.polyfit(x, y, 1)
    predicted = slope*x + intercept
    variance = ((y - y.mean()) ** 2).sum()
    r2 = 1 - ((y - predicted) ** 2).sum() / variance if variance > 0 else None
    msd_table = Table(("lag_ps", "MSD_nm2", "time_origins", "used_in_fit", "fit_nm2"),
                      [(t, v, n-k, int(use), slope*t+intercept if use else None)
                       for k, (t, v, use) in enumerate(zip(lag_ps, msd, fit))],
                      0, (1, 4), "MSD (nm²)")
    coeff = Table(("D_nm2_per_ps", "D_cm2_per_s", "slope_nm2_per_ps", "intercept_nm2",
                   "R_squared", "first_lag_ps", "last_lag_ps", "lipids"),
                  [(slope/4, slope/4*0.01, slope, intercept, r2, x[0], x[-1], positions.shape[1])],
                  0, (), "")
    return msd_table, coeff
