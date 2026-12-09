from dataclasses import asdict, dataclass
from datetime import datetime
import csv
from io import TextIOWrapper
import json
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4
from zipfile import ZIP_DEFLATED, ZipFile


ANALYSES = frozenset({"apl", "thickness", "scd", "density", "diffusion", "rdf"})


def save_settings_json(path, key, settings):
    path = Path(path)
    contents = json.dumps({key: asdict(settings)}, ensure_ascii=False, indent=2, allow_nan=False)
    with TemporaryDirectory(dir=path.parent) as temp:
        staged = Path(temp) / "settings.json"
        staged.write_text(contents + "\n", encoding="utf-8")
        staged.replace(path)


@dataclass
class DensityProfile:
    selection: str
    label: str = ""


@dataclass
class Settings:
    topology: str = ""
    trajectory: str = ""
    analyses: tuple = ("scd",)
    heads: str = "resname DPPC and name P"
    axis: str = "Z"
    center_fraction: float = 0.5
    voronoi_apl: bool = False
    start: int = 0
    stop: int = -1
    stride: int = 1
    dt_ps: float = 0.0
    density_selection: str = "all"
    mass_density: bool = False
    density_half_nm: float = 2.0
    bins: int = 80
    rdf_a: str = "all"
    rdf_b: str = "all"
    rdf_radius_nm: float = 2.0
    rdf_bins: int = 50
    diff_selection: str = "all"
    remove_drift: bool = True
    fit_start_ps: float = 0.0
    fit_stop_ps: float = 0.0
    carbons: str = "name C3[2-9] C31[0-6]"
    hydrogens: str = "name H*"
    named_pairs: str = ""
    density_profiles: tuple[DensityProfile, ...] = ()

    def density_groups(self):
        return self.density_profiles or (DensityProfile(self.density_selection),)

    def save(self, path):
        save_settings_json(path, "settings", self)

    @classmethod
    def load(cls, path):
        data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        if not isinstance(data, dict):
            raise ValueError("The JSON must contain a settings object.")
        values = data.get("settings", data)
        if not isinstance(values, dict) or not values:
            raise ValueError("The JSON must contain a non-empty settings object.")

        defaults = asdict(cls())
        for key, value in values.items():
            if key not in defaults:
                raise ValueError(f"Unknown setting {key}.")
            expected = type(defaults[key])
            if key == "analyses":
                if not isinstance(value, list) or any(
                    not isinstance(name, str) or name not in ANALYSES for name in value
                ):
                    raise ValueError("Analyses must be a list of recognized analysis names.")
                value = tuple(value)
            elif key == "density_profiles":
                if not isinstance(value, list) or any(
                    not isinstance(profile, dict)
                    or profile.keys() - {"selection", "label"}
                    or not isinstance(profile.get("selection"), str)
                    or not isinstance(profile.get("label", ""), str)
                    for profile in value
                ):
                    raise ValueError("Density profiles must contain a selection and an optional label.")
                value = tuple(DensityProfile(**profile) for profile in value)
            elif expected is float:
                if type(value) not in (int, float) or (type(value) is float and not isfinite(value)):
                    raise ValueError(f"Setting {key} must be a finite number.")
            elif type(value) is not expected:
                raise ValueError(f"Setting {key} must be of type {expected.__name__}.")
            defaults[key] = value
        if defaults["axis"] not in ("X", "Y", "Z"):
            raise ValueError("The membrane normal must be X, Y, or Z.")
        return cls(**defaults)


@dataclass
class Table:
    columns: tuple
    rows: list
    x: int
    series: tuple
    ylabel: str
    group_by: tuple = ()
    series_labels: tuple = ()

    def write_csv(self, stream):
        writer = csv.writer(stream)
        writer.writerow(self.columns)
        writer.writerows(self.rows)


@dataclass
class Result:
    tables: dict
    metadata: dict

    def _metadata_json(self):
        return json.dumps(self.metadata, ensure_ascii=False, indent=2, allow_nan=False)

    def export(self, destination, table_name=None):
        """Write one CSV, or a ZIP with all tables and settings."""
        destination = Path(destination)
        with TemporaryDirectory(dir=destination.parent) as temp:
            staged = Path(temp) / destination.name
            if table_name is None:
                with ZipFile(staged, "w", compression=ZIP_DEFLATED) as archive:
                    for name, table in self.tables.items():
                        entry = archive.open(f"{name}.csv", "w", force_zip64=True)
                        with TextIOWrapper(entry, encoding="utf-8-sig", newline="") as stream:
                            table.write_csv(stream)
                    archive.writestr("analysis.json", self._metadata_json())
            else:
                with staged.open("w", encoding="utf-8-sig", newline="") as stream:
                    self.tables[table_name].write_csv(stream)
            staged.replace(destination)
        return destination

    def save(self, parent):
        parent = Path(parent)
        stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
        final = parent / f"membrane-{stamp}-{uuid4().hex[:8]}"
        with TemporaryDirectory(dir=parent) as temp:
            stage = Path(temp) / "results"
            stage.mkdir()
            for name, table in self.tables.items():
                with (stage / f"{name}.csv").open("w", encoding="utf-8-sig", newline="") as out:
                    table.write_csv(out)
            (stage / "analysis.json").write_text(self._metadata_json(), encoding="utf-8")
            stage.rename(final)
        return final
