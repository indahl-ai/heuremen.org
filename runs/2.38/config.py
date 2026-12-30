# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional

import yaml

PACKAGE_ROOT = Path(__file__).resolve().parent.parent

DEFAULT_CONFIG = PACKAGE_ROOT / "config.yaml"

@dataclass
class Dmsq31Pull:
    None

    center_no: float
    center_io: float
    sigma_no: float
    sigma_io: float
    label: str = ""

    def center(self, mo: str) -> float:
        return self.center_no if mo.upper() == "NO" else self.center_io

    def sigma(self, mo: str) -> float:
        return self.sigma_no if mo.upper() == "NO" else self.sigma_io

@dataclass
class OscillationSet:
    None

    name: str
    pulls: List[Dmsq31Pull]
    keys: List[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        if not self.pulls:
            raise ValueError(f"oscillation set {self.name!r} has no dmsq31 pull")

    def center(self, mo: str) -> float:
        None

        weights = [1.0 / p.sigma(mo) ** 2 for p in self.pulls]
        return sum(w * p.center(mo) for w, p in zip(weights, self.pulls)) / sum(weights)

    def sigma(self, mo: str) -> float:
        None

        return (sum(1.0 / p.sigma(mo) ** 2 for p in self.pulls)) ** -0.5

    def describe(self, mo: str) -> str:
        return " + ".join(
            f"{p.center(mo):.6e}+/-{p.sigma(mo):.2e}" + (f" ({p.label})" if p.label else "")
            for p in self.pulls
        )

@dataclass
class BackgroundConfig:
    None

    names: List[str]
    prefit_rate: List[float]
    postfit_rate: List[float]
    sigma_prefit: List[float]

    free_rate: List[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        n = len(self.names)
        for label, values in (
            ("prefit_rate", self.prefit_rate),
            ("postfit_rate", self.postfit_rate),
            ("sigma_prefit", self.sigma_prefit),
        ):
            if len(values) != n:
                raise ValueError(
                    f"backgrounds.{label} has {len(values)} entries but backgrounds.names has {n}"
                )
        unknown = [name for name in self.free_rate if name not in self.names]
        if unknown:
            raise KeyError(f"free_rate refers to unknown backgrounds: {unknown}")

    def sigma_for(self, name: str) -> float:
        return float(self.sigma_prefit[self.names.index(name)])

@dataclass
class BackgroundB2BConfig:
    None

    mode: str
    sigma_bkg: List[float]
    sigma_bkg_b2b_binwith: List[Optional[float]]
    data_driven: List[bool]
    constrain_shape: List[bool]
    skip_components: List[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        n = len(self.sigma_bkg)
        for label, values in (
            ("sigma_bkg_b2b_binwith", self.sigma_bkg_b2b_binwith),
            ("data_driven", self.data_driven),
            ("constrain_shape", self.constrain_shape),
        ):
            if len(values) != n:
                raise ValueError(f"background_bin2bin.{label} has {len(values)} entries, expected {n}")
        if self.mode not in ("absolute", "relative"):
            raise ValueError(f"background_bin2bin.mode must be 'absolute' or 'relative', got {self.mode!r}")

    @property
    def n_components(self) -> int:
        return len(self.sigma_bkg)

@dataclass
class FitterConfig:
    None

    path: Path
    dataset: str
    live_time_days: float
    csv_dir: Path

    sigma_alpha_D: float
    alpha_D_center: float
    sigma_alpha_rho_ME: float

    b2b: BackgroundB2BConfig
    osc_initial: Dict[str, float]
    osc_sets: Dict[str, OscillationSet]
    osc_default_set: str
    sinsq13_center: float
    sigma_sinsq13: float
    backgrounds: BackgroundConfig

    def osc_set(self, name: Optional[str] = None) -> OscillationSet:
        key = name or self.osc_default_set
        if key not in self.osc_sets:
            raise KeyError(f"unknown oscillation set {key!r}; available: {sorted(self.osc_sets)}")
        return self.osc_sets[key]

def _mo_key(block: Mapping, mo: str) -> float:
    None

    if mo in block:
        return float(block[mo])
    coerced = {"NO": False, "IO": True}[mo]
    if coerced in block:
        return float(block[coerced])
    raise KeyError(
        f"mass-ordering key {mo!r} missing (got {sorted(map(str, block))}); "
        'quote it in YAML as "NO" / "IO"'
    )

def load_config(path: Path | str = DEFAULT_CONFIG) -> FitterConfig:
    None

    path = Path(path).resolve()
    with path.open("r") as handle:
        raw = yaml.safe_load(handle)
    if not isinstance(raw, dict):
        raise ValueError(f"configuration root must be a mapping: {path}")

    base = path.parent
    meta = raw["meta"]
    files = raw.get("files", {})
    det = raw["detector"]
    matter = raw.get("matter_effect", {})
    osc = raw["oscillation"]
    bkg = raw["backgrounds"]

    csv_dir = Path(str(files.get("csv_dir", ".")))
    csv_dir = csv_dir if csv_dir.is_absolute() else (base / csv_dir)

    pool_raw = osc.get("dmsq31_pulls") or {}
    if not pool_raw:
        raise KeyError("oscillation.dmsq31_pulls is missing or empty")
    pull_pool: Dict[str, Dmsq31Pull] = {
        str(key): Dmsq31Pull(
            center_no=_mo_key(item, "NO"),
            center_io=_mo_key(item, "IO"),
            sigma_no=float(item["sigma_NO"]),
            sigma_io=float(item["sigma_IO"]),
            label=str(item.get("label", "")),
        )
        for key, item in pool_raw.items()
    }

    sets_raw = osc.get("sets")
    if not isinstance(sets_raw, Mapping) or not sets_raw:
        raise TypeError(
            "oscillation.sets must be a mapping {set name: [pull names]}; e.g. "
            "DYB: [DYB] and DYB+LBL: [DYB, LBL]"
        )
    osc_sets: Dict[str, OscillationSet] = {}
    for set_name, keys in sets_raw.items():
        keys = [keys] if isinstance(keys, str) else [str(key) for key in keys]
        if not keys:
            raise ValueError(f"oscillation.sets.{set_name} lists no dmsq31 pull")
        unknown = [key for key in keys if key not in pull_pool]
        if unknown:
            raise KeyError(
                f"oscillation.sets.{set_name} refers to unknown dmsq31 pull(s) {unknown}; "
                f"available pulls: {sorted(pull_pool)}"
            )
        osc_sets[str(set_name)] = OscillationSet(
            name=str(set_name), keys=keys, pulls=[pull_pool[key] for key in keys]
        )
    sinsq13 = osc["sinsq13"]

    initial = {str(k): float(v) for k, v in osc["initial"].items()}
    for key in ("dmsq31", "sinsq12", "dmsq21", "sinsq13"):
        if key not in initial:
            raise KeyError(f"oscillation.initial is missing {key!r}")

    backgrounds = BackgroundConfig(
        names=[str(n) for n in bkg["names"]],
        prefit_rate=[float(v) for v in bkg["prefit_rate"]],
        postfit_rate=[float(v) for v in bkg["postfit_rate"]],
        sigma_prefit=[float(v) for v in bkg["sigma_prefit"]],
        free_rate=[str(n) for n in bkg.get("free_rate", [])],
    )

    b2b_raw = raw.get("background_bin2bin", {})
    b2b = BackgroundB2BConfig(
        mode=str(b2b_raw.get("mode", "relative")).lower(),
        sigma_bkg=[float(v) for v in b2b_raw["sigma_bkg"]],
        sigma_bkg_b2b_binwith=[
            None if v is None else float(v) for v in b2b_raw["sigma_bkg_b2b_binwith"]
        ],
        data_driven=[bool(v) for v in b2b_raw["data_driven"]],
        constrain_shape=[bool(v) for v in b2b_raw["constrain_shape"]],
        skip_components=[str(n) for n in b2b_raw.get("skip_components", [])],
    )
    if b2b.n_components != len(backgrounds.names):
        raise ValueError(
            f"background_bin2bin has {b2b.n_components} components but "
            f"backgrounds.names has {len(backgrounds.names)}"
        )

    return FitterConfig(
        path=path,
        dataset=str(meta["dataset"]),
        live_time_days=float(meta["live_time_days"]),
        csv_dir=csv_dir,
        sigma_alpha_D=float(det["sigma_alpha_D"]),
        alpha_D_center=float(det.get("alpha_D_center", 0.0)),
        sigma_alpha_rho_ME=float(matter.get("sigma_alpha_rho_ME", 1.0)),
        b2b=b2b,
        osc_initial=initial,
        osc_sets=osc_sets,
        osc_default_set=str(osc.get("default_set", sorted(osc_sets)[0])),
        sinsq13_center=float(sinsq13["center"]),
        sigma_sinsq13=float(sinsq13["sigma"]),
        backgrounds=backgrounds,
    )

__all__ = [
    "Dmsq31Pull",
    "BackgroundB2BConfig",
    "BackgroundConfig",
    "DEFAULT_CONFIG",
    "FitterConfig",
    "OscillationSet",
    "PACKAGE_ROOT",
    "load_config",
]
