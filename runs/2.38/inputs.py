# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .oscillate import four_pi_r2_cm2

CSV_PROMPT = "prompt_energy_spectrum.csv"
CSV_OTHER_BKG = "other_background_spectra.csv"
CSV_PER_CORE = "expected_nu_spectrum_per_core.csv"
CSV_KERNEL = "combined_response_matrix.csv"
CSV_COVARIANCE = "systematics_covariance_matrix.csv"

PROMPT_COLUMNS = (
    "Ec",
    "Ewid",
    "Nobs",
    "Nobserr",
    "Npred_best_fit",
    "Npred_unosc",
    "Npred_signal",
    "Npred_9Li8He",
    "Npred_Geonu",
    "Npred_WorldRea",
    "Npred_Bipo",
    "Npred_OtherBkg",
)
OTHER_COLUMNS = ("Ec", "Ewid", "N_alphaN", "N_fastN", "N_doubleN", "N_atmNu", "N_acc")

BKG_COLUMNS: Dict[str, Tuple[str, str]] = {
    "Acc": ("other", "N_acc"),
    "Fn": ("other", "N_fastN"),
    "DoubleN": ("other", "N_doubleN"),
    "Li9": ("prompt", "Npred_9Li8He"),
    "AlphaN": ("other", "N_alphaN"),
    "GeoNu": ("prompt", "Npred_Geonu"),
    "WorldRea": ("prompt", "Npred_WorldRea"),
    "Atm": ("other", "N_atmNu"),
    "Bi214": ("prompt", "Npred_Bipo"),
}
OTHER_BKG_COLUMNS = ("N_alphaN", "N_fastN", "N_doubleN", "N_atmNu", "N_acc")

_RE_CORE = re.compile(r"core\s+(\d+)\s*=\s*(\S+)\s+L\s*=\s*([0-9.]+)\s*km")
_RE_EFF = re.compile(r"eps_nom\s*=\s*([0-9.eE+-]+)")
_RE_ALPHA_D = re.compile(r"alpha_D\s*=\s*([+-]?[0-9.]+(?:[eE][+-]?[0-9]+)?)\s+reproduces")

TOL_BKG_SUM = 1e-7
TOL_OTHER_BKG = 1e-8
TOL_KERNEL = 1e-7

class InputCheckError(ValueError):
    None

@dataclass
class ReleasedInputs:
    None

    csv_dir: Path
    bin_edges: np.ndarray
    n_bins: int

    nobs: np.ndarray
    pred_best_fit: np.ndarray
    pred_signal: np.ndarray
    pred_unosc: np.ndarray

    bkg_names: List[str]
    bkg_spectra: np.ndarray

    enu: np.ndarray
    core_names: List[str]
    baselines_m: np.ndarray
    core_flux: np.ndarray
    flux_at_detector: np.ndarray

    kernel: np.ndarray
    covariance: np.ndarray
    covariance_file: str

    kernel_eps_nom: Optional[float]
    alpha_D_best_fit: Optional[float]
    checks: Dict[str, float] = field(default_factory=dict)

def _header_lines(path: Path) -> List[str]:
    with path.open("r") as handle:
        return [line.rstrip("\n") for line in handle if line.startswith("#")]

def _read_table(path: Path, columns: Sequence[str]) -> Dict[str, np.ndarray]:
    if not path.exists():
        raise FileNotFoundError(
            f"released table not found: {path}\n"
            "the fitter expects the five released CSV files in one folder "
            "(see `python -m junofit.run_fit --print_inputs`)"
        )
    table = np.loadtxt(path, delimiter=",", comments="#", dtype=np.float64, ndmin=2)
    if table.shape[1] != len(columns):
        raise InputCheckError(
            f"{path.name} has {table.shape[1]} columns, expected {len(columns)} "
            f"({', '.join(columns)})"
        )
    if not np.all(np.isfinite(table)):
        raise InputCheckError(f"{path.name} contains non-finite values")
    return {name: table[:, i] for i, name in enumerate(columns)}

def _read_matrix(path: Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"released matrix not found: {path}")
    matrix = np.loadtxt(path, delimiter=",", comments="#", dtype=np.float64, ndmin=2)
    if not np.all(np.isfinite(matrix)):
        raise InputCheckError(f"{path.name} contains non-finite values")
    return matrix

def bin_edges_from_centres(centres: np.ndarray, widths: np.ndarray) -> np.ndarray:
    None

    if np.any(widths <= 0):
        raise InputCheckError("all bin widths must be positive")
    lower = centres - 0.5 * widths
    upper = centres + 0.5 * widths
    if not np.allclose(upper[:-1], lower[1:], rtol=0.0, atol=1e-9):
        gap = float(np.abs(upper[:-1] - lower[1:]).max())
        raise InputCheckError(f"energy bins are not contiguous (max gap {gap:.3e} MeV)")
    return np.concatenate([lower[:1], upper])

def read_per_core_flux(path: Path) -> Tuple[List[str], np.ndarray, np.ndarray, np.ndarray]:
    None

    if not path.exists():
        raise FileNotFoundError(f"released per-core flux not found: {path}")

    baselines_km: Dict[str, float] = {}
    for line in _header_lines(path):
        for _, name, distance in _RE_CORE.findall(line):
            baselines_km[name] = float(distance)

    blocks: Dict[str, List[List[float]]] = {}
    with path.open("r") as handle:
        for record in csv.reader(handle):
            if not record or record[0].startswith("#"):
                continue
            if len(record) != 3:
                raise InputCheckError(f"unexpected row in {path.name}: {record[:4]}")
            blocks.setdefault(record[0].strip(), []).append(
                [float(record[1]), float(record[2])]
            )
    if not blocks:
        raise InputCheckError(f"no data rows in {path.name}")

    names = list(blocks)
    n_enu = len(blocks[names[0]])
    enu = np.asarray([row[0] for row in blocks[names[0]]], dtype=np.float64)
    flux = np.empty((len(names), n_enu), dtype=np.float64)
    for i, core in enumerate(names):
        block = np.asarray(blocks[core], dtype=np.float64)
        if block.shape != (n_enu, 2):
            raise InputCheckError(f"core {core!r} has {block.shape[0]} rows, expected {n_enu}")
        if not np.allclose(block[:, 0], enu, rtol=0.0, atol=1e-12):
            raise InputCheckError(f"core {core!r} uses a different E_nu grid")
        flux[i] = block[:, 1]

    missing = [core for core in names if core not in baselines_km]
    if missing:
        raise InputCheckError(f"baselines missing from the header for cores: {missing}")
    baselines_m = np.asarray([baselines_km[c] * 1000.0 for c in names], dtype=np.float64)
    return names, baselines_m, enu, flux

def read_kernel_metadata(path: Path) -> Dict[str, float]:
    None

    meta: Dict[str, float] = {}
    for line in _header_lines(path):
        match = _RE_EFF.search(line)
        if match and "eps_nom" not in meta:
            meta["eps_nom"] = float(match.group(1))
        match = _RE_ALPHA_D.search(line)
        if match:
            meta["alpha_D_best_fit"] = float(match.group(1))
    return meta

def load_released_inputs(
    csv_dir: Path | str,
    bkg_names: Sequence[str],
    strict: bool = True,
) -> ReleasedInputs:
    None

    csv_dir = Path(csv_dir)
    if not csv_dir.is_dir():
        raise NotADirectoryError(f"CSV folder does not exist: {csv_dir}")

    prompt = _read_table(csv_dir / CSV_PROMPT, PROMPT_COLUMNS)
    other = _read_table(csv_dir / CSV_OTHER_BKG, OTHER_COLUMNS)
    if prompt["Ec"].shape != other["Ec"].shape:
        raise InputCheckError(
            f"{CSV_PROMPT} has {prompt['Ec'].size} bins, {CSV_OTHER_BKG} has {other['Ec'].size}"
        )
    if not np.allclose(prompt["Ec"], other["Ec"], rtol=0.0, atol=1e-12):
        raise InputCheckError("the two spectrum files use different bin centres")

    edges = bin_edges_from_centres(prompt["Ec"], prompt["Ewid"])
    n_bins = int(prompt["Ec"].size)

    unknown = [name for name in bkg_names if name not in BKG_COLUMNS]
    if unknown:
        raise KeyError(
            f"no released column is mapped to the background(s) {unknown}; "
            f"known components: {sorted(BKG_COLUMNS)}"
        )
    bkg_spectra = np.vstack(
        [
            (prompt if BKG_COLUMNS[name][0] == "prompt" else other)[BKG_COLUMNS[name][1]]
            for name in bkg_names
        ]
    )

    checks: Dict[str, float] = {}

    summed_other = sum(other[name] for name in OTHER_BKG_COLUMNS)
    checks["other_bkg"] = _relative_deviation(summed_other, prompt["Npred_OtherBkg"])

    expected_bkg = prompt["Npred_best_fit"] - prompt["Npred_signal"]
    checks["bkg_sum"] = _relative_deviation(bkg_spectra.sum(axis=0), expected_bkg)

    core_names, baselines_m, enu, flux_at_detector = read_per_core_flux(csv_dir / CSV_PER_CORE)
    kernel = _read_matrix(csv_dir / CSV_KERNEL)
    expected_shape = (n_bins, enu.size)
    if kernel.shape != expected_shape:
        raise InputCheckError(
            f"{CSV_KERNEL} has shape {kernel.shape}, expected {expected_shape} "
            "(n_bins, n_enu)"
        )
    metadata = read_kernel_metadata(csv_dir / CSV_KERNEL)
    alpha_best_fit = metadata.get("alpha_D_best_fit", 0.0)
    predicted_unosc = (kernel @ flux_at_detector.sum(axis=0)) * (1.0 + alpha_best_fit)
    checks["kernel"] = _relative_deviation(predicted_unosc, prompt["Npred_unosc"])

    covariance = _read_matrix(csv_dir / CSV_COVARIANCE)
    if covariance.shape != (n_bins, n_bins):
        raise InputCheckError(
            f"{CSV_COVARIANCE} has shape {covariance.shape}, expected {(n_bins, n_bins)}"
        )

    dilution = np.asarray([four_pi_r2_cm2(L) for L in baselines_m], dtype=np.float64)
    core_flux = flux_at_detector * dilution[:, None]

    inputs = ReleasedInputs(
        csv_dir=csv_dir,
        bin_edges=edges,
        n_bins=n_bins,
        nobs=prompt["Nobs"],
        pred_best_fit=prompt["Npred_best_fit"],
        pred_signal=prompt["Npred_signal"],
        pred_unosc=prompt["Npred_unosc"],
        bkg_names=list(bkg_names),
        bkg_spectra=bkg_spectra,
        enu=enu,
        core_names=core_names,
        baselines_m=baselines_m,
        core_flux=core_flux,
        flux_at_detector=flux_at_detector,
        kernel=kernel,
        covariance=covariance,
        covariance_file=CSV_COVARIANCE,
        kernel_eps_nom=metadata.get("eps_nom"),
        alpha_D_best_fit=metadata.get("alpha_D_best_fit"),
        checks=checks,
    )

    if strict:
        limits = {
            "other_bkg": TOL_OTHER_BKG,
            "bkg_sum": TOL_BKG_SUM,
            "kernel": TOL_KERNEL,
        }
        for key, limit in limits.items():
            value = checks.get(key)
            if value is not None and value > limit:
                raise InputCheckError(
                    f"cross-file check {key!r} failed: {value:.3e} > {limit:.0e}. "
                    "The released tables are not mutually consistent -- rerun "
                    "make_supplementary_material.py rather than fitting."
                )
    return inputs

def _relative_deviation(values: np.ndarray, reference: np.ndarray) -> float:
    None

    scale = max(float(np.abs(reference).max()), 1e-300)
    return float(np.abs(np.asarray(values) - np.asarray(reference)).max()) / scale

def describe_checks(inputs: ReleasedInputs) -> str:
    None

    labels = {
        "other_bkg": "other backgrounds  vs Npred_OtherBkg",
        "bkg_sum": "nine components    vs Npred_best_fit - Npred_signal",
        "kernel": "kernel x flux      vs Npred_unosc",
    }
    lines = []
    for key, label in labels.items():
        value = inputs.checks.get(key)
        lines.append(f"  {label:48s} {value:.3e}" if value is not None else f"  {label:48s} n/a")
    return "\n".join(lines)

__all__ = [
    "BKG_COLUMNS",
    "CSV_COVARIANCE",
    "CSV_KERNEL",
    "CSV_PROMPT",
    "CSV_PER_CORE",
    "InputCheckError",
    "ReleasedInputs",
    "bin_edges_from_centres",
    "describe_checks",
    "load_released_inputs",
    "read_kernel_metadata",
    "read_per_core_flux",
]
