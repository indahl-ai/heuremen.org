# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None

from __future__ import annotations

from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from .config import DEFAULT_CONFIG, FitterConfig, load_config
from .inputs import ReleasedInputs, describe_checks, load_released_inputs
from .oscillate import four_pi_r2_cm2, survival_probability

class JunoCsvModel:
    None

    def __init__(
        self,
        config: Optional[FitterConfig] = None,
        config_path=DEFAULT_CONFIG,
        csv_dir: Optional[str] = None,
        fit_mo: str = "NO",
        constrain_sinsq13: bool = True,
        constrain_dmsq31: bool = False,
        osci_set: Optional[str] = None,
    ) -> None:
        self.cfg = config if config is not None else load_config(config_path)
        self.fit_mo = str(fit_mo).upper()
        if self.fit_mo not in ("NO", "IO"):
            raise ValueError(f"fit_mo must be 'NO' or 'IO', got {fit_mo!r}")

        self.constrain_sinsq13 = bool(constrain_sinsq13)
        self.constrain_dmsq31 = bool(constrain_dmsq31)
        self.osci_set_name = osci_set or self.cfg.osc_default_set
        self.osc = self.cfg.osc_set(self.osci_set_name)

        self.free_bkg_rate = set(self.cfg.backgrounds.free_rate)

        target = str(csv_dir) if csv_dir is not None else self.cfg.csv_dir
        self.inputs: ReleasedInputs = load_released_inputs(
            target, self.cfg.backgrounds.names
        )
        self._build_background()
        self._build_parameters()

    def _build_background(self) -> None:
        cfg = self.cfg.backgrounds
        n_bkg = len(self.bkg_names)
        post_rate = np.asarray(cfg.postfit_rate, dtype=np.float64)
        pre_rate = np.asarray(cfg.prefit_rate, dtype=np.float64)
        if n_bkg != self.inputs.bkg_spectra.shape[0]:
            raise ValueError(
                f"{n_bkg} background names but {self.inputs.bkg_spectra.shape[0]} spectra"
            )

        measured = self.inputs.bkg_spectra.sum(axis=1) / self.cfg.live_time_days
        rel = np.abs(measured - post_rate) / np.maximum(post_rate, 1e-30)
        if rel.max() > 1e-3:
            bad = {
                name: (float(measured[i]), float(post_rate[i]))
                for i, name in enumerate(self.bkg_names)
                if rel[i] > 1e-4
            }
            raise ValueError(
                "backgrounds.postfit_rate in config.yaml disagrees with the released "
                f"spectra (total/live_time vs config): {bad}"
            )

        self.bkg_unit = self.inputs.bkg_spectra * (pre_rate / post_rate)[:, None]
        self.bkg_prefit_rate = pre_rate
        self.bkg_postfit_rate = post_rate
        self.bkg_sigma = np.asarray(
            [cfg.sigma_for(name) for name in self.bkg_names], dtype=np.float64
        )
        self.bkg_b2b_coefficient = self._build_b2b_coefficient()

        self.bkg_b2b_variance = (self.bkg_b2b_coefficient * self.inputs.bkg_spectra**2).sum(axis=0)

    def _build_b2b_coefficient(self) -> np.ndarray:
        None

        spec = self.cfg.b2b
        widths = np.diff(self.inputs.bin_edges)
        coefficient = np.zeros((len(self.bkg_names), self.inputs.n_bins), dtype=np.float64)
        for k, name in enumerate(self.bkg_names):
            if name in spec.skip_components or not spec.constrain_shape[k]:
                continue
            block = np.full(self.inputs.n_bins, float(spec.sigma_bkg[k]) ** 2, dtype=np.float64)
            if spec.data_driven[k]:
                factor = spec.sigma_bkg_b2b_binwith[k]
                if factor is None:
                    raise ValueError(
                        f"background_bin2bin.sigma_bkg_b2b_binwith[{k}] is required for the "
                        f"data-driven component {name!r}"
                    )
                block = block * float(factor) / widths
            coefficient[k] = block
        return coefficient

    def _build_parameters(self) -> None:
        names = ["dmsq31", "sinsq12", "dmsq21", "sinsq13", "alpha_rho_ME", "alpha_D"]
        names.extend(f"alpha_bkg_{name}" for name in self.bkg_names)
        self.fit_para_names: List[str] = names

        init = self.cfg.osc_initial
        dmsq31_init = float(init["dmsq31"])
        if self.fit_mo == "IO" and dmsq31_init > 0:
            dmsq31_init = -abs(self.osc.center("IO"))
        values = [
            dmsq31_init,
            float(init["sinsq12"]),
            float(init["dmsq21"]),
            float(init["sinsq13"]),
            0.0,
            0.0,
        ]
        values.extend([0.0] * len(self.bkg_names))
        self.fit_para_init: List[float] = values

    @property
    def bkg_names(self) -> List[str]:
        return self.inputs.bkg_names

    @property
    def n_bins(self) -> int:
        return self.inputs.n_bins

    def _parameter_dict(self, par: Sequence[float]) -> Dict[str, float]:
        if len(par) != len(self.fit_para_names):
            raise ValueError(f"expected {len(self.fit_para_names)} parameters, got {len(par)}")
        return dict(zip(self.fit_para_names, (float(v) for v in par)))

    def signal_spectrum(self, values: Mapping[str, float], oscillate: bool = True) -> np.ndarray:
        None

        arrival = np.zeros_like(self.inputs.enu)
        for core, baseline in enumerate(self.inputs.baselines_m):
            if oscillate:
                weight = survival_probability(
                    self.inputs.enu,
                    float(baseline),
                    float(values["dmsq31"]),
                    float(values["sinsq12"]),
                    float(values["dmsq21"]),
                    float(values["sinsq13"]),
                    float(values["alpha_rho_ME"]),
                ) / four_pi_r2_cm2(float(baseline))
            else:
                weight = 1.0 / four_pi_r2_cm2(float(baseline))
            arrival = arrival + weight * self.inputs.core_flux[core]
        return (self.inputs.kernel @ arrival) * (1.0 + float(values["alpha_D"]))

    def background_components(self, values: Mapping[str, float]) -> np.ndarray:
        pulls = np.asarray(
            [1.0 + float(values[f"alpha_bkg_{name}"]) for name in self.bkg_names],
            dtype=np.float64,
        )
        return self.bkg_unit * pulls[:, None]

    def background_spectrum(self, values: Mapping[str, float]) -> np.ndarray:
        components = self.background_components(values)
        self._last_bkg_components = components
        return components.sum(axis=0)

    def background_bin2bin_variance(self, values: Mapping[str, float]) -> np.ndarray:
        None

        if self.cfg.b2b.mode != "relative":
            return self.bkg_b2b_variance
        components = getattr(self, "_last_bkg_components", None)
        if components is None:
            components = self.background_components(values)
        return (self.bkg_b2b_coefficient * components**2).sum(axis=0)

    def expected_spectrum(self, par: Sequence[float]) -> Tuple[np.ndarray, np.ndarray]:
        values = self._parameter_dict(par)
        return self.signal_spectrum(values), self.background_spectrum(values)

    def penalty_terms(self, values: Mapping[str, float]) -> Dict[str, float]:
        cfg = self.cfg
        terms: Dict[str, float] = {}
        if self.constrain_sinsq13:
            terms["constraint_sinsq13"] = float(
                ((values["sinsq13"] - cfg.sinsq13_center) / cfg.sigma_sinsq13) ** 2
            )
        if self.constrain_dmsq31:
            for index, pull in enumerate(self.osc.pulls):
                terms[f"constraint_dmsq31_{index}"] = float(
                    ((values["dmsq31"] - pull.center(self.fit_mo)) / pull.sigma(self.fit_mo)) ** 2
                )
        terms["alpha_rho_ME"] = float((values["alpha_rho_ME"] / cfg.sigma_alpha_rho_ME) ** 2)
        terms["alpha_D"] = float(
            ((values["alpha_D"] - cfg.alpha_D_center) / cfg.sigma_alpha_D) ** 2
        )
        for i, name in enumerate(self.bkg_names):
            if name in self.free_bkg_rate:
                continue
            terms[f"alpha_bkg_{name}"] = float(
                (values[f"alpha_bkg_{name}"] / float(self.bkg_sigma[i])) ** 2
            )
        return terms

    def chi2_terms(self, par: Sequence[float]) -> Tuple[float, float]:
        None

        values = self._parameter_dict(par)
        signal = self.signal_spectrum(values)
        background = self.background_spectrum(values)
        expected = np.maximum(signal + background, 1e-12)
        observed = np.maximum(self.inputs.nobs, 0.0)

        with np.errstate(divide="ignore"):
            cnp = np.where(observed > 0, 3.0 / (1.0 / np.maximum(observed, 1e-300) + 2.0 / expected), 2.0 * expected)
        b2b = np.maximum(self.background_bin2bin_variance(values), 0.0)

        covariance = self.inputs.covariance + np.diag(cnp + b2b)
        residual = observed - expected

        block = covariance + np.eye(covariance.shape[0]) * 1e-10

        data_term = float(residual @ np.linalg.solve(block, residual))
        penalty = float(sum(self.penalty_terms(values).values()))
        return data_term, penalty

    def chi2(self, par: Sequence[float]) -> float:
        data_term, penalty = self.chi2_terms(par)
        return data_term + penalty

    def parameter_table(self, par: Sequence[float], errors: Optional[Sequence[float]] = None) -> str:
        lines = []
        for i, name in enumerate(self.fit_para_names):
            if errors is None:
                lines.append(f"  {name:22s} = {float(par[i]): .8g}")
            else:
                lines.append(f"  {name:22s} = {float(par[i]): .8g} +/- {float(errors[i]):.3g}")
        return "\n".join(lines)

    def input_summary(self) -> str:
        inputs = self.inputs
        lines = [
            f"data set          : {self.cfg.dataset}  ({self.cfg.live_time_days} d)",
            f"CSV folder        : {inputs.csv_dir}",
            f"covariance        : {inputs.covariance_file} "
            f"(bin-to-bin mode '{self.cfg.b2b.mode}')",
            f"bins x cores      : {inputs.n_bins} x {len(inputs.core_names)}",
            "cross-file checks :",
            describe_checks(inputs),
        ]
        return "\n".join(lines)

__all__ = ["JunoCsvModel"]
