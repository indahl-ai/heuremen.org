# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None

from __future__ import annotations

import math

import numpy as np

RHO_ROCK_KG_M3 = 2.45e3
M_UNIFIED_ATOMIC_KG = 1.6605390666e-27
GF_GEV_MINUS2 = 1.1663787e-5
HBAR_C = 197.3269804

DM2_CONVERSION = 1.266932679815373

def matter_potential_A0(alpha_rho_ME: float = 0.0) -> float:
    None

    n_e = RHO_ROCK_KG_M3 * (1.0 + alpha_rho_ME) / M_UNIFIED_ATOMIC_KG / 2.0
    return -2 * 2**0.5 * GF_GEV_MINUS2 * n_e * HBAR_C**3 * 1e-39

def survival_probability(
    enu,
    baseline_m: float,
    dmsq31: float,
    sinsq12: float,
    dmsq21: float,
    sinsq13: float,
    alpha_rho_ME: float = 0.0,
):
    None

    energy = np.asarray(enu, dtype=np.float64)
    delta_m32_sq = dmsq31 - dmsq21
    a_matter = energy * matter_potential_A0(alpha_rho_ME)

    delta_m_sq_ee = dmsq31 * (1.0 - sinsq12) + delta_m32_sq * sinsq12

    cos_2theta_12 = 1.0 - 2.0 * sinsq12
    cos_2theta_13 = 1.0 - 2.0 * sinsq13

    delta_m_sq_ee_M = delta_m_sq_ee * (
        ((cos_2theta_13 - a_matter / delta_m_sq_ee) ** 2 + 4 * sinsq13 * (1 - sinsq13)) ** 0.5
    )
    cos_2theta_13_M = (delta_m_sq_ee * cos_2theta_13 - a_matter) / delta_m_sq_ee_M
    a_matter_prime = 0.5 * (a_matter + delta_m_sq_ee - delta_m_sq_ee_M)
    cos_sq_theta_13_M_minus_theta_13 = (
        (delta_m_sq_ee_M + delta_m_sq_ee - a_matter * cos_2theta_13) * 0.5 / delta_m_sq_ee_M
    )
    delta_m21_sq_M = dmsq21 * (
        (cos_2theta_12 - a_matter_prime / dmsq21) ** 2
        + cos_sq_theta_13_M_minus_theta_13 * 4 * sinsq12 * (1 - sinsq12)
    ) ** 0.5
    cos_2theta_12_M = (dmsq21 * cos_2theta_12 - a_matter_prime) / delta_m21_sq_M

    sin_sq_theta13_M = (1 - cos_2theta_13_M) / 2
    sin_sq_2theta13_M = 1 - cos_2theta_13_M * cos_2theta_13_M
    sin_sq_theta12_M = (1 - cos_2theta_12_M) / 2
    sin_sq_2theta12_M = 1 - cos_2theta_12_M * cos_2theta_12_M

    delta_m31_sq_M = delta_m_sq_ee_M + sin_sq_theta12_M * delta_m21_sq_M
    delta_m32_sq_M = delta_m31_sq_M - delta_m21_sq_M

    delta21 = DM2_CONVERSION * delta_m21_sq_M * baseline_m / energy
    delta31 = DM2_CONVERSION * delta_m31_sq_M * baseline_m / energy
    delta32 = DM2_CONVERSION * delta_m32_sq_M * baseline_m / energy

    return (
        1.0
        - sin_sq_2theta13_M
        * (
            (1 - sin_sq_theta12_M) * np.sin(delta31) ** 2
            + sin_sq_theta12_M * np.sin(delta32) ** 2
        )
        - (1 - sin_sq_theta13_M) ** 2 * sin_sq_2theta12_M * np.sin(delta21) ** 2
    )

def survival_probability_vacuum(
    enu,
    baseline_m: float,
    dmsq31: float,
    sinsq12: float,
    dmsq21: float,
    sinsq13: float,
):
    None

    energy = np.asarray(enu, dtype=np.float64)
    delta21 = DM2_CONVERSION * dmsq21 * baseline_m / energy
    delta31 = DM2_CONVERSION * dmsq31 * baseline_m / energy
    delta32 = DM2_CONVERSION * (dmsq31 - dmsq21) * baseline_m / energy
    return (
        1.0
        - 4 * sinsq13 * (1 - sinsq13)
        * ((1 - sinsq12) * np.sin(delta31) ** 2 + sinsq12 * np.sin(delta32) ** 2)
        - (1 - sinsq13) ** 2 * 4 * sinsq12 * (1 - sinsq12) * np.sin(delta21) ** 2
    )

def four_pi_r2_cm2(baseline_m: float) -> float:
    None

    return 4.0 * math.pi * float(baseline_m) ** 2 * 100.0**2

__all__ = [
    "DM2_CONVERSION",
    "four_pi_r2_cm2",
    "matter_potential_A0",
    "survival_probability",
    "survival_probability_vacuum",
]
