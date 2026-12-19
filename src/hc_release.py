"""
hc_release.py
==============
Python re-implementation (and audit) of the "HC Release Calculator v7" Excel workbook
(hydrocarbon release rate, release quantity and Process-Safety-Event tier classification)
plus physics cross-checks, a time-dependent blow-down model, a frequency-weighted
Monte-Carlo risk model, consequence screening (jet fire / flammable cloud) and the
Bonn-Agreement oil-appearance volume estimator.

Unit convention: SI inside the physics functions; the Excel-replica functions accept the
same engineering units as the yellow input cells (mm, psig, deg F, minutes, ppm).
"""
# %% [cell: imports]
import math
from dataclasses import dataclass, asdict
from typing import Optional
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.stats import norm

# %% [cell: constants]
PSI = 6894.76               # Pa per psi (value used in the workbook)
R_U = 8314.0                # J/(kmol K)  (DataCalc!L6)
CD_GAS, CD_LIQ = 0.8, 0.6   # discharge coefficients (DataCalc!L3, L2)
BETA_CH4 = 0.67             # choked-flow factor for methane (DataCalc!L5)
CO_OUT = 1.0                # outflow coefficient (DataCalc!L7)
Z_GAS = 0.9                 # fixed compressibility factor (hard-coded in D94/I12)
MW_CH4 = 16.04              # kg/kmol (hard-coded in D92)
RHO_CRUDE, RHO_COND = 684.0, 626.0     # kg/m3
RHO_WATER = 1000.0
P_ATM_LIQ = 101352.0        # Pa, hard-coded in D97 (topside liquid)
P_SEABED = 4 * 14.7 * PSI   # Pa, pressure at seabed used for pipeline-with-concrete cases
BBL_PER_M3 = 6.28981
CRACK_DEFAULT_MM = 2.5      # 'Concrete Effect'!B2

MATERIALS = ("Gas", "Crude", "Multiphase", "Condensate")
LOCATIONS = ("Topside", "Pipeline")

# %% [cell: excel_replica]
@dataclass
class ReleaseCase:
    """Yellow input cells of sheet 'HC Release Calc (v4)'."""
    material: str = "Gas"            # E13
    location: str = "Topside"        # E14  (Pipeline = riser / concrete-coated pipe, Topside = bare pipe)
    duration_min: float = 145.0      # E15
    hole_mm: float = 5.0             # E16
    pressure_psig: float = 500.0     # E17
    temp_F: Optional[float] = None      # I16 (None = blank cell; Excel then treats it as 0 degF!)
    watercut: float = 0.99           # I14
    toxic_ppm: float = 0.0           # I17
    crack_mm: float = CRACK_DEFAULT_MM   # 'Concrete Effect'!B2

    def validate(self):
        if self.material not in MATERIALS:
            raise ValueError(f"material must be one of {MATERIALS}")
        if self.location not in LOCATIONS:
            raise ValueError(f"location must be one of {LOCATIONS}")
        if self.duration_min <= 0 or self.hole_mm <= 0:
            raise ValueError("duration and hole diameter must be > 0")


def tier_gas(kg_per_hr):
    """E22: one-hour-normalised gas release tier (>500 / >50 / >0 kg/h)."""
    k = np.asarray(kg_per_hr, float)
    return np.where(k > 500, "Tier 1", np.where(k > 50, "Tier 2", np.where(k > 0, "Tier 3", "Non Gas")))


def tier_liquid(bbl_per_hr, kg_per_hr):
    """I24: one-hour-normalised liquid release tier (>7 bbl or >1000 kg; >0.7 bbl or >100 kg)."""
    b, k = np.asarray(bbl_per_hr, float), np.asarray(kg_per_hr, float)
    return np.where((b > 7) | (k > 1000), "Tier 1",
                    np.where((b > 0.7) | (k > 100), "Tier 2",
                             np.where((b > 0) | (k > 0), "Tier 3", "Non Liquid")))


def tier_toxic(kg_per_hr):
    """E25: toxic release tier (>25 / >2.5 / >0 kg/h)."""
    k = np.asarray(kg_per_hr, float)
    return np.where(k > 25, "Tier 1", np.where(k > 2.5, "Tier 2", np.where(k > 0, "Tier 3", "Non Toxic")))


def concrete_correction_factor(hole_mm, crack_mm=CRACK_DEFAULT_MM):
    """'Concrete Effect'!B3: CCF = sqrt((d_hole_roundup/d_crack)^4 + 1)  (two orifices in series)."""
    return np.sqrt((np.ceil(np.asarray(hole_mm, float) - 1e-12) ** 4) / np.asarray(crack_mm, float) ** 4 + 1)


def excel_gas_rate(hole_mm, p_pa, rho_gas, location="Topside", crack_mm=CRACK_DEFAULT_MM):
    """D96 (kg/s): 0.8 * A * Co * Beta * sqrt(dP * rho), pipeline divided by CCF."""
    A = np.pi / 4 * (np.asarray(hole_mm, float) / 1000) ** 2
    if location == "Pipeline":
        dp = p_pa - P_SEABED
        return CD_GAS * A * CO_OUT * BETA_CH4 * np.sqrt(np.maximum(dp, 0) * rho_gas) / concrete_correction_factor(hole_mm, crack_mm)
    return CD_GAS * A * CO_OUT * BETA_CH4 * np.sqrt(p_pa * rho_gas)


def excel_liquid_rate(hole_mm, p_pa, rho_liq, location="Topside", crack_mm=CRACK_DEFAULT_MM):
    """D97 (kg/s): 0.6 * A * sqrt(2 * dP * rho); topside dP = P - 101352 Pa, pipeline dP = P - P_seabed, / CCF."""
    A = np.pi / 4 * (np.asarray(hole_mm, float) / 1000) ** 2
    if location == "Pipeline":
        dp = p_pa - P_SEABED
        return CD_LIQ * A * np.sqrt(2 * np.maximum(dp, 0) * rho_liq) / concrete_correction_factor(hole_mm, crack_mm)
    return CD_LIQ * A * np.sqrt(2 * np.maximum(p_pa - P_ATM_LIQ, 0) * rho_liq)


def excel_gas_density(p_pa, T_K):
    """D94 / I12: rho = P*M/(R*T*Z) with Z = 0.9 and P used as given (psig -> Pa, no +atm)."""
    return p_pa * MW_CH4 / (R_U * T_K * Z_GAS)


def excel_model(case: ReleaseCase) -> dict:
    """
    Cell-by-cell replica of the workbook. Returns the same quantities the sheet shows.
    A blank release temperature (temp_F=None) reproduces Excel's behaviour (treated as 0 degF).
    """
    case.validate()
    mat, loc = case.material, case.location
    temp_F = 0.0 if case.temp_F is None else case.temp_F
    p_pa = case.pressure_psig * PSI                                   # D88
    T_K = (temp_F - 32) * 5 / 9 + 273.15                              # D89
    hole_ru = math.ceil(case.hole_mm - 1e-12)                         # D87
    is_gas = mat in ("Gas", "Multiphase")
    is_liq = mat in ("Crude", "Multiphase", "Condensate")
    rho_g = float(excel_gas_density(p_pa, T_K)) if is_gas else np.nan                         # D94
    rho_l = (RHO_COND if mat == "Condensate" else
             RHO_CRUDE * (1 - case.watercut) + RHO_WATER * case.watercut) if is_liq else np.nan   # D95
    q_g = float(excel_gas_rate(case.hole_mm, p_pa, rho_g, loc, case.crack_mm)) if is_gas else 0.0     # D96
    q_l = float(excel_liquid_rate(case.hole_mm, p_pa, rho_l, loc, case.crack_mm)) if is_liq else 0.0   # D97
    dur_s = case.duration_min * 60
    out = dict(T_K=T_K, hole_roundup=hole_ru, rho_gas=rho_g, rho_liq=rho_l,
               CCF=float(concrete_correction_factor(case.hole_mm, case.crack_mm)),
               gas_rate=q_g, gas_qty_kg=q_g * dur_s, gas_kg_hr=q_g * 3600)
    out["gas_tier"] = str(tier_gas(out["gas_kg_hr"]))
    # liquid (I20-I24)
    oil_frac = 1 - case.watercut
    liq_kg = q_l * dur_s * oil_frac                                                            # I22
    if mat in ("Crude", "Multiphase"):
        bopd = q_l * 24 * 3600 * oil_frac / RHO_CRUDE * BBL_PER_M3                              # I21
        bbl = q_l * dur_s * oil_frac / RHO_CRUDE * BBL_PER_M3                                   # I23
    elif mat == "Condensate":
        bopd = q_l / RHO_COND * BBL_PER_M3          # I21 as written (no x86400 -> actually bbl/s, see audit)
        bbl = q_l * dur_s * oil_frac / RHO_COND * BBL_PER_M3
    else:
        bopd = bbl = 0.0
    out.update(liq_rate=q_l, liq_bopd=bopd, liq_qty_kg=liq_kg, liq_qty_bbl=bbl,
               liq_kg_hr=q_l * 3600,
               liq_tier=str(tier_liquid(bbl * 60 / case.duration_min, liq_kg * 60 / case.duration_min)))
    tox = q_g * dur_s * case.toxic_ppm / 1e6                                                   # E24
    out.update(tox_qty=tox, tox_tier=str(tier_toxic(tox * 60 / case.duration_min)))
    return out

# %% [cell: improved]
P_ATM_PA = 101325.0
P_SEABED_ABS = 4 * 14.7 * PSI    # the workbook's 4 x 14.7 psi, read as ABSOLUTE ambient pressure at seabed


def improved_model(case: ReleaseCase) -> dict:
    """
    Same structure as the workbook but with the audit findings corrected:
      1. pressure basis: input psig -> absolute (+14.696 psi); liquid driving force = gauge pressure
      2. compressibility from Papay (real gas) instead of the fixed Z = 0.9
      3. choked-flow factor Beta computed from gamma (0.6673) instead of the rounded 0.67
      4. blank release temperature -> 100 degF (the workbook's own recommended default)
      5. oil quantity from the VOLUME fraction of oil in the mixture (mass fraction = rho_o (1-wc)/rho_mix)
      6. condensate: no watercut applied to quantity; bopd with the missing x86400
    Same output keys as excel_model().
    """
    case.validate()
    mat, loc = case.material, case.location
    temp_F = 100.0 if case.temp_F is None else case.temp_F
    T_K = (temp_F - 32) * 5 / 9 + 273.15
    p_abs = (case.pressure_psig + 14.696) * PSI
    is_gas, is_liq = mat in ("Gas", "Multiphase"), mat in ("Crude", "Multiphase", "Condensate")
    ccf = float(concrete_correction_factor(case.hole_mm, case.crack_mm))
    A = np.pi / 4 * (case.hole_mm / 1000) ** 2
    out = dict(T_K=T_K, CCF=ccf)
    q_g = 0.0
    if is_gas:
        z = float(z_papay(p_abs, T_K))
        rho = p_abs * MW_CH4 / (R_U * T_K * z)
        dp = p_abs - (P_SEABED_ABS if loc == "Pipeline" else 0.0)
        q_g = CD_GAS * A * choked_beta(1.3) * math.sqrt(max(dp, 0) * rho) / (ccf if loc == "Pipeline" else 1.0)
        out["rho_gas"] = rho
    dur = case.duration_min * 60
    out.update(gas_rate=q_g, gas_qty_kg=q_g * dur, gas_kg_hr=q_g * 3600)
    out["gas_tier"] = str(tier_gas(out["gas_kg_hr"]))
    q_l = oil_kg = bbl = bopd = 0.0
    if is_liq:
        wc = 0.0 if mat == "Condensate" else case.watercut
        rho_o = RHO_COND if mat == "Condensate" else RHO_CRUDE
        rho_mix = rho_o * (1 - wc) + RHO_WATER * wc
        dp = (case.pressure_psig * PSI) if loc == "Topside" else (p_abs - P_SEABED_ABS)
        q_l = CD_LIQ * A * math.sqrt(2 * rho_mix * max(dp, 0)) / (ccf if loc == "Pipeline" else 1.0)
        oil_vol_rate = q_l / rho_mix * (1 - wc)                     # m3 oil / s
        oil_kg, bbl, bopd = oil_vol_rate * rho_o * dur, oil_vol_rate * dur * BBL_PER_M3, oil_vol_rate * 86400 * BBL_PER_M3
    out.update(liq_rate=q_l, liq_qty_kg=oil_kg, liq_qty_bbl=bbl, liq_bopd=bopd, liq_kg_hr=q_l * 3600,
               liq_tier=str(tier_liquid(bbl * 60 / case.duration_min, oil_kg * 60 / case.duration_min)))
    tox = q_g * dur * case.toxic_ppm / 1e6
    out.update(tox_qty=tox, tox_tier=str(tier_toxic(tox * 60 / case.duration_min)))
    return out

# %% [cell: yellow_book]
def z_papay(p_pa, T_K, Pc=45.99e5, Tc=190.6):
    """Papay (1968) compressibility factor for methane."""
    pr, tr = np.asarray(p_pa, float) / Pc, np.asarray(T_K, float) / Tc
    return 1 - 3.52 * pr * np.exp(-2.260 * tr) + 0.274 * pr ** 2 * np.exp(-1.878 * tr)


def choked_beta(gamma):
    """Beta = sqrt(gamma * (2/(gamma+1))^((gamma+1)/(gamma-1))); the workbook rounds it to 0.67 for gamma = 1.3."""
    return math.sqrt(gamma * (2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))


def orifice_gas_rate(p_abs, T_K, d_hole_m, Cd=0.8, gamma=1.3, M=16.04, Z=None, p_amb=101325.0):
    """
    Gas discharge through an orifice, Yellow Book (CPR 14E) 2.5.2.2: choked when
    p_amb/p <= (2/(g+1))^(g/(g-1)), otherwise sub-sonic.  Z=None -> Papay real-gas Z. [kg/s]
    """
    p_abs, T_K, d_hole_m = (np.asarray(v, float) for v in (p_abs, T_K, d_hole_m))
    Zv = z_papay(p_abs, T_K) if Z is None else Z
    rho = p_abs * M / (R_U * T_K * Zv)
    A = np.pi / 4 * d_hole_m ** 2
    r = np.clip(p_amb / p_abs, 0, 1)
    r_crit = (2 / (gamma + 1)) ** (gamma / (gamma - 1))
    m_ch = Cd * A * np.sqrt(gamma * rho * p_abs * (2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))
    m_sub = Cd * A * np.sqrt(np.maximum(2 * rho * p_abs * gamma / (gamma - 1) * (r ** (2 / gamma) - r ** ((gamma + 1) / gamma)), 0))
    return np.where(r <= r_crit, m_ch, m_sub)


def orifice_liquid_rate(dp, rho, d_hole_m, Cd=0.6):
    """Bernoulli orifice flow for liquid: m = Cd A sqrt(2 rho dP)."""
    return Cd * np.pi / 4 * np.asarray(d_hole_m, float) ** 2 * np.sqrt(2 * np.asarray(rho, float) * np.maximum(dp, 0))


def series_orifice_pressure(P1, P2, A_hole, A_crack, rho, Cd=0.8, tol=1e-10):
    """
    Intermediate pressure Pi and flow for a hole (P1 -> Pi) in series with a concrete crack (Pi -> P2),
    incompressible-style orifice law as in the workbook sheet 'Concrete Effect'.  Solved by bisection.
    """
    lo, hi = P2, P1
    for _ in range(200):
        Pi = 0.5 * (lo + hi)
        q1 = Cd * A_hole * np.sqrt(rho * (P1 - Pi))
        q2 = Cd * A_crack * np.sqrt(rho * (Pi - P2))
        if q1 > q2:
            lo = Pi
        else:
            hi = Pi
        if hi - lo < tol * P1:
            break
    Pi = 0.5 * (lo + hi)
    return Pi, Cd * A_hole * np.sqrt(rho * (P1 - Pi))

# %% [cell: blowdown]
def blowdown(V_m3, p0_pa, T0_K, d_hole_m, t_end_s, Cd=0.8, gamma=1.3, M=16.04, Z=0.9,
             mode="isothermal", p_amb=101325.0, n_eval=600):
    """
    Release from an isolated gas inventory of volume V (depressurisation through the hole).
      mode = "isothermal": T stays at T0 (upper bound on released mass rate, wall heat transfer dominant)
      mode = "adiabatic" : reversible adiabatic expansion (T falls; lower bound on rate)
    The workbook instead multiplies the INITIAL rate by the duration (= unlimited supply).
    Returns dict(t, rate, mass_released, p, inventory0).
    """
    R_s = R_U / M * Z                                   # specific gas constant incl. Z   [J/(kg K)]
    rho0 = p0_pa / (R_s * T0_K)
    A = np.pi / 4 * d_hole_m ** 2
    r_crit = (2 / (gamma + 1)) ** (gamma / (gamma - 1))

    def p_of(rho):
        return rho * R_s * T0_K if mode == "isothermal" else p0_pa * (rho / rho0) ** gamma

    def rate(rho):
        p = p_of(rho)
        if p <= p_amb:
            return 0.0
        r = p_amb / p
        if r <= r_crit:
            return Cd * A * math.sqrt(gamma * rho * p * (2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))
        return Cd * A * math.sqrt(max(2 * rho * p * gamma / (gamma - 1) * (r ** (2 / gamma) - r ** ((gamma + 1) / gamma)), 0))

    t_eval = np.linspace(0, t_end_s, n_eval)
    sol = solve_ivp(lambda t, y: [-rate(y[0]) / V_m3], (0, t_end_s), [rho0], t_eval=t_eval,
                    method="LSODA", rtol=1e-8, atol=1e-10)
    rho_t = sol.y[0]
    m_rel = (rho0 - rho_t) * V_m3
    q = np.array([rate(r) for r in rho_t])
    return dict(t=sol.t, rate=q, mass_released=m_rel, p=np.array([p_of(r) for r in rho_t]), inventory0=rho0 * V_m3)

# %% [cell: frequency]
HOLE_CLASSES = [("1-3 mm", 1, 3), ("3-10 mm", 3, 10), ("10-50 mm", 10, 50), ("50-150 mm", 50, 150), (">150 mm", 150, np.inf)]
PIPE_DIAMETERS_IN = [2, 6, 12, 18, 24, 36]
# Leak-frequency tables copied from hidden sheet 'DataCalc' (units not stated in the workbook; read as per item-year).
_PIPES = [[4.4e-05, 6.5e-05, 9.6e-05, 1.2e-04, 1.5e-04, 2.1e-04],
          [1.8e-05, 2.6e-05, 3.9e-05, 5.1e-05, 6.2e-05, 8.5e-05],
          [1.5e-05, 1.1e-05, 1.6e-05, 2.1e-05, 2.5e-05, 3.4e-05],
          [0.0, 8.5e-06, 3.2e-06, 4.1e-06, 5.1e-06, 6.9e-06],
          [0.0, 0.0, 7.0e-06, 7.6e-06, 8.2e-06, 9.3e-06]]
_ACT_VALVES = [[4.2e-04, 3.6e-04, 3.3e-04, 3.1e-04, 3.0e-04, 2.8e-04],
               [1.8e-04, 1.5e-04, 1.4e-04, 1.3e-04, 1.3e-04, 1.2e-04],
               [1.1e-04, 6.6e-05, 6.0e-05, 5.6e-05, 5.4e-05, 5.0e-05],
               [0.0, 3.3e-05, 1.3e-05, 1.2e-05, 1.1e-05, 1.1e-05],
               [0.0, 0.0, 1.8e-05, 1.8e-05, 1.8e-05, 1.7e-05]]
LEAK_FREQ = {"Steel process pipes": _PIPES, "Flanges": _PIPES, "Actuated valves": _ACT_VALVES}


def leak_frequency_table(category="Steel process pipes") -> pd.DataFrame:
    return pd.DataFrame(LEAK_FREQ[category], index=[c[0] for c in HOLE_CLASSES],
                        columns=[f'{d}"' for d in PIPE_DIAMETERS_IN])


def monte_carlo_release(category="Steel process pipes", pipe_in=6, n_per_class=20000, p_psig=500.0,
                        p_cv=0.05, T_F_range=(60.0, 140.0), cd_range=(0.6, 1.0), duration_min=60.0,
                        location="Topside", seed=42):
    """
    Frequency-weighted Monte Carlo of the Excel gas-release model.  For every hole-size class of the
    leak-frequency table: hole ~ log-uniform inside the class, P ~ Normal(p, p_cv*p), T ~ U(T_F_range),
    Cd_gas ~ U(cd_range) (the workbook fixes Cd = 0.8).
    Returns a DataFrame (one row per sample) with class frequency weight [1/yr] per sample.
    """
    rng = np.random.default_rng(seed)
    freq = leak_frequency_table(category)[f'{pipe_in}"']
    pipe_mm = pipe_in * 25.4
    rows = []
    for (label, lo, hi), f in zip(HOLE_CLASSES, freq.values):
        if f <= 0:
            continue
        hi_eff = min(hi, max(pipe_mm, lo * 1.01))
        hole = np.exp(rng.uniform(np.log(lo), np.log(hi_eff), n_per_class))
        p = np.maximum(rng.normal(p_psig, p_cv * p_psig, n_per_class), 80.0)
        T_F = rng.uniform(*T_F_range, n_per_class)
        cd = rng.uniform(*cd_range, n_per_class)
        p_pa, T_K = p * PSI, (T_F - 32) * 5 / 9 + 273.15
        rho = excel_gas_density(p_pa, T_K)
        A = np.pi / 4 * (hole / 1000) ** 2
        q = cd * A * CO_OUT * BETA_CH4 * np.sqrt(np.maximum(p_pa - (P_SEABED if location == "Pipeline" else 0), 0) * rho)
        if location == "Pipeline":
            q = q / concrete_correction_factor(hole)
        rows.append(pd.DataFrame({"class": label, "hole_mm": hole, "p_psig": p, "T_F": T_F, "Cd": cd,
                                  "rate_kgs": q, "kg_hr": q * 3600, "qty_kg": q * duration_min * 60,
                                  "freq_per_sample": f / n_per_class}))
    df = pd.concat(rows, ignore_index=True)
    df["tier"] = tier_gas(df["kg_hr"])
    return df

# %% [cell: consequence]
LHV_CH4 = 50.0e6    # J/kg
LFL_CH4 = 0.05      # mol fraction


def flame_length(m_dot):
    """API RP 521 jet flame length [m] from release rate [kg/s]."""
    return 0.00326 * (np.asarray(m_dot, float) * LHV_CH4) ** 0.478


def radiation_flux(m_dot, R, F_rad=0.2, T_air=298.15, RH=0.7):
    """Point-source flux [W/m2] at distance R [m] from flame centre, Pietersen & Huerta transmissivity."""
    R = np.maximum(np.asarray(R, float), 0.1)
    p_w = RH * 101325 * np.exp(14.4114 - 5328 / T_air)
    tau = np.clip(2.02 * (p_w * R) ** -0.09, 0, 1)
    return tau * F_rad * m_dot * LHV_CH4 / (4 * np.pi * R ** 2)


def distance_to_flux(m_dot, flux, r_max=2000.0):
    r = np.linspace(0.1, r_max, 40000)
    ok = radiation_flux(m_dot, r) >= flux
    return float(r[ok].max()) if ok.any() else 0.0


def plume_centerline(m_dot, x, u=1.5, H=0.0, stab="F"):
    """Ground-level centreline concentration [kg/m3], Gaussian plume with ground reflection, Briggs rural sigmas.
    H = 0 (default) is the conservative ground-level release used for screening."""
    ay, az, bz = {"A": (0.22, 0.20, 0.0), "B": (0.16, 0.12, 0.0), "C": (0.11, 0.08, 0.0002),
                  "D": (0.08, 0.06, 0.0015), "E": (0.06, 0.03, 0.0003), "F": (0.04, 0.016, 0.0003)}[stab]
    x = np.maximum(np.asarray(x, float), 1e-3)
    sy = ay * x / np.sqrt(1 + 1e-4 * x)
    sz = az * x if stab in "AB" else (az * x / np.sqrt(1 + bz * x) if stab in "CD" else az * x / (1 + bz * x))
    return m_dot / (np.pi * u * sy * sz) * np.exp(-H ** 2 / (2 * sz ** 2))


def distance_to_lfl(m_dot, u=1.5, stab="F", T_air=298.15, r_max=3000.0):
    lfl = LFL_CH4 * 101325 * MW_CH4 / (R_U * T_air)
    x = np.linspace(1, r_max, 60000)
    ok = plume_centerline(m_dot, x, u, stab=stab) >= lfl
    return float(x[ok].max()) if ok.any() else 0.0

# %% [cell: oil_appearance]
OIL_APPEARANCE = pd.DataFrame(
    [("Sheen", 0.04, 0.3), ("Rainbow", 0.3, 5.0), ("Metallic", 5.0, 50.0),
     ("Discontinuous true colour", 50.0, 200.0), ("True colour", 200.0, 200.0)],
    columns=["appearance", "min_um", "max_um"]).set_index("appearance")


def oil_appearance_volume(length_km, width_km, coverage, fractions: dict):
    """
    Bonn Agreement Oil Appearance Code estimator (sheet 'Oil Appearance Volume Estimator').
    1 km2 x 1 um = 1 m3.  coverage = oil-covered share of the rectangle (0-1).  fractions: share of the oiled area by appearance class (sums to 1).
    Returns (min_m3, max_m3, min_bbl, max_bbl).
    """
    oiled_km2 = length_km * width_km * coverage            # coverage as a fraction (Excel cell B22 is formatted as %)
    vmin = sum(oiled_km2 * fractions.get(k, 0.0) * OIL_APPEARANCE.loc[k, "min_um"] for k in OIL_APPEARANCE.index)
    vmax = sum(oiled_km2 * fractions.get(k, 0.0) * OIL_APPEARANCE.loc[k, "max_um"] for k in OIL_APPEARANCE.index)
    return vmin, vmax, vmin / 0.158987, vmax / 0.158987
