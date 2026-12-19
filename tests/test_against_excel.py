"""Uji kecocokan model Python dengan hasil workbook Excel asli (HC_Leak_Calculator_v7.xlsx).

Acuan ("oracle") = workbook asli yang dihitung ulang untuk 160 skenario input
(data/excel_oracle_scenarios.csv), 24 skenario estimator minyak, dan tabel sheet
'Concrete Effect'.   Jalankan:  pytest -q
"""
import math
import pathlib
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import hc_release as hc  # noqa: E402

ORACLE = pd.read_csv(ROOT / "data" / "excel_oracle_scenarios.csv")
NUMERIC = ["gas_rate", "gas_qty_kg", "liq_rate", "liq_bopd", "liq_qty_kg", "liq_qty_bbl",
           "tox_qty", "gas_kg_hr", "liq_kg_hr", "CCF", "T_K"]
TIERS = ["gas_tier", "liq_tier", "tox_tier"]


def case_from_row(r):
    kw = dict(material=r["material"] if pd.notna(r["material"]) else "Gas",
              location=r["location"] if pd.notna(r["location"]) else "Topside")
    for col, arg in (("duration", "duration_min"), ("hole", "hole_mm"), ("pressure", "pressure_psig"),
                     ("temp_F", "temp_F"), ("watercut", "watercut"), ("toxic", "toxic_ppm"),
                     ("concrete_crack", "crack_mm")):
        if pd.notna(r[col]):
            kw[arg] = float(r[col])
    return hc.ReleaseCase(**kw)


def test_saved_case_matches_workbook():
    """Kasus yang tersimpan di file Excel: Gas, Topside, 145 menit, 5 mm, 500 psig, T kosong (=0 F)."""
    r = hc.excel_model(hc.ReleaseCase())
    assert r["T_K"] == pytest.approx(255.372222, rel=1e-6)
    assert r["gas_rate"] == pytest.approx(0.1051170, rel=1e-6)
    assert r["gas_qty_kg"] == pytest.approx(914.518, rel=1e-6)
    assert r["gas_kg_hr"] == pytest.approx(378.42, rel=1e-5)
    assert r["gas_tier"] == "Tier 2"


@pytest.mark.parametrize("idx", range(len(ORACLE)))
def test_scenario_matches_excel(idx):
    row = ORACLE.iloc[idx]
    out = hc.excel_model(case_from_row(row))
    for col in NUMERIC:
        if pd.isna(row[col]):
            continue
        assert out[col] == pytest.approx(float(row[col]), rel=1e-9, abs=1e-12), (idx, col)
    for col in TIERS:
        assert str(out[col]) == str(row[col]), (idx, col)


def test_improved_model_is_consistent():
    """Model terkoreksi mendekati Excel pada tekanan tinggi (efek basis tekanan dan Z saling mengurangi)."""
    c = hc.ReleaseCase(hole_mm=10, pressure_psig=500, temp_F=100)
    e, i = hc.excel_model(c), hc.improved_model(c)
    assert i["gas_rate"] / e["gas_rate"] == pytest.approx(1.0, abs=0.02)


def test_concrete_correction_factor():
    assert hc.concrete_correction_factor(5.0, 2.5) == pytest.approx(math.sqrt(2.0 ** 4 + 1.0))
    assert hc.concrete_correction_factor(0.1, 25) == pytest.approx(1.0, abs=1e-3)


@pytest.mark.parametrize("mode", ["isothermal", "adiabatic"])
def test_blowdown_bounded_by_inventory_and_excel(mode):
    """Massa terlepas <= inventori awal dan <= hasil laju-konstan Excel (laju hanya turun seiring tekanan)."""
    p0 = 500 * hc.PSI + 101325.0
    T0 = (100 - 32) * 5 / 9 + 273.15
    res = hc.blowdown(V_m3=2.0, p0_pa=p0, T0_K=T0, d_hole_m=0.005, t_end_s=145 * 60, mode=mode)
    released = res["mass_released"]
    assert released[-1] <= res["inventory0"] * (1 + 1e-6)
    assert np.all(np.diff(released) >= -1e-9)                      # monoton naik
    const_rate_mass = res["rate"][0] * 145 * 60                    # laju awal x durasi
    assert released[-1] < const_rate_mass


def test_tier_thresholds():
    assert hc.tier_gas(500.0) == "Tier 2" and hc.tier_gas(500.1) == "Tier 1"
    assert hc.tier_gas(50.0) == "Tier 3" and hc.tier_gas(50.1) == "Tier 2"
