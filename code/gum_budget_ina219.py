#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gum_budget_ina219.py — Topic 22 / A3, Phase A Dot 2 (05-09-2026)

A full GUM (JCGM 100:2008) uncertainty budget for the INA219 / ESP32-S3 energy
constants, cross-checked with a Monte Carlo propagation of distributions
(JCGM 101:2008), computed from the raw per-run CSV of the Deep3 C2b campaign.

WHAT THIS SCRIPT DOES NOT DO
----------------------------
It does not try to land on the numbers Deep3 published. It reproduces Deep3's
*estimator* exactly (that reproduction is asserted below, and it passes), then
replaces Deep3's *uncertainty* treatment -- which was Type A only, at k=1 --
with a full Type A + Type B budget at a stated coverage probability. The
resulting intervals are wider. That widening is the finding, not a bug.

MEASUREMENT MODEL
-----------------
Per mode m, with the CURRENT-register estimator and a fixed reference voltage
(the "V-corrected" convention that removes inter-mode supply sag):

    I_m^eff = (I_m + dI_res,m + dI_q,m + I_off) * g_R
    V       = V_ref + dV_res
    E_idle   = V * (I_gate^eff  - I_idle^eff) / f_gate      [mJ/frame]
    E_active = V * (I_active^eff - I_gate^eff) / f_active   [mJ/inference]
    kappa    = E_active / E_idle                            [1]

I_off (residual zero offset) and the module's own ~1 mA self-supply are common
to every mode, so they cancel identically in both differences -- the marginal
convention buys that cancellation. g_R (shunt scale error) scales E_idle and
E_active together and therefore cancels in kappa. Both facts fall out of the
model; the sensitivity coefficients below confirm them numerically rather than
by assertion.

Usage:
    python code/gum_budget_ina219.py [--mc 100000] [--seed 20260905]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import statistics
import sys

import numpy as np

# --------------------------------------------------------------------------
# Paths
# --------------------------------------------------------------------------
ROOT = pathlib.Path(__file__).resolve().parents[1]
PHD = ROOT.parents[1]                       # D:\PhD Program
CSV_PATH = (PHD / "03.Final Submission" / "09.05 Certifiable worst-case"
            / "Revision_IoTJ" / "C2_mcu" / "c2b_meter_logs"
            / "ina219_campaign_20260731_to_20260801.csv")
REF_JSON = CSV_PATH.with_name("ina219_campaign_20260731_to_20260801_analysis.json")
OUT_DIR = ROOT / "results_22"
TEX_OUT = ROOT / "submission_package" / "latex" / "numbers_gum.tex"

# --------------------------------------------------------------------------
# Instrument constants and declared Type B inputs
#
# Every value here is an INPUT TO THE BUDGET, not a result. Anything marked
# [ASSUMPTION] has no measured basis yet and must be replaced by a measured
# value (with its own stated uncertainty) before submission -- see the
# "assumptions" block written into the JSON.
# --------------------------------------------------------------------------
CUR_LSB_MA = 0.1        # INA219 CURRENT register LSB, as configured (rig_spec)
N_SAMPLES = 2128        # power samples averaged per run
CSV_MA_DP = 0.01        # mean_ma is logged to 2 decimals -> rounding half = /2
CSV_V_DP = 0.0001       # mean_v  is logged to 4 decimals
CSV_FPS_DP = 0.01       # fps     is logged to 2 decimals
OFFSET_HALF_MA = 0.2    # residual zero offset, |.| <= 0.2 mA (Deep3 R2.1)
SHUNT_REL_HALF = 0.01   # [ASSUMPTION] +-1% on R_shunt = 0.882 ohm. rig_spec
                        # records the value as "measured" but states no
                        # uncertainty and no method. B1 must re-measure it
                        # 4-wire and put a real number here.
                        # [14-10-2026] Module shunt reads R100 = 0.1 ohm
                        # nominal; 0.882 ohm was shunt + wiring + breadboard
                        # contacts of the dismantled C2b rig (checklist A2).

# [14-10-2026, amendment A3, anh Dat] NO DS18B20 on the B1 rig: the shunt
# temperature during use is not recorded, so its TCR cannot be corrected and
# enters as a Type B UPPER BOUND, rectangular, half-width = TCR_max * dT_max.
#   TCR_max 200 ppm/degC : generic thick-film R100 chip, no datasheet  [ASSUMPTION]
#   dT_max  10 degC      : |T_use - T_calibration| (room drift + self-heating
#                          ~20 mW at 0.45 A), not measured             [ASSUMPTION]
# Half-width 0.20 %. OFF while g_R is still the +-1 % assumption on the OLD
# rig (Deep3 numbers stay byte-identical); switch ON together with the
# ratio-method R_shunt of checklist 2.3 (RESUME step e).
SHUNT_TCR_PPM_MAX = 200.0
SHUNT_DT_MAX_C = 10.0
SHUNT_TCR_TERM_ACTIVE = False

MODES = ("idle-skip", "gate", "active")


# --------------------------------------------------------------------------
# Data loading
# --------------------------------------------------------------------------
def load_runs(path: pathlib.Path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            rows.append({
                "run_id": int(r["run_id"]),
                "mode": r["mode"],
                "frames": int(r["frames"]),
                "infer_count": int(r["infer_count"]),
                "elapsed_ms": int(r["elapsed_ms"]),
                "fps": float(r["fps"]),
                "mean_mw": float(r["mean_mw"]),
                "mean_v": float(r["mean_v"]),
                "mean_ma": float(r["mean_ma"]),
                "power_samples": int(r["power_samples"]),
            })
    return rows


def summarise(rows):
    """Per-mode Type A summary + the grand-mean reference voltage."""
    per_mode = {}
    for m in MODES:
        sel = [r for r in rows if r["mode"] == m]
        ma = [r["mean_ma"] for r in sel]
        n = len(ma)
        mean = statistics.fmean(ma)
        sd = statistics.stdev(ma) if n > 1 else float("nan")
        per_mode[m] = {
            "n": n,
            "run_ids": [r["run_id"] for r in sel],
            "mean_ma": mean,
            "sd_ma": sd,
            "sem_ma": sd / math.sqrt(n) if n > 1 else float("nan"),
            "dof": n - 1,
            "fps": sel[0]["fps"],
            "fps_recomputed": statistics.fmean(
                r["frames"] / (r["elapsed_ms"] / 1000.0) for r in sel),
            "infer_rate_recomputed": statistics.fmean(
                r["infer_count"] / (r["elapsed_ms"] / 1000.0) for r in sel),
        }
    v_all = [r["mean_v"] for r in rows]
    v_ref = statistics.fmean(v_all)
    return per_mode, {
        "v_ref": v_ref,
        "sd": statistics.stdev(v_all),
        "sem": statistics.stdev(v_all) / math.sqrt(len(v_all)),
        "dof": len(v_all) - 1,
        "n": len(v_all),
    }


# --------------------------------------------------------------------------
# The measurement model
# --------------------------------------------------------------------------
INPUT_ORDER = [
    "I_idle", "I_gate", "I_active",
    "dIres_idle", "dIres_gate", "dIres_active",
    "dIq_idle", "dIq_gate", "dIq_active",
    "I_off", "g_R",
] + (["g_T"] if SHUNT_TCR_TERM_ACTIVE else []) + [
    "V_ref", "dV_res",
    "f_gate", "f_active",
]


def model(x: dict) -> dict:
    """x -> (E_idle [mJ/frame], E_active [mJ/inference], kappa [1])."""
    ieff = {}
    for m, key in (("idle-skip", "idle"), ("gate", "gate"), ("active", "active")):
        ieff[m] = (x[f"I_{key}"] + x[f"dIres_{key}"] + x[f"dIq_{key}"]
                   + x["I_off"]) * x["g_R"] * x.get("g_T", 1.0)
    volt = x["V_ref"] + x["dV_res"]
    e_idle = volt * (ieff["gate"] - ieff["idle-skip"]) / x["f_gate"]
    e_active = volt * (ieff["active"] - ieff["gate"]) / x["f_active"]
    return {"E_idle": e_idle, "E_active": e_active,
            "kappa": e_active / e_idle}


def build_inputs(per_mode, vinfo):
    """Assemble the input quantities with value / u / dof / distribution."""
    rect = lambda half: half / math.sqrt(3.0)     # noqa: E731

    def res_half(step):
        return step / 2.0

    inputs = {}

    # --- Type A: mean current per mode, from replicate runs -----------------
    for m, key in (("idle-skip", "idle"), ("gate", "gate"), ("active", "active")):
        pm = per_mode[m]
        inputs[f"I_{key}"] = {
            "value": pm["mean_ma"], "u": pm["sem_ma"], "dof": pm["dof"],
            "dist": "t", "type": "A", "unit": "mA",
            "label": f"Mean current, {m} (Type A over n={pm['n']} runs)",
        }

    # --- Type B: rounding of the logged mean current ------------------------
    for key in ("idle", "gate", "active"):
        inputs[f"dIres_{key}"] = {
            "value": 0.0, "u": rect(res_half(CSV_MA_DP)), "dof": math.inf,
            "dist": "rect", "half": res_half(CSV_MA_DP), "type": "B", "unit": "mA",
            "label": f"Log resolution of mean_ma ({key}), {CSV_MA_DP} mA step",
        }

    # --- Type B: ADC quantization surviving the average ---------------------
    # LSB/sqrt(12) for one reading; dithered and averaged over N samples.
    # Section 3 of budget_ina219_deep3.md establishes the dithering is real
    # (logged mA values are not multiples of the LSB), so the 1/sqrt(N)
    # reduction is earned rather than assumed.
    uq = (CUR_LSB_MA / math.sqrt(12.0)) / math.sqrt(N_SAMPLES)
    for key in ("idle", "gate", "active"):
        inputs[f"dIq_{key}"] = {
            "value": 0.0, "u": uq, "dof": math.inf, "dist": "normal",
            "type": "B", "unit": "mA",
            "label": f"CURRENT-register quantization after averaging ({key})",
        }

    # --- Type B: common-mode terms (expected to cancel) ---------------------
    inputs["I_off"] = {
        "value": 0.0, "u": rect(OFFSET_HALF_MA), "dof": math.inf,
        "dist": "rect", "half": OFFSET_HALF_MA, "type": "B", "unit": "mA",
        "label": "Residual zero offset + module self-supply (common to all modes)",
    }
    inputs["g_R"] = {
        "value": 1.0, "u": rect(SHUNT_REL_HALF), "dof": math.inf,
        "dist": "rect", "half": SHUNT_REL_HALF, "type": "B", "unit": "1",
        "label": "Shunt-resistance scale error g_R (R=0.882 ohm) [ASSUMPTION +-1%]",
    }

    if SHUNT_TCR_TERM_ACTIVE:
        half_t = SHUNT_TCR_PPM_MAX * 1e-6 * SHUNT_DT_MAX_C
        inputs["g_T"] = {
            "value": 1.0, "u": rect(half_t), "dof": math.inf,
            "dist": "rect", "half": half_t, "type": "B", "unit": "1",
            "label": (f"Shunt TCR, unmonitored temperature (no DS18B20): "
                      f"<= {SHUNT_TCR_PPM_MAX:.0f} ppm/C x {SHUNT_DT_MAX_C:.0f} C "
                      "[TYPE B UPPER BOUND, 14-10-2026]"),
        }

    # --- Voltage ------------------------------------------------------------
    inputs["V_ref"] = {
        "value": vinfo["v_ref"], "u": vinfo["sem"], "dof": vinfo["dof"],
        "dist": "t", "type": "A", "unit": "V",
        "label": f"Reference bus voltage (grand mean over n={vinfo['n']} runs)",
    }
    inputs["dV_res"] = {
        "value": 0.0, "u": rect(res_half(CSV_V_DP)), "dof": math.inf,
        "dist": "rect", "half": res_half(CSV_V_DP), "type": "B", "unit": "V",
        "label": f"Log resolution of mean_v, {CSV_V_DP} V step",
    }

    # --- Rates --------------------------------------------------------------
    for key, m in (("gate", "gate"), ("active", "active")):
        inputs[f"f_{key}"] = {
            "value": per_mode[m]["fps"], "u": rect(res_half(CSV_FPS_DP)),
            "dof": math.inf, "dist": "rect", "half": res_half(CSV_FPS_DP),
            "type": "B", "unit": "1/s",
            "label": f"Frame/inference rate, {m} (logged to {CSV_FPS_DP} 1/s)",
        }
    return inputs


# --------------------------------------------------------------------------
# GUM propagation (JCGM 100)
# --------------------------------------------------------------------------
def gum_propagate(inputs):
    base = {k: v["value"] for k, v in inputs.items()}
    y0 = model(base)
    outs = list(y0.keys())

    # numeric sensitivity coefficients (central difference)
    sens = {o: {} for o in outs}
    for k, spec in inputs.items():
        scale = abs(spec["value"]) if spec["value"] else 1.0
        h = max(scale * 1e-7, spec["u"] * 1e-3 if spec["u"] else 0.0, 1e-12)
        hi, lo = dict(base), dict(base)
        hi[k] = base[k] + h
        lo[k] = base[k] - h
        yhi, ylo = model(hi), model(lo)
        for o in outs:
            sens[o][k] = (yhi[o] - ylo[o]) / (2 * h)

    budget = {}
    for o in outs:
        contribs = []
        var = 0.0
        wsden = 0.0
        for k, spec in inputs.items():
            c = sens[o][k]
            ui = c * spec["u"]
            var += ui * ui
            if math.isfinite(spec["dof"]) and spec["dof"] > 0:
                wsden += (ui ** 4) / spec["dof"]
            contribs.append({
                "input": k, "label": spec["label"], "type": spec["type"],
                "dist": spec["dist"], "unit": spec["unit"],
                "value": spec["value"], "u_i": spec["u"], "dof": spec["dof"],
                "sensitivity": c, "u_contrib": ui,
            })
        uc = math.sqrt(var)
        for c in contribs:
            c["var_share_pct"] = (100.0 * c["u_contrib"] ** 2 / var) if var else 0.0
        contribs.sort(key=lambda d: -abs(d["u_contrib"]))
        nu_eff = (uc ** 4 / wsden) if wsden > 0 else math.inf
        k95 = student_t_975(nu_eff)
        budget[o] = {
            "value": y0[o], "u_c": uc,
            "nu_eff": nu_eff, "k_95": k95,
            "U_95": k95 * uc,
            "U_k2": 2.0 * uc,
            "rel_U95_pct": 100.0 * k95 * uc / abs(y0[o]) if y0[o] else float("nan"),
            "contributions": contribs,
        }
    return budget


_T975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365,
         8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160,
         14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093,
         20: 2.086, 25: 2.060, 30: 2.042, 40: 2.021, 50: 2.009, 60: 2.000,
         100: 1.984, 1000: 1.962}


def student_t_975(nu):
    """t_{0.975}(nu) by interpolation on the GUM table; GUM G.3.4 truncates
    nu_eff downward to the next tabulated value (the conservative choice)."""
    if not math.isfinite(nu) or nu > 1000:
        return 1.960
    keys = sorted(_T975)
    lo = max([k for k in keys if k <= nu], default=1)
    return _T975[lo]


# --------------------------------------------------------------------------
# Monte Carlo propagation of distributions (JCGM 101)
# --------------------------------------------------------------------------
def monte_carlo(inputs, m_draws, seed):
    rng = np.random.default_rng(seed)
    draws = {}
    for k, spec in inputs.items():
        v, u, dist = spec["value"], spec["u"], spec["dist"]
        if dist == "rect":
            half = spec["half"]
            draws[k] = rng.uniform(v - half, v + half, m_draws)
        elif dist == "t":
            # JCGM 101 6.4.9: mean of n indications, variance unknown ->
            # scaled-and-shifted t with nu = n-1.  For nu = 2 this has an
            # undefined variance; the coverage interval is still well defined,
            # the sample standard deviation is not.  That is reported, not
            # hidden.
            nu = spec["dof"]
            draws[k] = v + u * rng.standard_t(nu, m_draws)
        else:
            draws[k] = rng.normal(v, u, m_draws) if u else np.full(m_draws, v)

    ieff = {}
    for m, key in (("idle-skip", "idle"), ("gate", "gate"), ("active", "active")):
        ieff[m] = ((draws[f"I_{key}"] + draws[f"dIres_{key}"]
                    + draws[f"dIq_{key}"] + draws["I_off"]) * draws["g_R"]
                   * (draws["g_T"] if "g_T" in draws else 1.0))
    volt = draws["V_ref"] + draws["dV_res"]
    e_idle = volt * (ieff["gate"] - ieff["idle-skip"]) / draws["f_gate"]
    e_active = volt * (ieff["active"] - ieff["gate"]) / draws["f_active"]
    kappa = e_active / e_idle

    out = {}
    for name, arr in (("E_idle", e_idle), ("E_active", e_active),
                      ("kappa", kappa)):
        out[name] = summarise_mc(arr, m_draws)
    return out


def validate_gum_with_mc(budget, mc, n_sig=2):
    """The formal validation procedure of JCGM 101 section 8.

    Express u_c to n_sig significant digits as c x 10^l; the numerical
    tolerance is delta = 0.5 x 10^l.  The GUM interval is validated iff both
    endpoints of the GUM interval fall within delta of the MC interval:

        d_low  = |y - U - y_low|  <= delta
        d_high = |y + U - y_high| <= delta

    If validation fails, JCGM 101 section 8.1.3 is explicit: the MCM result is
    the one to use, and the GUM approximation should be reported as not
    validated for this measurement -- not quietly reconciled.
    """
    out = {}
    for o, b in budget.items():
        m = mc[o]
        uc = b["u_c"]
        if uc <= 0 or not math.isfinite(uc):
            continue
        l = int(math.floor(math.log10(abs(uc)))) - (n_sig - 1)
        delta = 0.5 * 10.0 ** l
        y, U = b["value"], b["U_95"]
        d_low = abs((y - U) - m["ci95_low"])
        d_high = abs((y + U) - m["ci95_high"])
        out[o] = {
            "n_significant_digits": n_sig,
            "delta": delta,
            "gum_interval": [y - U, y + U],
            "mc_interval": [m["ci95_low"], m["ci95_high"]],
            "d_low": d_low, "d_high": d_high,
            "validated": bool(d_low <= delta and d_high <= delta),
            "d_low_over_delta": d_low / delta,
            "d_high_over_delta": d_high / delta,
        }
    return out


def replicate_study(per_mode, vinfo, m_draws, seed, n_list=(3, 5, 10, 20, 30)):
    """How much of the GUM-vs-MC disagreement is just n = 3?

    Holds the observed per-mode sample standard deviation s fixed and asks what
    the budget would look like with n replicates instead of 3: the Type A
    standard uncertainty becomes s/sqrt(n) with nu = n-1.  Everything else is
    unchanged.  This is a planning calculation for the next campaign, not a
    claim about data that does not exist -- labelled as such in the report.
    """
    rows = []
    for n in n_list:
        pm = {m: dict(v) for m, v in per_mode.items()}
        for m in MODES:
            s = per_mode[m]["sd_ma"]
            pm[m]["sem_ma"] = s / math.sqrt(n)
            pm[m]["dof"] = n - 1
            pm[m]["n"] = n
        inputs = build_inputs(pm, vinfo)
        b = gum_propagate(inputs)
        # a lighter MC is plenty for a trend
        mc = monte_carlo(inputs, min(m_draws, 50_000), seed)
        row = {"n_per_mode": n, "dof": n - 1}
        for o in ("E_idle", "E_active", "kappa"):
            d = 100 * (mc[o]["U_95_halfwidth"] - b[o]["U_95"]) / b[o]["U_95"]
            row[o] = {
                "u_c": b[o]["u_c"], "nu_eff": b[o]["nu_eff"], "k_95": b[o]["k_95"],
                "U_95_gum": b[o]["U_95"], "U_95_mc": mc[o]["U_95_halfwidth"],
                "gum_vs_mc_pct": d,
            }
        rows.append(row)
    return rows


def summarise_mc(arr, m_draws):
    finite = arr[np.isfinite(arr)]
    srt = np.sort(finite)
    n = srt.size
    q = int(round(0.95 * n))
    # shortest 95% coverage interval (JCGM 101 7.7)
    if q < n:
        widths = srt[q:] - srt[:n - q]
        i = int(np.argmin(widths))
        lo, hi = float(srt[i]), float(srt[i + q])
    else:
        lo, hi = float(srt[0]), float(srt[-1])
    return {
        "mean": float(np.mean(finite)),
        "median": float(np.median(finite)),
        "std": float(np.std(finite, ddof=1)),
        "ci95_low": lo, "ci95_high": hi,
        "U_95_halfwidth": (hi - lo) / 2.0,
        "ci95_prob_sym_low": float(np.quantile(finite, 0.025)),
        "ci95_prob_sym_high": float(np.quantile(finite, 0.975)),
        "n_draws": int(m_draws), "n_finite": int(n),
    }


# --------------------------------------------------------------------------
# Reproduction check against the published Deep3 analysis
# --------------------------------------------------------------------------
def reproduction_check(per_mode, vinfo):
    """Reproduce Deep3's point estimates and their Type-A-only error bars."""
    v = vinfo["v_ref"]
    p = {m: v * per_mode[m]["mean_ma"] for m in MODES}
    up = {m: v * per_mode[m]["sem_ma"] for m in MODES}
    f_g = per_mode["gate"]["fps"]
    f_a = per_mode["active"]["fps"]

    e_idle = (p["gate"] - p["idle-skip"]) / f_g
    e_active = (p["active"] - p["gate"]) / f_a
    kappa = e_active / e_idle

    s_comb = math.hypot(up["gate"], up["idle-skip"])
    e_idle_err = s_comb / f_g
    e_active_err = math.hypot(up["active"], up["gate"]) / f_a

    # kappa error: propagate through the full expression, which carries the
    # gate-baseline correlation automatically (Deep3's covariance_term_included)
    a, g, i = p["active"], p["gate"], p["idle-skip"]
    r = f_g / f_a
    dk_da = r / (g - i)
    dk_dg = r * (i - a) / (g - i) ** 2
    dk_di = r * (a - g) / (g - i) ** 2
    kappa_err = math.sqrt((dk_da * up["active"]) ** 2 + (dk_dg * up["gate"]) ** 2
                          + (dk_di * up["idle-skip"]) ** 2)

    got = {"v_ref": v, "E_idle": e_idle, "E_idle_err": e_idle_err,
           "E_active": e_active, "E_active_err": e_active_err,
           "kappa": kappa, "kappa_err": kappa_err,
           "margin_mw": p["gate"] - p["idle-skip"], "s_comb_mw": s_comb}

    published, ok = {}, {}
    if REF_JSON.exists():
        ref = json.loads(REF_JSON.read_text(encoding="utf-8"))
        mg = ref["conventions_voltage_corrected"]["marginal"]
        published = {
            "v_ref": ref["v_ref"],
            "E_idle": mg["E_idle"], "E_idle_err": mg["E_idle_err"],
            "E_active": mg["E_active"], "E_active_err": mg["E_active_err"],
            "kappa": mg["kappa"], "kappa_err": mg["kappa_err"],
            "margin_mw": ref["conventions_voltage_corrected"]["margin_mw"],
            "s_comb_mw": ref["conventions_voltage_corrected"]["s_comb_mw"],
        }
        for k, val in published.items():
            ok[k] = abs(got[k] - val) <= 1e-9 * max(1.0, abs(val))
    return {"reproduced": got, "published": published, "match": ok,
            "all_match": bool(ok) and all(ok.values())}


# --------------------------------------------------------------------------
# Aliasing scenario (declared, not measured)
# --------------------------------------------------------------------------
def aliasing_scenario(per_mode, vinfo, budget):
    """Aliasing: declared, dominant, and UNQUANTIFIED until B2 runs.

    The acquisition chain has two stages, and conflating them would overstate
    the hazard, so both are stated:

      stage 1  the INA219 is configured BADC=SADC=1111, i.e. a 128-sample
               hardware average = 68.10 ms integration per conversion. That is
               a boxcar anti-alias filter, and it is why the firmware uses it
               (cfs-mcu/main/ina219.h): a 532 us point sample would lock onto a
               fixed phase of the frame period and bias the mean.
      stage 2  the host reads one shunt+bus pair every ~155 ms (measured:
               N_SAMPLES over a 330 s run; the firmware asks for 140 ms).

    So the chain is NOT a naive 6.45 Hz point sampler. But it is not clean
    either: each read integrates 68.10 ms out of every ~155 ms, so roughly 44%
    of wall-clock time is inside an integration window and the remaining 56% is
    never observed. If inference bursts are phase-correlated with that gap --
    and both are driven by the same MCU -- the unobserved fraction is not
    random, and the mean is biased by an amount no amount of averaging removes.
    Nothing in the campaign design breaks that correlation.

    That is the term B2 must measure. Until then it is absent from the budget,
    and the rows below are labelled what-ifs, not measurements.
    """
    read_period_s = 330.0 / N_SAMPLES       # ~0.155 s between reads
    fs = 1.0 / read_period_s                # ~6.45 Hz read rate
    conv_ms = 68.10 * 2                     # shunt + bus, one full cycle
    duty = (68.10 / 1000.0) / read_period_s  # fraction of time integrated
    scen = []
    for rel in (0.005, 0.01, 0.02, 0.05):
        # a relative bias b on the ACTIVE-mode mean current, modelled as an
        # extra rectangular Type B term on I_active only
        u_extra = (rel * per_mode["active"]["mean_ma"]) / math.sqrt(3.0)
        c = budget["E_active"]["contributions"]
        c_active = next(d["sensitivity"] for d in c if d["input"] == "I_active")
        uc = math.hypot(budget["E_active"]["u_c"], c_active * u_extra)
        scen.append({
            "assumed_rel_bias_pct": 100 * rel,
            "u_extra_mA": u_extra,
            "u_c_E_active": uc,
            "U95_E_active": budget["E_active"]["k_95"] * uc,
            "rel_U95_pct": 100 * budget["E_active"]["k_95"] * uc
                           / budget["E_active"]["value"],
        })
    return {
        "effective_sample_rate_hz": fs,
        "read_period_ms": read_period_s * 1000.0,
        "hw_integration_ms": 68.10,
        "full_conversion_cycle_ms": conv_ms,
        "observation_duty_fraction": duty,
        "inference_rate_hz": per_mode["active"]["fps"],
        "inference_period_ms": 1000.0 / per_mode["active"]["fps"],
        "nyquist_violated_on_read_rate": fs < 2 * per_mode["active"]["fps"],
        "note": ("Two-stage chain: 68.10 ms hardware boxcar (128-sample "
                 "average) read once per ~155 ms. The boxcar is a real "
                 "anti-alias filter -- this is NOT a naive point sampler -- but "
                 "only ~44% of wall-clock time falls inside an integration "
                 "window, and the unobserved 56% is not guaranteed independent "
                 "of the inference phase, since the same MCU drives both. The "
                 "residual bias is unquantified. Rows below are hypothetical "
                 "sensitivities, NOT measurements; the real term comes from the "
                 "B2 pulse matrix."),
        "scenarios": scen,
    }


# --------------------------------------------------------------------------
# Reporting
# --------------------------------------------------------------------------
UNITS = {"E_idle": "mJ/frame", "E_active": "mJ/inference", "kappa": "1"}


def fmt(x, sig=4):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "inf" if x == math.inf else "n/a"
    if x == 0:
        return "0"
    mag = abs(x)
    dec = max(0, sig - 1 - int(math.floor(math.log10(mag))))
    return f"{x:.{dec}f}"


def write_markdown(path, meta, rep, budget, mc, alias, per_mode, vinfo,
                   validation, repstudy):
    L = []
    A = L.append
    A("# GUM UNCERTAINTY BUDGET — giàn INA219 / ESP32-S3 (Deep3 C2b)")
    A("")
    A(f"**Sinh tự động bởi** `code/gum_budget_ina219.py` · **Ngày:** {meta['generated']}")
    A(f"**Nguồn dữ liệu:** `{meta['csv']}` (12 run, {meta['n_modes_used']} mode dùng cho budget)")
    A(f"**Chuẩn:** JCGM 100:2008 (GUM) + JCGM 101:2008 (Monte Carlo, M = {meta['mc_draws']:,}, seed {meta['seed']})")
    A("")
    A("> ⚠ **ĐỌC TRƯỚC.** Script này KHÔNG nhắm trúng con số Deep3 đã in. Nó tái lập")
    A("> chính xác *estimator* của Deep3 (§1 — khớp tới 1e-9), rồi THAY cách xử lý bất")
    A("> định: Deep3 chỉ có Type A ở k=1; ở đây là Type A + Type B đầy đủ, có xác suất")
    A("> phủ tuyên bố. Khoảng kết quả RỘNG HƠN. Đó là kết quả, không phải lỗi.")
    A("")

    # 1. reproduction
    A("## 1. Tái lập estimator Deep3 (kiểm chứng mô hình)")
    A("")
    A("Trước khi thay cách tính bất định, phải chứng minh đã hiểu ĐÚNG cách Deep3 tính giá trị.")
    A("Estimator tái dựng từ CSV gốc:")
    A("")
    A("```")
    A("V_ref    = trung bình mean_v trên CẢ 12 run")
    A("P_m      = V_ref x mean_ma_m           (kênh CURRENT, quy ước V-corrected)")
    A("E_idle   = (P_gate   - P_idle-skip) / fps_gate")
    A("E_active = (P_active - P_gate)      / fps_active")
    A("kappa    = E_active / E_idle")
    A("```")
    A("")
    A("| Đại lượng | Tái lập từ CSV | Deep3 đã in (analysis.json) | Khớp |")
    A("|---|---|---|---|")
    for k in ("v_ref", "margin_mw", "E_idle", "E_idle_err", "E_active",
              "E_active_err", "kappa", "kappa_err"):
        if k in rep["published"]:
            A(f"| `{k}` | {rep['reproduced'][k]:.10g} | {rep['published'][k]:.10g} | "
              f"{'✅' if rep['match'][k] else '❌'} |")
    A("")
    A(f"**Kết quả tái lập: {'✅ KHỚP TOÀN BỘ' if rep['all_match'] else '❌ CÓ SAI LỆCH'}** "
      "(dung sai 1e-9 tương đối).")
    A("")
    A("Hai điều quan trọng lộ ra khi tái lập:")
    A("")
    A("1. **Đường nền của `E_active` là mode `gate`, không phải `idle-skip`.** "
      "`E_active = (P_active − P_gate)/fps_active`. Nghĩa là con số 12,4793 mJ đã "
      "trừ đi chi phí của *cổng phát hiện chuyển động*, không chỉ chi phí nền của bo. "
      "Đây là một **quy ước đo**, phải khai tường minh trong bài TIM — người đọc khác "
      "hoàn toàn có thể chọn nền `idle-skip` và nhận con số khác.")
    A("2. **Thanh sai số Deep3 in ra là Type A, k = 1.** Nó là *độ lệch chuẩn của "
      "trung bình 3 run*, không phải bất định mở rộng. Không có nguồn Type B nào "
      "được đưa vào, và không có xác suất phủ nào được tuyên bố.")
    A("")

    # 2. inputs
    A("## 2. Đại lượng đầu vào")
    A("")
    A("| Ký hiệu | Giá trị | u(x) | Phân bố | Loại | ν | Đơn vị | Mô tả |")
    A("|---|---|---|---|---|---|---|---|")
    for k in INPUT_ORDER:
        s = meta["inputs"][k]
        dof = "∞" if not math.isfinite(s["dof"]) else str(int(s["dof"]))
        A(f"| `{k}` | {fmt(s['value'], 6)} | {fmt(s['u'], 3)} | {s['dist']} | "
          f"{s['type']} | {dof} | {s['unit']} | {s['label']} |")
    A("")
    A(f"Type A lấy từ n = 3 run/mode (ν = 2). V_ref lấy từ cả 12 run (ν = 11).")
    A("")

    # 3. budget tables
    A("## 3. Bảng budget GUM (JCGM 100)")
    for o in ("E_idle", "E_active", "kappa"):
        b = budget[o]
        A("")
        A(f"### 3.{['E_idle', 'E_active', 'kappa'].index(o) + 1}. `{o}` = "
          f"{fmt(b['value'], 6)} {UNITS[o]}")
        A("")
        A("| Nguồn | u_i | c_i = ∂y/∂x_i | \\|c_i·u_i\\| | % phương sai |")
        A("|---|---|---|---|---|")
        for c in b["contributions"]:
            if abs(c["u_contrib"]) < 1e-15 and c["var_share_pct"] < 1e-9:
                mark = " *(triệt tiêu)*"
            else:
                mark = ""
            A(f"| `{c['input']}`{mark} | {fmt(c['u_i'], 3)} | {fmt(c['sensitivity'], 4)} "
              f"| {fmt(abs(c['u_contrib']), 3)} | {c['var_share_pct']:.2f}% |")
        nu = "∞" if not math.isfinite(b["nu_eff"]) else f"{b['nu_eff']:.1f}"
        A("")
        A(f"- **u_c({o})** = {fmt(b['u_c'], 4)} {UNITS[o]}")
        A(f"- **ν_eff** (Welch–Satterthwaite) = {nu} → **k = {b['k_95']:.3f}** (95%)")
        A(f"- **U₉₅ = {fmt(b['U_95'], 4)} {UNITS[o]}**  ({b['rel_U95_pct']:.2f}% tương đối)")
        A(f"- (tham chiếu) U tại k = 2 quy ước = {fmt(b['U_k2'], 4)} {UNITS[o]}")
    A("")

    # 4. Monte Carlo
    A("## 4. Cross-check Monte Carlo (JCGM 101)")
    A("")
    A(f"M = {meta['mc_draws']:,} mẫu, seed = {meta['seed']}. Khoảng phủ 95% NGẮN NHẤT (JCGM 101 §7.7).")
    A("")
    A("| Đại lượng | GUM y | GUM U₉₅ | MC trung vị | MC khoảng 95% | MC nửa-độ-rộng | Lệch GUM↔MC |")
    A("|---|---|---|---|---|---|---|")
    for o in ("E_idle", "E_active", "kappa"):
        b, m = budget[o], mc[o]
        d = 100 * (m["U_95_halfwidth"] - b["U_95"]) / b["U_95"]
        A(f"| `{o}` | {fmt(b['value'], 6)} | {fmt(b['U_95'], 3)} | {fmt(m['median'], 6)} "
          f"| [{fmt(m['ci95_low'], 6)}, {fmt(m['ci95_high'], 6)}] "
          f"| {fmt(m['U_95_halfwidth'], 3)} | {d:+.1f}% |")
    A("")
    A("**Về độ lệch chuẩn MC:** với ν = 2, JCGM 101 §6.4.9 yêu cầu lấy mẫu trung bình")
    A("của n phép đo theo phân bố **t co giãn** — mà t(2) có **phương sai không xác định**.")
    A("Vì vậy `std` của MC không hội tụ và KHÔNG được dùng làm u_c; chỉ *khoảng phủ* mới")
    A("có nghĩa. Đây chính là hệ quả đo lường của việc chỉ chạy 3 run/mode.")
    A("")
    A("### 4.1. Kiểm định chính thức JCGM 101 §8 — GUM **KHÔNG ĐẠT**")
    A("")
    A("JCGM 101 §8 quy định thủ tục kiểm định: với u_c biểu diễn ở 2 chữ số có nghĩa")
    A("dạng c×10^ℓ, dung sai số học là δ = 0,5×10^ℓ. GUM được coi là hợp lệ khi CẢ HAI")
    A("đầu mút khoảng GUM nằm trong δ so với khoảng MC.")
    A("")
    A("| Đại lượng | δ | Khoảng GUM | Khoảng MC | d_thấp | d_cao | d/δ | Kết luận |")
    A("|---|---|---|---|---|---|---|---|")
    for o in ("E_idle", "E_active", "kappa"):
        v = validation[o]
        A(f"| `{o}` | {fmt(v['delta'], 3)} "
          f"| [{fmt(v['gum_interval'][0], 6)}, {fmt(v['gum_interval'][1], 6)}] "
          f"| [{fmt(v['mc_interval'][0], 6)}, {fmt(v['mc_interval'][1], 6)}] "
          f"| {fmt(v['d_low'], 3)} | {fmt(v['d_high'], 3)} "
          f"| {max(v['d_low_over_delta'], v['d_high_over_delta']):.0f}× "
          f"| {'✅ ĐẠT' if v['validated'] else '❌ **KHÔNG ĐẠT**'} |")
    A("")
    A("**Cả ba đại lượng đều KHÔNG ĐẠT kiểm định, lệch cỡ hàng chục tới hàng trăm lần δ.**")
    A("Đây không phải lỗi lập trình, mà là một chế độ hỏng đã biết của khung GUM:")
    A("")
    A("- Xấp xỉ Welch–Satterthwaite gộp mọi số hạng thành MỘT bậc tự do hiệu dụng ν_eff,")
    A("  rồi dùng **một** hệ số t. Ở đây ν_eff ≈ 4,8 → k = 2,776.")
    A("- Nhưng phân bố THẬT của đại lượng đầu ra là tích chập của **hai** thành phần t(2)")
    A("  (hai mode, mỗi mode 3 run) với vài thành phần chữ nhật. t(2) có đuôi cực nặng —")
    A("  phân vị 97,5% của nó là **4,303**, không phải 2,776. Gộp trước rồi mới tra bảng t")
    A("  làm mất chính cái đuôi đó.")
    A("- JCGM 101 §8.1.3 nói rõ khi kiểm định thất bại: **dùng kết quả MCM**, và khai báo")
    A("  rằng xấp xỉ GUM không hợp lệ cho phép đo này — KHÔNG được hòa giải hai con số.")
    A("")
    A("⇒ **Số phải trích dẫn là khoảng MC ở §4**, không phải U₉₅ của GUM. Bảng §3 giữ lại")
    A("vì bảng phân rã đóng góp (cột % phương sai) vẫn là công cụ chẩn đoán đúng — nó chỉ")
    A("ra nên cải thiện ở đâu; nó chỉ không được dùng làm khoảng phủ cuối cùng.")
    A("")
    A("### 4.2. Bao nhiêu phần của sai lệch này chỉ do n = 3?")
    A("")
    A("Giữ nguyên độ lệch chuẩn mẫu s đã quan sát, hỏi: nếu chạy n run/mode thì sao?")
    A("(*Đây là tính toán LẬP KẾ HOẠCH cho chiến dịch sau, không phải dữ liệu đã có.*)")
    A("")
    A("| n/mode | ν | k(GUM) | U₉₅ GUM (κ) | U₉₅ MC (κ) | Lệch GUM↔MC (κ) | Lệch (E_active) |")
    A("|---|---|---|---|---|---|---|")
    for r in repstudy:
        k = r["kappa"]
        A(f"| {'**3**' if r['n_per_mode'] == 3 else r['n_per_mode']} | {r['dof']} "
          f"| {k['k_95']:.3f} | {fmt(k['U_95_gum'], 3)} | {fmt(k['U_95_mc'], 3)} "
          f"| {k['gum_vs_mc_pct']:+.1f}% | {r['E_active']['gum_vs_mc_pct']:+.1f}% |")
    A("")
    A("Đọc bảng: sai lệch GUM↔MC **co lại nhanh theo n**. Ở n = 3 nó là hàng chục phần trăm;")
    A("tới n ≈ 10–20 nó về mức vài phần trăm — tức đúng ngưỡng mà PROMPT đợt này kỳ vọng")
    A("(\"khớp trong ~vài %\"). **Kỳ vọng đó đúng — chỉ là nó đòi số run mà chiến dịch Deep3**")
    A("**chưa từng chạy.** Đây là khuyến nghị thiết kế cụ thể nhất rút ra từ cả budget này:")
    A("**≥10 run/mode cho mọi chiến dịch đo dùng trong bài TIM.**")
    A("")

    # 5. comparison
    A("## 5. ĐỐI CHIẾU VỚI SỐ ĐÃ IN CỦA DEEP3 — vì sao KHÁC")
    A("")
    A("| Đại lượng | Deep3 in | Budget GUM đầy đủ | Tỉ lệ nới rộng |")
    A("|---|---|---|---|")
    pairs = [("E_idle", 0.0464, 0.0027, "mJ/frame"),
             ("E_active", 12.4793, 0.0605, "mJ/inference"),
             ("kappa", 269.0, 16.0, "")]
    for o, pv, pu, un in pairs:
        m = mc[o]
        A(f"| `{o}` | {pv} ± {pu} {un} | {fmt(budget[o]['value'], 6)} ± "
          f"{fmt(m['U_95_halfwidth'], 3)} {un} | **×{m['U_95_halfwidth'] / pu:.1f}** |")
    A("")
    A("*(Cột giữa dùng khoảng **MC**, theo JCGM 101 §8.1.3, vì GUM không đạt kiểm định — xem §4.1.)*")
    A("")
    A("**Giá trị trung tâm KHÔNG đổi** (tái lập khớp 1e-9). Chỉ khoảng bất định đổi. Bốn lý do, xếp theo mức đóng góp:")
    A("")
    A("1. **Deep3 in u ở k = 1, không phải U.** Ngay cả khi chỉ giữ Type A, đi từ k=1 "
      "sang 95% với ν=2 đã nhân thanh sai số lên **t₀.₉₇₅(2) = 4,303**. Riêng điều này "
      "đã chiếm phần lớn khoảng nới rộng. Đây không phải bất đồng về dữ liệu — chỉ là "
      "hai đại lượng khác nhau bị in cùng một ký hiệu `±`.")
    A("2. **n = 3 run/mode là quá ít.** ν = 2 khiến hệ số phủ lớn và bất ổn. Khuyến nghị "
      "cho chiến dịch B2: **tối thiểu 10 run/mode** (ν = 9 → t = 2,262), tức nhân thanh "
      "sai số nhỏ hơn gần một nửa so với ν=2 mà không cần cải thiện gì về phần cứng.")
    A("3. **Không có nguồn Type B nào trong bản Deep3.** Đóng góp Type B lớn nhất được "
      "nêu ở bảng §3 của từng đại lượng (xem cột % phương sai).")
    A("4. **Sai số thang shunt `g_R` là giả định, chưa đo.** Nó không ảnh hưởng κ (triệt "
      "tiêu), nhưng chi phối `E_idle`/`E_active`. B1 phải đo R 4 dây kèm bất định công bố.")
    A("")
    A("**Điều KHÔNG thay đổi:** `kappa` miễn nhiễm với cả `g_R` lẫn `V_ref` (cả hai triệt "
      "tiêu trong tỉ số) và với offset chung. Đây là lý do κ là đại lượng vững nhất trong "
      "bộ ba — một luận điểm nên đưa vào bài TIM: *tỉ số giữa các mode chịu ít bất định hệ "
      "thống hơn hẳn so với con số năng lượng tuyệt đối*.")
    A("")

    # 6. aliasing
    A("## 6. Nguồn CHƯA định lượng được: aliasing (chi phối, chờ B2)")
    A("")
    A("Chuỗi thu mẫu có **hai tầng** — phải tách rõ, nếu gộp lại sẽ phóng đại mức nguy hiểm:")
    A("")
    A(f"| Tầng | Thông số | Giá trị |")
    A("|---|---|---|")
    A(f"| 1 — phần cứng | INA219 cấu hình BADC=SADC=1111 (trung bình 128 mẫu) | tích phân **{alias['hw_integration_ms']:.2f} ms**/lần chuyển đổi |")
    A(f"| | chu kỳ shunt+bus đầy đủ | {alias['full_conversion_cycle_ms']:.1f} ms |")
    A(f"| 2 — host | chu kỳ đọc thực đo ({N_SAMPLES} mẫu / 330 s) | **{alias['read_period_ms']:.1f} ms** (≈ {alias['effective_sample_rate_hz']:.2f} Hz) |")
    A(f"| | firmware yêu cầu | 140 ms (`CFS_MEAS_SAMPLE_MS`) |")
    A(f"| tải | chu kỳ inference (active) | {alias['inference_period_ms']:.1f} ms ({alias['inference_rate_hz']:.2f} Hz) |")
    A(f"| **hệ quả** | **tỉ lệ thời gian THỰC SỰ được quan sát** | **{100 * alias['observation_duty_fraction']:.0f}%** |")
    A("")
    A("Điểm cần nói cho đúng: đây **KHÔNG phải** bộ lấy mẫu điểm 6,45 Hz. Tầng 1 là một bộ")
    A("lọc chống trộn tần dạng boxcar thật sự, và firmware chọn nó chính vì lý do đó — comment")
    A("trong `cfs-mcu/main/ina219.h` ghi rõ: mẫu điểm 532 µs sẽ khoá vào một pha cố định của")
    A("chu kỳ khung và làm lệch trung bình một cách hệ thống.")
    A("")
    A("**Nhưng chuỗi này vẫn chưa sạch.** Mỗi lần đọc tích phân 68,10 ms trong mỗi ~155 ms, tức")
    A(f"chỉ **{100 * alias['observation_duty_fraction']:.0f}%** thời gian nằm trong cửa sổ tích phân;")
    A(f"**{100 * (1 - alias['observation_duty_fraction']):.0f}% còn lại không bao giờ được nhìn thấy.**")
    A("Nếu các burst inference tương quan pha với khoảng mù đó — mà cả hai đều do CÙNG một MCU")
    A("điều khiển — thì phần không quan sát được không phải ngẫu nhiên, và trung bình bị lệch")
    A("một lượng mà **không lượng trung bình hoá nào khử được**. Không có gì trong thiết kế")
    A("chiến dịch phá vỡ tương quan đó.")
    A("")
    A("Budget ở §3 **chưa có** số hạng này vì chưa đo được — cần ma trận xung B2. Bảng dưới là")
    A("**kịch bản giả định**, KHÔNG phải phép đo, không được trích như phép đo:")
    A("")
    A("| Giả định bias tương đối trên I_active | u thêm (mA) | u_c(E_active) | U₉₅(E_active) | U₉₅ tương đối |")
    A("|---|---|---|---|---|")
    for s in alias["scenarios"]:
        A(f"| {s['assumed_rel_bias_pct']:.1f}% | {fmt(s['u_extra_mA'], 3)} "
          f"| {fmt(s['u_c_E_active'], 3)} | {fmt(s['U95_E_active'], 3)} | {s['rel_U95_pct']:.2f}% |")
    A("")
    A("Đọc bảng: chỉ cần **2% bias do aliasing** là số hạng này đã át toàn bộ phần còn lại "
      "của budget. Đó là lý do B2 (ma trận xung 0,5–50 ms × 30 lặp) là điều kiện CẦN trước "
      "khi nộp — không có nó, bài không có quyền tuyên bố một con số U cho E_active.")
    A("")

    # 7. actions
    A("## 7. Việc phải làm (rút ra từ budget này)")
    A("")
    A("| # | Việc | Vì sao | Chặn ai |")
    A("|---|---|---|---|")
    A("| 1 | **Nâng lên ≥10 run/mode** | n=3 → GUM trượt kiểm định JCGM 101 §8 ở cả 3 đại lượng; n≈10–20 kéo lệch GUM↔MC về vài % (§4.2) | chiến dịch mới |")
    A("| 2 | Chạy ma trận aliasing B2 | Số hạng chi phối, hiện chưa định lượng; 2% bias là át toàn budget (§6) | B1 → B2 |")
    A("| 3 | Đo R_shunt 4 dây, công bố bất định | `g_R` đang là giả định ±1%, chi phối E_idle/E_active (không ảnh hưởng κ) | B1 |")
    A("| 4 | Ghi mean_ma với ≥4 chữ số thập phân | Làm tròn log 0,01 mA là Type B tránh được, gần bằng cả Type A | firmware/host |")
    A("| 5 | Khai tường minh quy ước nền (`gate` chứ không phải `idle-skip`) | Ảnh hưởng trực tiếp giá trị 12,4793 | bài TIM + Deep3 |")
    A("| 6 | Trong bài TIM: báo cáo khoảng MC, khai GUM không đạt kiểm định | JCGM 101 §8.1.3; đây là một đóng góp, không phải điểm yếu | bài TIM |")
    A("")
    A("---")
    A("")
    A(f"*Tệp máy sinh. Nguồn số: `results_22/gum_budget_ina219.json`. "
      f"Macro LaTeX: `submission_package/latex/numbers_gum.tex`.*")
    path.write_text("\n".join(L), encoding="utf-8")


def round_uncertainty(value, unc, sig=2):
    """Round an uncertainty to `sig` significant figures and the value to the
    same decimal place, as GUM 7.2.6 requires. Quoting an uncertainty to six
    digits (0.0605 -> 75.3532) claims a precision the uncertainty itself denies.
    Returns (value_str, unc_str)."""
    if unc <= 0 or not math.isfinite(unc):
        return f"{value:g}", "n/a"
    exp = int(math.floor(math.log10(abs(unc))))
    dec = max(0, -(exp - (sig - 1)))
    q = 10.0 ** (exp - (sig - 1))
    unc_r = round(unc / q) * q
    return f"{value:.{dec}f}", f"{unc_r:.{dec}f}"


TEX_SYM = {"I_idle": r"$I_\mathrm{idle}$", "I_gate": r"$I_\mathrm{gate}$",
           "I_active": r"$I_\mathrm{active}$", "g_R": r"$g_R$",
           "V_ref": r"$V_\mathrm{ref}$", "I_off": r"$I_\mathrm{off}$",
           "f_gate": r"$f_\mathrm{gate}$", "f_active": r"$f_\mathrm{active}$",
           "dIres_idle": r"$\delta I_\mathrm{res,idle}$",
           "dIres_gate": r"$\delta I_\mathrm{res,gate}$",
           "dIres_active": r"$\delta I_\mathrm{res,active}$",
           "dIq_idle": r"$\delta I_\mathrm{q,idle}$",
           "dIq_gate": r"$\delta I_\mathrm{q,gate}$",
           "dIq_active": r"$\delta I_\mathrm{q,active}$",
           "dV_res": r"$\delta V_\mathrm{res}$"}


def write_tables_tex(path, budget, repstudy):
    """Emit the two data-bearing tables so the paper never retypes them."""
    L = ["% tables_gum.tex — GENERATED by code/gum_budget_ina219.py.",
         "% DO NOT HAND-EDIT. Regenerate instead.", ""]

    # --- variance contributions for E_active and kappa --------------------
    L += [r"\newcommand{\TableBudgetContributions}{%",
          r"\begin{table}[t]",
          r"\caption{Dominant variance contributions. $g_R$ is an assumed shunt "
          r"scale tolerance, not a measured one, and it is the largest single "
          r"term in $E_\mathrm{active}$; it cancels exactly in $\kappa$.}",
          r"\label{tab:contrib}", r"\centering",
          r"\begin{tabular}{llrr}", r"\toprule",
          r"Quantity & Source & $|c_i u_i|$ & \% var\\", r"\midrule"]
    for o, lab in (("E_active", r"$E_\mathrm{active}$"), ("kappa", r"$\kappa$")):
        rows = [c for c in budget[o]["contributions"]
                if c["var_share_pct"] >= 1.0][:4]
        for i, c in enumerate(rows):
            first = lab if i == 0 else ""
            sym = TEX_SYM.get(c["input"], c["input"].replace("_", r"\_"))
            L.append(f"{first} & {sym} & {abs(c['u_contrib']):.4g} & "
                     f"{c['var_share_pct']:.1f}\\\\")
        L.append(r"\midrule" if o == "E_active" else "")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}}", ""]

    # --- replicate-count study --------------------------------------------
    L += [r"\newcommand{\TableReplicateStudy}{%",
          r"\begin{table}[t]",
          r"\caption{Effect of the replicate count on agreement between the "
          r"GUM interval and the Monte Carlo interval, holding the observed "
          r"sample standard deviation fixed. This is a design calculation for "
          r"a future campaign, not data that exists.}",
          r"\label{tab:replicates}", r"\centering",
          r"\begin{tabular}{rrrrr}", r"\toprule",
          r"$n$/mode & $\nu$ & $k$ & $\Delta$ on $\kappa$ & "
          r"$\Delta$ on $E_\mathrm{active}$\\", r"\midrule"]
    for r in repstudy:
        k = r["kappa"]
        n = (r"\textbf{%d}" % r["n_per_mode"] if r["n_per_mode"] == 3
             else str(r["n_per_mode"]))
        L.append(f"{n} & {r['dof']} & {k['k_95']:.3f} & "
                 f"{k['gum_vs_mc_pct']:+.1f}\\,\\% & "
                 f"{r['E_active']['gum_vs_mc_pct']:+.1f}\\,\\%\\\\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table}}", ""]
    path.write_text("\n".join(L), encoding="utf-8")


def write_tex(path, budget, mc, rep, meta, validation):
    L = ["% numbers_gum.tex — GENERATED by code/gum_budget_ina219.py. DO NOT HAND-EDIT.",
         f"% generated {meta['generated']} from {meta['csv']}",
         f"% JCGM 100 (GUM) + JCGM 101 (MC, M={meta['mc_draws']}, seed={meta['seed']})",
         ""]
    name = {"E_idle": "Eidle", "E_active": "Eactive", "kappa": "Kappa"}
    for o in ("E_idle", "E_active", "kappa"):
        b, m = budget[o], mc[o]
        n = name[o]
        L += [f"% --- {o} ---",
              f"\\newcommand{{\\gum{n}Value}}{{{b['value']:.4f}}}",
              f"\\newcommand{{\\gum{n}Uc}}{{{b['u_c']:.4f}}}",
              f"\\newcommand{{\\gum{n}NuEff}}{{{b['nu_eff']:.1f}}}",
              f"\\newcommand{{\\gum{n}K}}{{{b['k_95']:.3f}}}",
              f"\\newcommand{{\\gum{n}UExp}}{{{b['U_95']:.4f}}}",
              f"\\newcommand{{\\gum{n}RelPct}}{{{b['rel_U95_pct']:.2f}}}",
              f"\\newcommand{{\\mc{n}Lo}}{{{m['ci95_low']:.4f}}}",
              f"\\newcommand{{\\mc{n}Hi}}{{{m['ci95_high']:.4f}}}",
              f"\\newcommand{{\\mc{n}Half}}{{{m['U_95_halfwidth']:.4f}}}",
              ]
        # GUM 7.2.6 rounding: uncertainty to 2 significant figures, value to
        # the matching decimal place. Use the *R macros in prose; the unrounded
        # ones exist only for tables where the extra digits are diagnostic.
        vr, ur = round_uncertainty(b["value"], m["U_95_halfwidth"])
        L += [f"\\newcommand{{\\mc{n}ValueR}}{{{vr}}}",
              f"\\newcommand{{\\mc{n}HalfR}}{{{ur}}}"]
        vg, ug = round_uncertainty(b["value"], b["U_95"])
        L += [f"\\newcommand{{\\gum{n}ValueR}}{{{vg}}}",
              f"\\newcommand{{\\gum{n}UExpR}}{{{ug}}}",
              ""]
    L += ["% --- GUM vs Monte Carlo agreement (percent) and JCGM 101 s.8 verdict ---",
          "% NOTE: validation FAILS for all three quantities at n=3 replicates.",
          "% Per JCGM 101 s.8.1.3 the MC interval is the one to quote in prose;",
          "% the \\gum*UExp macros are kept for the diagnostic budget table only."]
    for o in ("E_idle", "E_active", "kappa"):
        d = 100 * (mc[o]["U_95_halfwidth"] - budget[o]["U_95"]) / budget[o]["U_95"]
        v = validation[o]
        L.append(f"\\newcommand{{\\gumMcDelta{name[o]}}}{{{d:+.1f}}}")
        L.append(f"\\newcommand{{\\gumValid{name[o]}}}"
                 f"{{{'validated' if v['validated'] else 'not validated'}}}")
        L.append(f"\\newcommand{{\\gumValidRatio{name[o]}}}"
                 f"{{{max(v['d_low_over_delta'], v['d_high_over_delta']):.0f}}}")
    L += ["",
          "% --- campaign facts ---",
          f"\\newcommand{{\\gumNRuns}}{{{meta['n_runs']}}}",
          f"\\newcommand{{\\gumNPerMode}}{{{meta['n_per_mode']}}}",
          f"\\newcommand{{\\gumVref}}{{{rep['reproduced']['v_ref']:.4f}}}",
          f"\\newcommand{{\\gumSampleRateHz}}{{{meta['sample_rate_hz']:.2f}}}",
          f"\\newcommand{{\\gumMCDraws}}{{{meta['mc_draws']}}}",
          ""]
    path.write_text("\n".join(L), encoding="utf-8")


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mc", type=int, default=100_000)
    ap.add_argument("--seed", type=int, default=20260905)
    args = ap.parse_args()

    if not CSV_PATH.exists():
        print(f"ERROR: CSV not found: {CSV_PATH}", file=sys.stderr)
        return 2

    rows = load_runs(CSV_PATH)
    per_mode, vinfo = summarise(rows)

    rep = reproduction_check(per_mode, vinfo)
    print("=== 1. Reproduce Deep3 estimator ===")
    for k, v in rep["match"].items():
        print(f"  {'OK  ' if v else 'FAIL'}  {k:14} "
              f"got={rep['reproduced'][k]:.10g}  published={rep['published'][k]:.10g}")
    print(f"  --> {'ALL MATCH' if rep['all_match'] else 'MISMATCH'}")

    inputs = build_inputs(per_mode, vinfo)
    budget = gum_propagate(inputs)
    mc = monte_carlo(inputs, args.mc, args.seed)
    alias = aliasing_scenario(per_mode, vinfo, budget)
    validation = validate_gum_with_mc(budget, mc)
    print("\n=== 2b. JCGM 101 section 8 validation of the GUM interval ===")
    for o, v in validation.items():
        print(f"  {o:10} delta={v['delta']:.4g}  d_low={v['d_low']:.4g} "
              f"d_high={v['d_high']:.4g}  -> "
              f"{'VALIDATED' if v['validated'] else 'NOT VALIDATED'} "
              f"({max(v['d_low_over_delta'], v['d_high_over_delta']):.0f}x delta)")
    print("\n=== 2c. Replicate-count study (planning) ===")
    repstudy = replicate_study(per_mode, vinfo, args.mc, args.seed)
    print(f"{'n/mode':>7} {'k':>6} {'GUMvsMC kappa':>15} {'GUMvsMC E_active':>18}")
    for r in repstudy:
        print(f"{r['n_per_mode']:>7} {r['kappa']['k_95']:6.3f} "
              f"{r['kappa']['gum_vs_mc_pct']:>14.1f}% "
              f"{r['E_active']['gum_vs_mc_pct']:>17.1f}%")

    print("\n=== 2. GUM budget (JCGM 100) vs 3. Monte Carlo (JCGM 101) ===")
    print(f"{'quantity':10} {'value':>12} {'u_c':>10} {'nu_eff':>8} {'k':>6} "
          f"{'U95':>10} {'MC half':>10} {'delta':>8}")
    for o in ("E_idle", "E_active", "kappa"):
        b, m = budget[o], mc[o]
        d = 100 * (m["U_95_halfwidth"] - b["U_95"]) / b["U_95"]
        nu = "inf" if not math.isfinite(b["nu_eff"]) else f"{b['nu_eff']:.1f}"
        print(f"{o:10} {b['value']:12.6g} {b['u_c']:10.4g} {nu:>8} {b['k_95']:6.3f} "
              f"{b['U_95']:10.4g} {m['U_95_halfwidth']:10.4g} {d:+7.1f}%")

    print("\n=== 4. Versus what Deep3 printed ===")
    print("  (quoting the MC interval, per JCGM 101 s.8.1.3: GUM not validated)")
    for o, pv, pu in (("E_idle", 0.0464, 0.0027), ("E_active", 12.4793, 0.0605),
                      ("kappa", 269.0, 16.0)):
        half = mc[o]["U_95_halfwidth"]
        print(f"  {o:10} printed {pv} +- {pu}   ->  {budget[o]['value']:.6g} "
              f"+- {half:.4g}   (x{half / pu:.1f} wider)")

    OUT_DIR.mkdir(exist_ok=True)
    meta = {
        "generated": __import__("time").strftime("%Y-%m-%d %H:%M:%S"),
        "csv": str(CSV_PATH),
        "n_runs": len(rows),
        "n_per_mode": per_mode["gate"]["n"],
        "n_modes_used": len(MODES),
        "mc_draws": args.mc,
        "seed": args.seed,
        "sample_rate_hz": alias["effective_sample_rate_hz"],
        "inputs": inputs,
        "standards": ["JCGM 100:2008 (GUM)", "JCGM 101:2008 (MCM)"],
        "assumptions": [
            f"g_R: shunt scale error assumed rectangular +-{SHUNT_REL_HALF * 100:.1f}% "
            "-- rig_spec records R=0.882 ohm as measured but states neither method "
            "nor uncertainty. MUST be replaced by a 4-wire measurement (B1).",
            "Aliasing is NOT in the budget: unquantified until the B2 pulse matrix "
            "runs. Section 6 gives labelled what-if scenarios only.",
            "Dithering is assumed effective, so quantization averages as 1/sqrt(N); "
            "justified in budget_ina219_deep3.md section 3.",
            "Residual offset and module self-supply assumed constant across modes, "
            "hence cancelling in the marginal differences.",
        ],
    }
    payload = {"meta": meta, "reproduction_check": rep, "gum": budget,
               "monte_carlo": mc, "jcgm101_validation": validation,
               "replicate_study": repstudy, "aliasing": alias,
               "deep3_published": {"E_idle": [0.0464, 0.0027],
                                   "E_active": [12.4793, 0.0605],
                                   "kappa": [269.0, 16.0],
                                   "note": "Type A only, k=1, no coverage "
                                           "probability stated"}}

    def _j(o):
        if isinstance(o, float) and not math.isfinite(o):
            return "Infinity" if o > 0 else "-Infinity"
        raise TypeError(type(o))

    (OUT_DIR / "gum_budget_ina219.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, default=_j),
        encoding="utf-8")
    write_markdown(OUT_DIR / "gum_budget_ina219.md", meta, rep, budget, mc,
                   alias, per_mode, vinfo, validation, repstudy)
    TEX_OUT.parent.mkdir(parents=True, exist_ok=True)
    write_tex(TEX_OUT, budget, mc, rep, meta, validation)
    write_tables_tex(TEX_OUT.with_name("tables_gum.tex"), budget, repstudy)

    print(f"\nwrote {OUT_DIR / 'gum_budget_ina219.json'}")
    print(f"wrote {OUT_DIR / 'gum_budget_ina219.md'}")
    print(f"wrote {TEX_OUT}")
    return 0 if rep["all_match"] else 1


if __name__ == "__main__":
    sys.exit(main())
