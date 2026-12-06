# -*- coding: utf-8 -*-
"""P2C (đề tài 22) — thư viện tái dựng từng run E1. Khám phá, hậu nghiệm. Kế hoạch: P2/P2C_PLAN_22.md (sha256 trong
P2/P2C_PLAN_22.sha256). Không sửa dữ liệu E1; chỉ đọc P2/e1/runs.csv và P2/e1/raw/*.npz."""
import csv
import json
import math
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
ROOT = CODE.parent
sys.path.insert(0, str(CODE))
import e1_host  # noqa: E402

LSB_MA = 0.1                      # shunt LSB 10 µV / 0,1 Ω
T_SH_NOM = T_BUS_NOM = 68100.0    # host dùng giá trị danh định để CHỌN cửa sổ (alpha_I_m3)
LAT_HOST = e1_host.CNVR_LATENCY_US / 2
TAU_SRC_US = 9065.0

FLOOR_CELLS = ["main_x2.000_D25", "main_x2.000_D10", "null_x0.35_D05", "main_x0.200_D25", "main_x0.500_D10",
               "main_x1.500_D10", "null_x0.70_D10", "main_x3.000_D25"]
ODD_CELLS = ["main_x0.200_D10", "locked_x0.20_D10", "null_x0.70_D10_pair_n127"]


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


class Run:
    """Một run E1: hình học xung + nhãn CNVR + dòng từng cửa sổ."""

    def __init__(self, row, z):
        self.pid, self.run = row["point_id"], int(row["run"])
        self.row = row
        self.t = np.asarray(z["t_us"], float)
        self.I = np.asarray(z["I_mA"], float)
        self.raw_sh = np.asarray(z["raw_sh"], float)
        self.raw_bus = np.asarray(z["raw_bus"], float)
        self.t0, self.t1 = float(z["t0_us"]), float(z["t1_us"])
        self.n = int(f(row["n_pulse"]))
        self.D_meas = f(row["D_meas"])
        self.sum_on = self.D_meas * (self.t1 - self.t0)
        self.w = self.sum_on / self.n
        self.P = f(row["P_us"])
        self.alpha = f(row["alpha_I_m3"])
        self.I_plat = f(row["I_plat_A"]) * 1e3
        self.sd_pred_run = f(row["sd_pred_m2_run"])
        per = e1_host.cnvr_period(self.t)
        self.Tr = per["Tr_us"]
        d = np.diff(self.t)
        med = float(np.median(d))
        self.k = np.concatenate([[0], np.cumsum(np.round(d / med))])
        self.slope, self.icpt = np.polyfit(self.k, self.t, 1)
        self.t_fit = self.icpt + self.slope * self.k
        # cửa sổ host chọn (alpha_I_m3: nhãn thô, t_sh/t_bus danh định)
        s_h, e_h = e1_host.shunt_windows(self.t, T_SH_NOM, T_BUS_NOM)
        self.sel = (e_h > self.t0 - self.Tr) & (s_h < self.t1 + self.Tr)
        # tắt tải trước t0 (sau plateau): mã shunt <= 0 và trước t0
        pre = (self.t < self.t0 - 0.3e6)
        offm = pre & (self.raw_sh <= 0)
        self.V_off = float(np.mean(np.floor(self.raw_bus[offm] / 8) * 4e-3)) if offm.any() else float("nan")
        self.I_off = f(row["P_off_W"]) / self.V_off * 1e3 if offm.any() else -LSB_MA
        self.plat_tail = pre & (self.raw_sh > 100)

    # ---- hình học ----
    def starts(self, L, raw=False):
        tt = self.t if raw else self.t_fit
        return tt - L - self.Tr

    def S(self, x, shape=None):
        """Tích luỹ thời gian-bật (µs, có trọng số dạng xung) từ t0 tới x."""
        u = np.asarray(x, float) - self.t0
        P, w, n = self.P, self.w, self.n
        uc = np.clip(u, 0.0, None)
        q = np.minimum(np.floor(uc / P), n - 1)
        r = uc - q * P
        if shape is None:
            return q * w + np.minimum(r, w)
        a, tau = shape
        Cw = w + a * tau * (1 - math.exp(-w / tau))
        rr = np.minimum(r, w)
        return q * Cw + rr + a * tau * (1 - np.exp(-rr / tau))

    def overlaps(self, L, kappa, shape=None, raw=False):
        s = self.starts(L, raw)
        e = s + kappa * self.Tr
        return self.S(e, shape) - self.S(s, shape)

    def alpha_det(self, L, kappa, shape=None, raw=False):
        ov = self.overlaps(L, kappa, shape, raw)[self.sel]
        return float(np.sum(ov) / (kappa * self.n * self.w) - 1.0)

    def I_pred(self, L, kappa, shape=None):
        ov = self.overlaps(L, kappa, shape)
        return self.I_off + (self.I_plat - self.I_off) * ov / (kappa * self.Tr)

    def alpha_recalc(self, I_off=None):
        I_off = self.I_off if I_off is None else I_off
        m = e1_host.alpha_I_m3(self.t, self.I, I_off, self.I_plat, self.t0, self.t1, self.sum_on, self.Tr,
                               T_SH_NOM, T_BUS_NOM)
        return m["alpha_I"]

    def alpha_theta(self, kappa=0.5, shape=None, L=0.0, n_theta=1024, raw=False):
        """α_det theo pha đều θ ∈ [0, T_r) (dịch cả tập cửa sổ); trả mảng."""
        s0 = self.starts(L, raw)[self.sel]
        th = (np.arange(n_theta) + 0.5) / n_theta * self.Tr
        tot = np.zeros(n_theta)
        for i0 in range(0, len(s0), 64):
            u = s0[i0:i0 + 64][None, :] + th[:, None]
            tot += np.sum(self.S(u + kappa * self.Tr, shape) - self.S(u, shape), axis=1)
        return tot / (kappa * self.n * self.w) - 1.0


def load_all(cache=None):
    cache = Path(cache) if cache else None
    if cache and cache.exists():
        return pickle.load(open(cache, "rb"))
    rows = list(csv.DictReader(open(ROOT / "P2/e1/runs.csv", encoding="utf-8")))
    runs = []
    for r in rows:
        z = np.load(ROOT / "P2/e1/raw" / ("%s_r%02d.npz" % (r["point_id"], int(r["run"]))))
        runs.append(Run(r, z))
    if cache:
        pickle.dump(runs, open(cache, "wb"))
    return runs


def grid():
    g = {r["point_id"]: r for r in csv.DictReader(open(ROOT / "P2/E1_GRID_SHORT10.csv", encoding="utf-8"))}
    return g


def e1_numbers():
    return json.load(open(ROOT / "P2/numbers_e1.json", encoding="utf-8"))
