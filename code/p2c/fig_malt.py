# -*- coding: utf-8 -*-
"""Hình SD_obs vs SD_pred: Model 2 E1 so với M_alt (ngoài kế hoạch, hậu nghiệm). Đọc numbers_p2c.json + explore.json."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = Path(__file__).resolve().parents[2]
n = json.load(open(R / "P2/numbers_p2c.json", encoding="utf-8"))["cells"]
e = json.load(open(R / "P2/p2c/explore.json", encoding="utf-8"))["E_d"]["cells"]
fig, axs = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
for ax, alt in ((axs[0], False), (axs[1], True)):
    for p, c in n.items():
        r = e[p]["ratio_alt"] if alt else c["ratio_e1"]
        sp = c["sd_obs"] / r
        ok = e[p]["in_band"] if alt else (c["lo"] <= r <= c["hi"])
        ax.plot(sp, c["sd_obs"], "s" if c["floor_cell"] else "o", color="#1f6feb" if ok else "#d1242f", ms=5)
    ax.plot([1e-4, 1.5], [1e-4, 1.5], "k-", lw=0.7); ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("SD_pred"); ax.set_title(("M_alt: Model 2 + dạng xung + H1" if alt else "Model 2 E1 (xung chữ nhật)") + " — HẬU NGHIỆM", fontsize=9)
axs[0].set_ylabel("SD_obs")
fig.tight_layout(); fig.savefig(R / "P2/p2c/fig_p2c_sd_E1_vs_Malt.png", dpi=150)
