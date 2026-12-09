#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""hn_k1b_q0.py — HẬU NGHIỆM (HN), PREREG_K1B §6.4, viết trước khi có số K1b. Không thuộc kết cục K1b.

Câu hỏi: với q0 đo ở K1b, mean α của các ô E1 (κ = 0,5) và K1 (κ ≈ 0,2 và 0,5) có khớp q0/w không?
Tiêu chí ghi trước: một ô "khớp" khi |m − q0/w| ≤ 2·SE (SE = SD_obs/√n của ô). Ô "có thông tin" khi 2·SE < q0/w
(tức là ô có thể bác q0/w = 0). Báo: số ô khớp / số ô; riêng nhóm có thông tin. Ở κ ≤ 0,5, SD aliasing lớn nên
phần lớn ô không có thông tin; kết luận chỉ dựa trên nhóm có thông tin.
Ghi P3/k1b/hn_k1b_q0.json."""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def main():
    kdir = ROOT / (sys.argv[1] if len(sys.argv) > 1 else "P3/k1b")
    kb = json.load(open(kdir / "numbers_k1b.json", encoding="utf-8"))
    q0 = kb["fit"]["q0_ms"]
    e1 = json.load(open(ROOT / "P2/numbers_e1.json", encoding="utf-8"))["cells"]
    k1 = json.load(open(ROOT / "P2/numbers_k1.json", encoding="utf-8"))
    import csv
    kg = {g["point_id"]: g for g in csv.DictReader(open(ROOT / "P2/K1_GRID.csv", encoding="utf-8"))}
    cells = []
    for pid, v in e1.items():
        se = v["sd_obs"] / math.sqrt(v["n_used"])
        cells.append(dict(src="E1", pid=pid, kappa=0.5, w_ms=float(v["w_ms"]), m=v["mean_alpha"], se=se))
    for pid, v in k1["cells"].items():
        if v["cfg"] == "0x387F":
            continue
        se = v["sd_obs"] / math.sqrt(v["n_valid"] if v["n_valid"] < 30 else 30)
        cells.append(dict(src="K1", pid=pid, kappa=v["kappa"], w_ms=float(kg[pid]["w_ms"]), m=v["mean_alpha"], se=se))
    for c in cells:
        c["pred"] = q0 / c["w_ms"]
        c["z"] = (c["m"] - c["pred"]) / c["se"]
        c["match"] = abs(c["m"] - c["pred"]) <= 2 * c["se"]
        c["informative"] = 2 * c["se"] < c["pred"]
    inf = [c for c in cells if c["informative"]]
    out = dict(label="HN — không thuộc kết cục K1b", q0_ms=q0, n_cells=len(cells), n_match=sum(c["match"] for c in cells),
               n_informative=len(inf), n_informative_match=sum(c["match"] for c in inf),
               informative=[{k: c[k] for k in ("src", "pid", "kappa", "w_ms", "m", "se", "pred", "z", "match")} for c in inf],
               cells=cells)
    json.dump(out, open(kdir / "hn_k1b_q0.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("HN q0 = %.3f ms: khớp %d/%d ô; có thông tin %d, trong đó khớp %d" % (q0, out["n_match"], len(cells), len(inf), out["n_informative_match"]))
    for c in inf:
        print("  %s %-28s κ %.3f w %6.2f m %+.5f ± %.5f pred %+.5f z %+.2f %s" % (c["src"], c["pid"], c["kappa"], c["w_ms"], c["m"], c["se"],
                                                                         c["pred"], c["z"], "khớp" if c["match"] else "KHÔNG"))


if __name__ == "__main__":
    sys.exit(main())
