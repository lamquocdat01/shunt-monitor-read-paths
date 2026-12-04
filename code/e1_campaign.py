#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""e1_campaign.py — Đề tài 22, P2B: chạy chiến dịch E1 theo PREREG prereg-e1-v1 (CP2a 04-12-2026).

Gọi NGUYÊN hàm đo của host đã băm (b2_ratio_protocol.run_point, load_grid_csv, PulseRig, RigIna219Meter,
check_rig) — không sửa file đó. Phần thêm ở đây chỉ là điều phối:
  * thứ tự ô = random.Random(seed).shuffle(load_grid_csv(grid)) — đúng như host (PREREG §9);
  * mỗi run = run_point(..., reps=1, n_lock = n_pulses của lưới); 30 run/ô liên tiếp;
  * ghi từng run (append) vào runs.csv + raw/<cell>_r<k>.npz (MDUMP của train, để phân tích khám phá (a) và §10);
  * status.json (ô, run, thời điểm, số run loại), events.log;
  * CHẠY TIẾP: runs.csv là nguồn sự thật; run đã ghi đủ không chạy lại;
  * mỗi phiên: --measure-tr 1800 trước lưới (subprocess host, PREREG §11), trừ khi --skip-tr;
  * luật loại §10 sau từng run; sau lượt chính 39 ô, run bù (≤ 3/ô, ≤ số run loại) xếp cuối hàng đợi;
  * dừng an toàn (OFF) khi firmware ERR/watchdog/timeout, INA mất (ina_ok ≠ 1 / cfg ≠ 0x3FFF) hoặc nhiệt > 45 °C.
--simulate: không mở COM; sinh run giả lập theo Model 2 của lưới (chỉ để kiểm script và analyze_e1.py).

Lệnh E1 (CP2a QĐ 2):
  python code/e1_campaign.py --port COM10 --grid P2/E1_GRID_SHORT10.csv --out P2/e1 --seed 22 --reps 30
         --off-s 10 --plat-s 10 --train-s 60 --r-ohm 33.4 --v-load 4.70
"""
import argparse
import csv
import json
import math
import random
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import b2_ratio_protocol as bp  # noqa: E402
import e1_host  # noqa: E402

MAX_MAKEUP = 3
T_MAX_C = 45.0
DT_MAX_C = 2.0
IPLAT_REL = 0.05
CFG_STD = "0x3FFF"
FIELDS = ['point_id', 'run', 'kind', 'session', 'started', 'error', 'w_ms', 'D_pct', 'n_pulse', 'gap_ms', 'D_meas', 'P_off_W', 'P_plat_W', 'P_train_W', 'alpha', 'alpha_P_mwin', 'alpha_I_mwin', 'alpha_I_m3', 'n_windows_m3', 'Tr_us', 'se_Tr_us', 'cnvr_jitter_us', 'P_us', 'rho', 'K', 'res_a', 'res_b', 'K_b_stop', 'sd_pred_m2_run', 'T_plat_C', 'T_train_C', 'n_off', 'n_in_plat', 'n_span_plat', 'n_in_train', 'n_span_train', 'Vbus_plat_V', 'I_plat_A', 'ina_ok', 'ina_cfg', 'T_after_C', 't0_us', 't1_us', 'cnvr_n', 'cnvr_frac', 'cnvr_max_gap_Tr', 'cnvr_bad', 'finished']


def now():
    return time.strftime("%Y-%m-%dT%H:%M:%S%z")


class CapMeter:
    """Bọc RigIna219Meter: giữ lại MDUMP và MWIN của run để lưu thô; mọi phép đo vẫn do lớp gốc làm."""

    def __init__(self, m):
        self.m, self.last_mdump, self.wins = m, None, []

    def __getattr__(self, k):
        return getattr(self.m, k)

    def mdump(self, ms):
        r = self.m.mdump(ms)
        self.last_mdump = r
        return r

    def window_mean(self, k=0):
        d = self.m.window_mean(k)
        self.wins.append(d)
        return d

    def reset(self):
        self.last_mdump, self.wins = None, []


def cnvr_check(t_us, t0_us, t1_us, tr_us):
    """§10: khe hụt > 2 T_r hoặc < 90 % số nhãn kỳ vọng trong train."""
    t = np.asarray(t_us, float)
    t = t[(t >= t0_us) & (t <= t1_us + tr_us)]
    exp = max(1.0, (t1_us - t0_us) / tr_us)
    gaps = np.diff(t) if t.size > 1 else np.array([])
    maxgap = float(gaps.max() / tr_us) if gaps.size else float("inf")
    return dict(n_labels=int(t.size), n_expected=round(exp, 1), frac=float(t.size / exp), max_gap_Tr=maxgap,
                bad=bool(t.size < 0.9 * exp or maxgap > 2.0))


def exclusion_reasons(row, cell_iplat_median):
    rs = []
    if row.get("error"):
        rs.append("ERR:" + row["error"][:80])
        return rs
    if str(row.get("ina_ok")) != "1" or str(row.get("ina_cfg", "")).upper() != CFG_STD.upper():
        rs.append("POR/ina (ok=%s cfg=%s)" % (row.get("ina_ok"), row.get("ina_cfg")))
    if str(row.get("cnvr_bad")) in ("1", "True"):
        rs.append("CNVR (frac=%s gap=%s Tr)" % (row.get("cnvr_frac"), row.get("cnvr_max_gap_Tr")))
    tp = [float(x) for x in str(row.get("T_plat_C", "")).split(";") if x]
    tt = [float(x) for x in str(row.get("T_train_C", "")).split(";") if x]
    if tp and tt:
        if max(abs(a - b) for a, b in zip(tp, tt)) > DT_MAX_C:
            rs.append("dT>2C")
        if max(tp + tt) > T_MAX_C:
            rs.append("T>45C")
    if cell_iplat_median and row.get("I_plat_A") not in (None, ""):
        if abs(float(row["I_plat_A"]) / cell_iplat_median - 1) > IPLAT_REL:
            rs.append("I_plat>5%% (%.5f vs med %.5f)" % (float(row["I_plat_A"]), cell_iplat_median))
    return rs


def classify_cell(rows):
    """Áp §10 cho mọi run của một ô (trung vị I_plat trên các run không lỗi). Trả (valid, excluded[(row, reasons)])."""
    ip = [float(r["I_plat_A"]) for r in rows if not r.get("error") and r.get("I_plat_A") not in (None, "")]
    med = float(np.median(ip)) if ip else None
    valid, exc = [], []
    for r in rows:
        rs = exclusion_reasons(r, med)
        (exc if rs else valid).append((r, rs) if rs else r)
    return valid, exc


# ───────────────────────── giả lập (chỉ kiểm script) ─────────────────────────
def _s3b():
    sys.path.insert(0, str(ROOT / "P1" / "s3b_check"))
    import common  # noqa: PLC0415
    return common


class SimEnv:
    def __init__(self, grid_rows, seed):
        self.g = {r["point_id"]: r for r in grid_rows}
        self.rng = np.random.default_rng(seed + 1000)
        self.tr = 133287.33

    def run(self, pid, k):
        g, rng = self.g[pid], self.rng
        sdm2, sdn = float(g["sd_pred_M2"]), float(g["sd_noise"])
        w, P, n = float(g["w_ms"]), float(g["P_ms"]), int(g["n_pulses"])
        # α theo Model 2 (pha đều, cửa sổ trên train hữu hạn; hàm S3b P1/s3b_check/common.r_n_sim) + nhiễu chuyển đổi
        a = float(_s3b().r_n_sim(rng, w, P, self.tr / 2000.0, self.tr / 1000.0, n, 1)[0]) + rng.normal(0.0, sdn)
        t0 = 1e6
        span = ((n - 1) * P + w) * 1e3
        t = t0 - 5e5 + np.arange(int((span + 1e6) / self.tr) + 1) * self.tr + rng.normal(0, 320, int((span + 1e6) / self.tr) + 1)
        if rng.random() < 0.02:
            t = np.delete(t, slice(10, 14))                  # khe hụt hiếm
        iplat = 0.141 * (1 + rng.normal(0, 0.002)) * (0.9 if rng.random() < 0.01 else 1.0)
        i = np.full(t.size, iplat * 1e3 * float(g["D_actual_pct"]) / 100)
        row = dict(w_ms=w, D_pct=float(g["D_actual_pct"]), n_pulse=n, gap_ms=float(g["gap_us"]) / 1e3, D_meas=w / P,
                   alpha=a, alpha_I_m3=a, alpha_I_mwin=a, alpha_P_mwin=a, n_windows_m3=int(span / self.tr),
                   Tr_us=self.tr * (1 + rng.normal(0, 1e-5)), se_Tr_us=1.0, cnvr_jitter_us=320.0, P_us=P * 1e3,
                   rho=float(g["rho"]), K=float(g["K_min_v3"]), res_a=g["res_a_v3"], res_b=g["res_b_v3"], K_b_stop=g["b_stop"],
                   sd_pred_m2_run=sdm2 * (1 + rng.normal(0, 0.01)), T_plat_C="31.5", T_train_C="31.6",
                   n_off=75, n_in_plat=70, n_span_plat=72, n_in_train=int(span / self.tr) - 2, n_span_train=int(span / self.tr),
                   Vbus_plat_V=4.70, I_plat_A=iplat)
        return row, (t, np.zeros(t.size), np.zeros(t.size), i), dict(t0_us=t0, t1_us=t0 + span)


# ───────────────────────── điều phối ─────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", default="COM10")
    ap.add_argument("--grid", default="P2/E1_GRID_SHORT10.csv")
    ap.add_argument("--out", default="P2/e1")
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--off-s", type=float, default=10.0)
    ap.add_argument("--plat-s", type=float, default=10.0)
    ap.add_argument("--train-s", type=float, default=60.0)
    ap.add_argument("--r-ohm", type=float, default=33.4)
    ap.add_argument("--v-load", type=float, default=4.70)
    ap.add_argument("--r-shunt", type=float, default=0.100)
    ap.add_argument("--tr-s", type=float, default=1800.0)
    ap.add_argument("--skip-tr", action="store_true")
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--max-runs", type=int, default=0, help="chỉ để kiểm: dừng sau N run của phiên")
    a = ap.parse_args()

    out = ROOT / a.out
    (out / "raw").mkdir(parents=True, exist_ok=True)
    runs_csv, status_p, ev_p = out / "runs.csv", out / "status.json", out / "events.log"
    grid_rows = list(csv.DictReader(open(ROOT / a.grid, encoding="utf-8")))
    gmap = {r["point_id"]: r for r in grid_rows}

    def ev(msg):
        line = "%s  %s" % (now(), msg)
        print(line, flush=True)
        with open(ev_p, "a", encoding="utf-8") as f:
            f.write(line + "\n")

    points = bp.load_grid_csv(str(ROOT / a.grid))
    random.Random(a.seed).shuffle(points)                 # đúng host: rng = random.Random(seed); rng.shuffle(points)
    order = [p[3] for p in points]
    pmap = {p[3]: p for p in points}

    done = []                                             # các dòng đã ghi (nguồn sự thật để chạy tiếp)
    if runs_csv.exists():
        done = list(csv.DictReader(open(runs_csv, encoding="utf-8")))
    session = time.strftime("%Y%m%dT%H%M%S")
    ev("== phiên %s bắt đầu; đã có %d run trong runs.csv%s" % (session, len(done), " (MÔ PHỎNG)" if a.simulate else ""))

    def by_cell(pid):
        return [r for r in done if r["point_id"] == pid]

    def write_status(cur=None, phase="run"):
        st = dict(session=session, updated=now(), phase=phase, current=cur, simulate=a.simulate,
                  order=order, cells={})
        tot_v = tot_x = 0
        for pid in order:
            rr = by_cell(pid)
            v, x = classify_cell(rr) if rr else ([], [])
            st["cells"][pid] = dict(attempts=len(rr), valid=len(v), excluded=len(x))
            tot_v += len(v); tot_x += len(x)
        st["valid_total"], st["excluded_total"], st["target_total"] = tot_v, tot_x, a.reps * len(order)
        st["cells_complete"] = sum(1 for c in st["cells"].values() if c["valid"] >= a.reps or c["attempts"] >= a.reps + MAX_MAKEUP)
        tmp = status_p.with_suffix(".tmp")
        tmp.write_text(json.dumps(st, indent=1, ensure_ascii=False), encoding="utf-8")
        tmp.replace(status_p)

    def append_row(row):
        unknown = [k for k in row if k not in FIELDS]
        if unknown:
            raise RuntimeError("cột lạ %s — không ghi để khỏi mất dữ liệu" % unknown)
        new = not runs_csv.exists()
        if not new:
            with open(runs_csv, encoding="utf-8") as f:
                if next(csv.reader(f)) != FIELDS:
                    raise RuntimeError("tiêu đề runs.csv khác FIELDS")
        with open(runs_csv, "a", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            if new:
                w.writeheader()
            w.writerow({k: ("" if row.get(k) is None else row.get(k)) for k in FIELDS})
        done.append({k: ("" if row.get(k) is None else str(row.get(k))) for k in FIELDS})

    # ── phiên: measure-tr trước lưới ──
    if not a.skip_tr and not a.simulate:
        d = out / ("session_%s" % session)
        ev("measure-tr %d s -> %s" % (a.tr_s, d))
        rc = subprocess.run([sys.executable, str(HERE / "b2_ratio_protocol.py"), "--pulse-port", a.port,
                             "--measure-tr", str(a.tr_s), "--out", str(d)], capture_output=True, text=True, encoding="utf-8")
        (d / "measure_tr_stdout.log").write_text(rc.stdout + "\n" + rc.stderr, encoding="utf-8")
        if rc.returncode != 0:
            ev("!! measure-tr lỗi (exit %d) — DỪNG" % rc.returncode); write_status(phase="stopped:measure-tr"); return 2
        ev("measure-tr xong: %s" % rc.stdout.strip().replace("\n", " ")[:200])

    # ── rig ──
    rig = meter = cfg = None
    sim = SimEnv(grid_rows, a.seed) if a.simulate else None
    if not a.simulate:
        rig = bp.PulseRig(a.port)
        rc = bp.check_rig(rig)
        meter = CapMeter(bp.RigIna219Meter(rig, a.r_shunt))
        cfg = dict(p_on=a.v_load ** 2 / a.r_ohm, p_base=0.0, off_s=a.off_s, plat_s=a.plat_s, train_s=a.train_s, meter=meter,
                   t_sh_us=rc["t_sh_us"], t_bus_us=rc["t_bus_us"],
                   N_win=lambda span_ms: max(1, int(round(span_ms * 1000 / (rc["t_sh_us"] + rc["t_bus_us"])))))
        ev("rig OK: %s" % rc)

    def one_run(pid, k, kind):
        w, d, gap_us, _ = pmap[pid]
        n_lock = int(gmap[pid]["n_pulses"])
        base = dict(point_id=pid, run=k, kind=kind, session=session, started=now(), error="")
        tag = "%s_r%02d" % (pid, k)
        try:
            if a.simulate:
                row, md, win = sim.run(pid, k)
                ina_ok, ina_cfg, temps = 1, CFG_STD, [31.5]
            else:
                meter.reset()
                _, rr = bp.run_point(rig, bp.INA219_B1, w, d, 1, cfg, sim_rng=None, gap_us=gap_us, n_lock=n_lock)
                row = rr[0]
                row.pop("rep", None)
                md = meter.last_mdump
                win = meter.wins[-1] if meter.wins else {}
                f = rig.config().split(",")
                ina_ok, ina_cfg = f[10], f[11]
                temps = meter.temps()
            t_us, braw, sraw, i_mA = md
            np.savez_compressed(out / "raw" / (tag + ".npz"), t_us=np.asarray(t_us), raw_bus=np.asarray(braw),
                                raw_sh=np.asarray(sraw), I_mA=np.asarray(i_mA),
                                t0_us=win.get("t0_us", np.nan), t1_us=win.get("t1_us", np.nan))
            cc = cnvr_check(t_us, win.get("t0_us", 0), win.get("t1_us", 0), float(row.get("Tr_us") or 133287.33))
            base.update(row)
            base.update(ina_ok=ina_ok, ina_cfg=ina_cfg, T_after_C=";".join("%.3f" % x for x in temps),
                        t0_us=win.get("t0_us", ""), t1_us=win.get("t1_us", ""),
                        cnvr_n=cc["n_labels"], cnvr_frac=round(cc["frac"], 4), cnvr_max_gap_Tr=round(cc["max_gap_Tr"], 3),
                        cnvr_bad=int(cc["bad"]), finished=now())
            stop = None
            if str(ina_ok) != "1" or str(ina_cfg).upper() != CFG_STD.upper():
                stop = "INA mất/POR (ina_ok=%s cfg=%s)" % (ina_ok, ina_cfg)
            if temps and max(temps) > T_MAX_C:
                stop = "nhiệt %.1f °C > 45" % max(temps)
            return base, stop
        except Exception as e:                            # ERR firmware, watchdog, timeout, bão hoà...
            base.update(error="%s: %s" % (type(e).__name__, e), finished=now())
            msg = str(e)
            hard = isinstance(e, (TimeoutError, OSError)) or "rig báo lỗi" in msg or "WATCHDOG" in msg.upper() \
                or "latched" in msg or "BÃO HOÀ" in msg
            # ERR/watchdog/mất cổng/bão hoà: dừng an toàn. Lỗi mềm khác (ví dụ quá ít phép chuyển đổi): run bị loại
            # theo §10 (lý do ERR), tải OFF, đi tiếp; 3 lỗi mềm liên tiếp thì dừng.
            return base, ("lỗi run: %s" % base["error"]) if hard else "soft"

    def safe_off():
        if rig is not None:
            try:
                rig.off()
            except Exception:
                pass

    # ── hàng đợi: lượt chính rồi run bù ──
    n_this = 0
    soft_run = [0]
    try:
        for phase in ("main", "makeup"):
            for pid in order:
                while True:
                    rr = by_cell(pid)
                    valid, exc = classify_cell(rr)
                    if phase == "main":
                        if len([r for r in rr if r.get("kind") == "main"]) >= a.reps:
                            break
                        kind = "main"
                    else:
                        n_mk = len([r for r in rr if r.get("kind") == "makeup"])
                        if len(valid) >= a.reps or n_mk >= MAX_MAKEUP or n_mk >= len(exc):
                            break
                        kind = "makeup"
                    k = len(rr) + 1
                    write_status(cur=dict(point_id=pid, run=k, kind=kind, started=now()), phase=phase)
                    row, stop = one_run(pid, k, kind)
                    append_row(row)
                    n_this += 1
                    v2, x2 = classify_cell(by_cell(pid))
                    ev("%s r%02d %s α_m3=%s sd_pred_run=%s K=%s I_plat=%s cnvr=%s%s" % (
                        pid, k, kind, row.get("alpha_I_m3", ""), row.get("sd_pred_m2_run", ""), row.get("K", ""),
                        row.get("I_plat_A", ""), row.get("cnvr_frac", ""), (" ERR " + row["error"]) if row.get("error") else ""))
                    if stop == "soft":
                        safe_off()
                        soft_run[0] += 1
                        ev("lỗi mềm %d liên tiếp: %s" % (soft_run[0], row.get("error")))
                        stop = "3 lỗi mềm liên tiếp" if soft_run[0] >= 3 else None
                    else:
                        soft_run[0] = 0
                    if stop:
                        safe_off()
                        ev("!! DỪNG AN TOÀN: %s (tải OFF). Chạy lại đúng lệnh cũ để tiếp tục." % stop)
                        write_status(phase="stopped:" + stop)
                        return 3
                    if a.max_runs and n_this >= a.max_runs:
                        safe_off(); write_status(phase="paused:max-runs"); ev("dừng theo --max-runs"); return 0
        safe_off()
        write_status(phase="complete")
        ev("== E1 XONG: %d run trong runs.csv" % len(done))
        return 0
    except KeyboardInterrupt:
        safe_off(); write_status(phase="stopped:ctrl-c"); ev("!! Ctrl-C — tải OFF; chạy lại lệnh cũ để tiếp tục"); return 4
    except Exception:
        safe_off(); write_status(phase="stopped:exception"); ev("!! lỗi điều phối:\n" + traceback.format_exc()); return 5


if __name__ == "__main__":
    sys.exit(main())
