#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""e1b_campaign.py — Đề tài 22, P2D: chạy mini-E1b theo PREREG prereg-e1b-mini-v1 (CP2c2 06-12-2026).

Mở rộng e1_campaign.py (không sửa file đó; dùng lại FIELDS, CapMeter, cnvr_check, classify_cell và các hàm đo của host
b2_ratio_protocol đã băm). Chuỗi pha (`--phase all`, mặc định; mỗi pha bỏ qua nếu đã xong ⇒ chạy lại đúng lệnh là tiếp tục):
  tr    measure-tr 1800 s (subprocess host) → <out>/tr/tr_allan.json;
  char  hình học CHAR theo T_r → <out>/E1B_CHAR_GRID.csv; chạy 2 ô CHAR (20 + 10 run) → <out>/char/;
  fit   char_fit.py → <out>/floor_params.json; KHÔNG hợp lệ ⇒ DỪNG. mini_grid.py --finalize → P2/E1B_MINI_GRID.csv,
        <out>/mini_bands.json; P(đạt | nền hằng số) > 0,10 ⇒ DỪNG. Ghi <out>/params_lock.json (sha256 các file trên),
        rồi commit + tag local `prereg-e1b-mini-v1-params` trong repo (nếu git lỗi: ghi log, hash vẫn là căn cứ);
  grid  kiểm hash (code lock prereg/E1B_MINI_CODE.sha256 và params_lock) ⇒ chạy 8 ô × 30 run → <out>/grid/.
Mỗi run: runs.csv (append) + raw/<cell>_r<k>.npz; status.json; events.log chung. Luật loại §10 và run bù ≤ 3/ô như E1.
Dừng an toàn (OFF) khi ERR/watchdog/timeout, INA mất, nhiệt > 45 °C, 3 lỗi mềm liên tiếp.
--simulate: không mở COM; bộ giả lập sinh MDUMP (plateau + train có dạng xung h, lượng tử 0,1 mA) và α bằng chính
e1_host.alpha_I_m3 — chỉ để kiểm đường ống.

Lệnh mini-E1b: python code/e1b_campaign.py --port COM10 --out P2/e1b --seed 23 --r-ohm 33.4 --v-load 4.70
"""
import argparse
import csv
import hashlib
import json
import math
import random
import shutil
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
import e1_campaign as EC  # noqa: E402

FIELDS, CapMeter, cnvr_check, classify_cell, now = EC.FIELDS, EC.CapMeter, EC.cnvr_check, EC.classify_cell, EC.now
MAX_MAKEUP, T_MAX_C, CFG_STD = EC.MAX_MAKEUP, EC.T_MAX_C, EC.CFG_STD
CODE_LOCK = ROOT / "prereg" / "E1B_MINI_CODE.sha256"
GRID_FINAL = ROOT / "P2" / "E1B_MINI_GRID.csv"
REPO = Path(r"D:\Repos\shunt-monitor-uncertainty")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def retry(fn, tries=25, wait=0.2, swallow=False):
    """Google Drive đồng bộ có thể khoá file vài trăm ms (WinError 5/32): thử lại thay vì chết giữa chừng."""
    for i in range(tries):
        try:
            return fn()
        except PermissionError:
            if i == tries - 1:
                if swallow:
                    return None
                raise
            time.sleep(wait)


def write_json_atomic(path, obj, swallow=True):
    path = Path(path)
    tmp = path.with_suffix(".tmp")

    def _w():
        tmp.write_text(json.dumps(obj, indent=1, ensure_ascii=False), encoding="utf-8")
        tmp.replace(path)
    return retry(_w, swallow=swallow)


def check_lock(path):
    """Dòng '<sha256>  <đường dẫn tương đối ROOT>'. Trả danh sách file lệch (rỗng = khớp)."""
    bad = []
    for ln in Path(path).read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        h, rel = ln.split(None, 1)
        p = ROOT / rel.strip()
        if not p.exists() or sha(p) != h:
            bad.append(rel.strip())
    return bad


# ───────────────────────── giả lập (chỉ kiểm đường ống) ─────────────────────────
class SimEnv:
    """MDUMP giả: nhãn CNVR (chu kỳ T_r trôi theo run, jitter 320 µs), dòng từng cửa sổ từ dạng xung h (a, τ) với trễ L,
    κ = 0,5, lệch chuẩn hoá δ_norm ~ N(0, u_norm) mỗi run, nhiễu 0,0289 mA rồi lượng tử 0,1 mA; plateau 10 s kết thúc
    0,56 s trước t0 (như MDUMP thật). α tính bằng e1_host.alpha_I_m3 như host."""
    A, TAU, L, KAP, UN, I_ON, I_OFF = 0.08, 4500.0, 743.0, 0.5, 0.00084, 127.0, -0.1

    def __init__(self, grid_rows, seed, tr):
        self.g = {r["point_id"]: r for r in grid_rows}
        self.rng = np.random.default_rng(seed + 1000)
        self.tr = tr

    def run(self, pid, k):
        g, rng = self.g[pid], self.rng
        w = float(g["w_ms"]) * 1e3; gap = float(g["gap_us"]); n = int(g["n_pulses"]); P = w + gap
        Tr = self.tr * (1 + rng.normal(0, 8e-5))
        t0 = 3.4e6 + rng.uniform(0, 2e5)
        t1 = t0 + (n - 1) * P + w
        ion = self.I_ON * (1 + rng.normal(0, 0.002))
        dn = rng.normal(0, self.UN)
        phi = rng.uniform(0, Tr)
        s = phi + np.arange(int((t1 + 0.5e6) / Tr) + 1) * Tr              # đầu cửa sổ shunt thật
        tlab = s + Tr + self.L + rng.normal(0, 320, s.size)
        Tc = self.KAP * Tr

        def cum_train(x):
            u = np.clip(x - t0, 0, None); q = np.minimum(np.floor(u / P), n - 1); r = np.minimum(u - q * P, w)
            Cw = w + self.A * self.TAU * (1 - math.exp(-w / self.TAU))
            return q * Cw + r + self.A * self.TAU * (1 - np.exp(-r / self.TAU))

        def cum_plat(x):
            return np.clip(x, t0 - 10.56e6, t0 - 0.56e6) - (t0 - 10.56e6)

        frac_tr = (cum_train(s + Tc) - cum_train(s)) / Tc
        frac_pl = (cum_plat(s + Tc) - cum_plat(s)) / Tc
        Itrue = self.I_OFF + (ion - self.I_OFF) * (frac_pl + frac_tr * (1 + dn))
        raw_sh = np.round((Itrue + rng.normal(0, 0.0289, s.size)) / 0.1).astype(int)
        I = raw_sh * 0.1
        on = (frac_pl + frac_tr) > 0.5
        raw_bus = np.where(on, 9010, 10130)
        per = e1_host.cnvr_period(tlab)
        sum_on = n * w
        al = e1_host.alpha_I_m3(tlab, I, self.I_OFF, ion, t0, t1, sum_on, per["Tr_us"], 68100.0, 68100.0)["alpha_I"]
        st = e1_host.fitted_window_starts_us(tlab, 68100.0, 68100.0)
        v = e1_host.predicted_var_m2_from_starts(st / 1e3, t0 / 1e3, P / 1e3, w / 1e3, n, per["Tr_us"] / 2e3, per["Tr_us"] / 1e3, 1024)
        row = dict(w_ms=w / 1e3, D_pct=100 * w / P, n_pulse=n, gap_ms=gap / 1e3, D_meas=n * w / (t1 - t0), P_off_W=self.I_OFF * 5.064e-3,
                   P_plat_W=ion * 4.504e-3, P_train_W="", alpha=al, alpha_I_m3=round(al, 7), alpha_I_mwin=al, alpha_P_mwin=al,
                   n_windows_m3=int(s.size), Tr_us=per["Tr_us"], se_Tr_us=per["se_Tr_us"], cnvr_jitter_us=per["jitter_rms_us"],
                   P_us=P, rho=Tr / P, K="", res_a="", res_b="", K_b_stop="", sd_pred_m2_run=math.sqrt(v), T_plat_C="31.5",
                   T_train_C="31.6", n_off=75, n_in_plat=70, n_span_plat=72, n_in_train=int((t1 - t0) / Tr) - 2,
                   n_span_train=int((t1 - t0) / Tr), Vbus_plat_V=4.504, I_plat_A=ion / 1e3)
        return row, (tlab, raw_bus, raw_sh, I), dict(t0_us=t0, t1_us=t1)


# ───────────────────────── chạy một lưới (lõi e1_campaign) ─────────────────────────
def run_grid(ctx, grid_path, outdir, label):
    a, ev = ctx["args"], ctx["ev"]
    outdir = Path(outdir)
    (outdir / "raw").mkdir(parents=True, exist_ok=True)
    runs_csv, status_p = outdir / "runs.csv", outdir / "status.json"
    grid_rows = list(csv.DictReader(open(grid_path, encoding="utf-8")))
    gmap = {r["point_id"]: r for r in grid_rows}
    reps = {r["point_id"]: int(r.get("runs") or a.reps) for r in grid_rows}
    points = bp.load_grid_csv(str(grid_path))
    random.Random(a.seed).shuffle(points)
    order = [p[3] for p in points]
    pmap = {p[3]: p for p in points}
    done = list(csv.DictReader(open(runs_csv, encoding="utf-8"))) if runs_csv.exists() else []
    ev("[%s] lưới %s: %d ô, đã có %d run" % (label, Path(grid_path).name, len(order), len(done)))
    session = ctx["session"]

    def by_cell(pid):
        return [r for r in done if r["point_id"] == pid]

    def write_status(cur=None, phase="run"):
        st = dict(session=session, label=label, updated=now(), phase=phase, current=cur, simulate=a.simulate, order=order, cells={})
        tv = tx = 0
        for pid in order:
            rr = by_cell(pid)
            v, x = classify_cell(rr) if rr else ([], [])
            st["cells"][pid] = dict(attempts=len(rr), valid=len(v), excluded=len(x), target=reps[pid])
            tv += len(v); tx += len(x)
        st["valid_total"], st["excluded_total"], st["target_total"] = tv, tx, sum(reps.values())
        write_json_atomic(status_p, st)
        ctx["top_status"](label, phase, cur, tv, sum(reps.values()))

    def append_row(row):
        unknown = [k for k in row if k not in FIELDS]
        if unknown:
            raise RuntimeError("cột lạ %s — không ghi để khỏi mất dữ liệu" % unknown)
        new = not runs_csv.exists()
        if not new:
            with open(runs_csv, encoding="utf-8") as f:
                if next(csv.reader(f)) != FIELDS:
                    raise RuntimeError("tiêu đề runs.csv khác FIELDS")
        def _w():
            with open(runs_csv, "a", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=FIELDS)
                if new:
                    w.writeheader()
                w.writerow({k: ("" if row.get(k) is None else row.get(k)) for k in FIELDS})
        retry(_w)
        done.append({k: ("" if row.get(k) is None else str(row.get(k))) for k in FIELDS})

    sim = SimEnv(grid_rows, a.seed, ctx["Tr"]) if a.simulate else None
    rig, meter, cfg = ctx.get("rig"), ctx.get("meter"), ctx.get("cfg")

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
            retry(lambda: np.savez_compressed(outdir / "raw" / (tag + ".npz"), t_us=np.asarray(t_us), raw_bus=np.asarray(braw),
                                              raw_sh=np.asarray(sraw), I_mA=np.asarray(i_mA),
                                              t0_us=win.get("t0_us", np.nan), t1_us=win.get("t1_us", np.nan)))
            cc = cnvr_check(t_us, win.get("t0_us", 0), win.get("t1_us", 0), float(row.get("Tr_us") or ctx["Tr"]))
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
        except Exception as e:
            base.update(error="%s: %s" % (type(e).__name__, e), finished=now())
            msg = str(e)
            hard = isinstance(e, (TimeoutError, OSError)) or "rig báo lỗi" in msg or "WATCHDOG" in msg.upper() \
                or "latched" in msg or "BÃO HOÀ" in msg
            return base, ("lỗi run: %s" % base["error"]) if hard else "soft"

    soft = 0
    for phase in ("main", "makeup"):
        for pid in order:
            while True:
                rr = by_cell(pid)
                valid, exc = classify_cell(rr)
                if phase == "main":
                    if len([r for r in rr if r.get("kind") == "main"]) >= reps[pid]:
                        break
                    kind = "main"
                else:
                    n_mk = len([r for r in rr if r.get("kind") == "makeup"])
                    if len(valid) >= reps[pid] or n_mk >= MAX_MAKEUP or n_mk >= len(exc):
                        break
                    kind = "makeup"
                k = len(rr) + 1
                write_status(cur=dict(point_id=pid, run=k, kind=kind, started=now()), phase=phase)
                row, stop = one_run(pid, k, kind)
                append_row(row)
                ctx["n_this"] += 1
                ev("[%s] %s r%02d %s α_m3=%s I_plat=%s cnvr=%s%s" % (label, pid, k, kind, row.get("alpha_I_m3", ""),
                   row.get("I_plat_A", ""), row.get("cnvr_frac", ""), (" ERR " + row["error"]) if row.get("error") else ""))
                if stop == "soft":
                    ctx["safe_off"]()
                    soft += 1
                    ev("lỗi mềm %d liên tiếp: %s" % (soft, row.get("error")))
                    stop = "3 lỗi mềm liên tiếp" if soft >= 3 else None
                else:
                    soft = 0
                if stop:
                    ctx["safe_off"]()
                    write_status(phase="stopped:" + stop)
                    raise StopCampaign(stop)
                if a.max_runs and ctx["n_this"] >= a.max_runs:
                    ctx["safe_off"](); write_status(phase="paused:max-runs")
                    raise StopCampaign("max-runs")
    write_status(phase="complete")
    ev("[%s] XONG: %d run" % (label, len(done)))


class StopCampaign(Exception):
    pass


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", default="COM10")
    ap.add_argument("--out", default="P2/e1b")
    ap.add_argument("--seed", type=int, default=23)
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--phase", default="all", choices=["all", "tr", "char", "fit", "grid"])
    ap.add_argument("--off-s", type=float, default=10.0)
    ap.add_argument("--plat-s", type=float, default=10.0)
    ap.add_argument("--train-s", type=float, default=60.0)
    ap.add_argument("--r-ohm", type=float, default=33.4)
    ap.add_argument("--v-load", type=float, default=4.70)
    ap.add_argument("--r-shunt", type=float, default=0.100)
    ap.add_argument("--tr-s", type=float, default=1800.0)
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--no-lock", action="store_true", help="CHỈ với --simulate: bỏ kiểm hash (thử trước khi băm)")
    ap.add_argument("--no-git", action="store_true")
    ap.add_argument("--grid-final", default=str(GRID_FINAL))
    ap.add_argument("--max-runs", type=int, default=0)
    ap.add_argument("--procs", type=int, default=3)
    a = ap.parse_args()
    if a.no_lock and not a.simulate:
        print("--no-lock chỉ dùng với --simulate"); return 9
    out = (ROOT / a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    ev_p, top_p = out / "events.log", out / "status.json"
    session = time.strftime("%Y%m%dT%H%M%S")

    def ev(msg):
        line = "%s  %s" % (now(), msg)
        print(line, flush=True)
        def _w():
            with open(ev_p, "a", encoding="utf-8") as f:
                f.write(line + "\n")
        retry(_w, swallow=True)

    def top_status(label, phase, cur=None, valid=None, target=None):
        st = dict(session=session, updated=now(), stage=label, phase=phase, current=cur, valid=valid, target=target, simulate=a.simulate)
        write_json_atomic(top_p, st)

    ev("== phiên %s, pha %s%s" % (session, a.phase, " (MÔ PHỎNG)" if a.simulate else ""))
    if not a.no_lock:
        if not CODE_LOCK.exists():
            ev("!! thiếu %s — chưa băm PREREG v1, DỪNG" % CODE_LOCK); top_status("lock", "stopped:no-code-lock"); return 7
        bad = check_lock(CODE_LOCK)
        if bad:
            ev("!! code/PREREG lệch hash: %s — DỪNG" % bad); top_status("lock", "stopped:code-hash"); return 7
        ev("code lock khớp (%s)" % CODE_LOCK.name)
    ctx = dict(args=a, ev=ev, session=session, top_status=top_status, n_this=0, rig=None)

    def safe_off():
        if ctx.get("rig") is not None:
            try:
                ctx["rig"].off()
            except Exception:
                pass

    ctx["safe_off"] = safe_off
    py = sys.executable

    def open_rig():
        if a.simulate or ctx.get("rig") is not None:
            return
        rig = bp.PulseRig(a.port)
        rc = bp.check_rig(rig)
        meter = CapMeter(bp.RigIna219Meter(rig, a.r_shunt))
        ctx.update(rig=rig, meter=meter, cfg=dict(p_on=a.v_load ** 2 / a.r_ohm, p_base=0.0, off_s=a.off_s, plat_s=a.plat_s,
                   train_s=a.train_s, meter=meter, t_sh_us=rc["t_sh_us"], t_bus_us=rc["t_bus_us"],
                   N_win=lambda span_ms: max(1, int(round(span_ms * 1000 / (rc["t_sh_us"] + rc["t_bus_us"]))))))
        ev("rig OK: %s" % rc)

    def close_rig():
        if ctx.get("rig") is not None:
            safe_off()
            try:
                ctx["rig"].s.close()
            except Exception:
                pass
            ctx["rig"] = None
            ev("đóng cổng COM (board tự chốt tải OFF theo watchdog)")

    try:
        phases = ["tr", "char", "fit", "grid"] if a.phase == "all" else [a.phase]
        trj = out / "tr" / "tr_allan.json"
        # ── tr ──
        if "tr" in phases:
            if trj.exists():
                ev("tr: đã có %s — bỏ qua" % trj)
            elif a.simulate:
                trj.parent.mkdir(parents=True, exist_ok=True)
                trj.write_text(json.dumps(dict(period=dict(Tr_us=133278.0, se_Tr_us=0.005), simulated=True)), encoding="utf-8")
            else:
                top_status("tr", "measure-tr")
                ev("measure-tr %d s -> %s" % (a.tr_s, trj.parent))
                rc = subprocess.run([py, str(HERE / "b2_ratio_protocol.py"), "--pulse-port", a.port, "--measure-tr", str(a.tr_s),
                                     "--out", str(trj.parent)], capture_output=True, text=True, encoding="utf-8")
                (trj.parent / "measure_tr_stdout.log").write_text(rc.stdout + "\n" + rc.stderr, encoding="utf-8")
                if rc.returncode != 0 or not trj.exists():
                    ev("!! measure-tr lỗi (exit %d) — DỪNG" % rc.returncode); top_status("tr", "stopped:measure-tr"); return 2
            ev("tr: T_r = %.3f µs" % json.load(open(trj, encoding="utf-8"))["period"]["Tr_us"])
        if not trj.exists():
            ev("!! chưa có T_r phiên — DỪNG"); return 2
        ctx["Tr"] = json.load(open(trj, encoding="utf-8"))["period"]["Tr_us"]
        # ── char ──
        char_grid = out / "E1B_CHAR_GRID.csv"
        if "char" in phases:
            if not char_grid.exists():
                subprocess.run([py, str(HERE / "e1b" / "mini_grid.py"), "--finalize", "--char-only", "--tr-json", str(trj),
                                "--out-char", str(char_grid)], check=True)
            open_rig()
            run_grid(ctx, char_grid, out / "char", "char")
        # ── fit ──
        fp, bands, lock = out / "floor_params.json", out / "mini_bands.json", out / "params_lock.json"
        if "fit" in phases:
            if lock.exists():
                ev("fit: đã có %s — bỏ qua" % lock.name)
            else:
                close_rig()
                top_status("fit", "char_fit")
                rc = subprocess.run([py, str(HERE / "e1b" / "char_fit.py"), "--char-dir", str(out / "char"), "--grid", str(char_grid),
                                     "--out", str(fp), "--seed", str(a.seed)], capture_output=True, text=True, encoding="utf-8")
                (out / "char_fit.log").write_text(rc.stdout + "\n" + rc.stderr, encoding="utf-8")
                ev("char_fit: %s" % rc.stdout.strip().replace("\n", " | ")[-400:])
                if rc.returncode != 0:
                    ev("!! CHAR KHÔNG HỢP LỆ (exit %d) — DỪNG, không chạy lưới (CP2c2 QĐ 5)" % rc.returncode)
                    top_status("fit", "stopped:char-invalid"); return 6
                top_status("fit", "mini_grid finalize (MC)")
                rc = subprocess.run([py, str(HERE / "e1b" / "mini_grid.py"), "--finalize", "--tr-json", str(trj), "--params", str(fp),
                                     "--out-grid", a.grid_final, "--out-json", str(bands), "--seed", str(a.seed), "--procs", str(a.procs)],
                                    capture_output=True, text=True, encoding="utf-8")
                (out / "mini_grid.log").write_text(rc.stdout + "\n" + rc.stderr, encoding="utf-8")
                if rc.returncode == 3:
                    ev("!! P(đạt | nền hằng số) > 0,10 sau CHAR — DỪNG, báo anh"); top_status("fit", "stopped:power"); return 6
                if rc.returncode != 0:
                    ev("!! mini_grid lỗi (exit %d) — DỪNG" % rc.returncode); top_status("fit", "stopped:mini_grid"); return 6
                files = [trj, fp, Path(a.grid_final), bands, char_grid]
                lk = dict(created=now(), files={str(Path(f).resolve().relative_to(ROOT)).replace("\\", "/"): sha(f) for f in files})
                lock.write_text(json.dumps(lk, indent=1, ensure_ascii=False), encoding="utf-8")
                (ROOT / "prereg" / "E1B_MINI_PARAMS.sha256").write_text(
                    "".join("%s  %s\n" % (h, p) for p, h in lk["files"].items()) + "%s  %s\n" % (sha(lock), str(lock.relative_to(ROOT)).replace("\\", "/")),
                    encoding="utf-8") if not a.simulate else None
                ev("params_lock: %s" % json.dumps(lk["files"]))
                if not a.simulate and not a.no_git:
                    try:
                        for f in files + [lock, ROOT / "prereg" / "E1B_MINI_PARAMS.sha256"]:
                            dst = REPO / Path(f).resolve().relative_to(ROOT)
                            dst.parent.mkdir(parents=True, exist_ok=True)
                            shutil.copy2(f, dst)
                        g = lambda *c: subprocess.run(["git", "-C", str(REPO), *c], capture_output=True, text=True)
                        g("add", "-A")
                        g("commit", "-q", "-m", "mini-E1b: CHAR params + final grid locked before first test cell (job)\n\n"
                          "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>")
                        r = g("tag", "prereg-e1b-mini-v1-params")
                        ev("git tag prereg-e1b-mini-v1-params: %s" % ("ok" if r.returncode == 0 else r.stderr.strip()))
                    except Exception as e:
                        ev("git lỗi (hash vẫn là căn cứ): %s" % e)
        # ── grid ──
        if "grid" in phases:
            if not lock.exists():
                ev("!! chưa có params_lock.json — từ chối chạy lưới"); top_status("grid", "stopped:no-params"); return 8
            lk = json.load(open(lock, encoding="utf-8"))
            bad = [p for p, h in lk["files"].items() if not (ROOT / p).exists() or sha(ROOT / p) != h]
            if bad:
                ev("!! floor_params/lưới lệch hash: %s — từ chối chạy lưới" % bad); top_status("grid", "stopped:params-hash"); return 8
            if not json.load(open(fp, encoding="utf-8")).get("valid"):
                ev("!! floor_params không hợp lệ — từ chối"); return 8
            open_rig()
            run_grid(ctx, Path(a.grid_final), out / "grid", "grid")
            safe_off()
            top_status("grid", "complete")
            ev("== mini-E1b XONG")
        close_rig()
        return 0
    except StopCampaign as e:
        safe_off(); close_rig()
        ev("!! DỪNG AN TOÀN: %s (tải OFF). Chạy lại đúng lệnh cũ để tiếp tục." % e)
        return 0 if str(e) == "max-runs" else 3
    except KeyboardInterrupt:
        safe_off(); top_status("?", "stopped:ctrl-c"); ev("!! Ctrl-C — tải OFF; chạy lại lệnh cũ để tiếp tục"); return 4
    except Exception:
        safe_off(); top_status("?", "stopped:exception"); ev("!! lỗi điều phối:\n" + traceback.format_exc()); return 5


if __name__ == "__main__":
    sys.exit(main())
