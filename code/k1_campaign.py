#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k1_campaign.py — Đề tài 22, P2E: chạy K1 (đổi κ bằng INACFG, không nạp firmware) theo PREREG prereg-k1-v1.

Bản mới của e1b_campaign.py (không sửa file đó). Khác biệt:
  * cấu hình INA219 là tham số: mỗi khối cấu hình đặt bằng `INACFG <hex>` và ĐỌC LẠI; luật POR = cfg đọc lại ≠ cfg đã đặt
    (kiểm sau mỗi run qua CONFIG); t_sh/t_bus của host lấy từ phản hồi INACFG;
  * pha tr: đo T_r RIÊNG từng cấu hình (mặc định 900 s; vòng MDUMP 100 s < ring 2048 × 66,7 ms) → <out>/tr/;
    κ thật suy từ T_r đo (k1_lib.kappa_from_tr), không lấy danh định;
  * pha design: k1_grid.py --finalize (hình học theo T_r đo, công suất); công suất không đạt ⇒ DỪNG; khoá tham số
    (params_lock.json, prereg/K1_PARAMS.sha256, commit + tag local `prereg-k1-v1-params`);
  * pha grid: 3 khối cấu hình theo thứ tự 0x3FEF, 0x3FFF, 0x387F; thứ tự ô ngẫu nhiên trong khối (seed 24); 30 run/ô,
    luật loại k1_lib.classify_cell_k1 (§10 E1 + POR theo cfg đặt + I_plat 3 %), bù ≤ 3 run/ô;
  * KẾT THÚC (xong, dừng an toàn, lỗi, Ctrl-C): đặt lại 0x3FFF và đọc lại xác nhận; ghi vào events.log.
  * --dry: thử khô ~5 phút: từng cấu hình đặt + đọc lại, đo T_r 60 s, kiểm nhãn CNVR đúng nhịp; trả 0x3FFF.
--simulate: không mở COM; bộ giả lập nhận κ của cấu hình (cửa sổ shunt κ·T_r), dòng chữ nhật, lượng tử 0,1 mA.

Lệnh K1: python code/k1_campaign.py --port COM10 --out P2/k1 --seed 24 --r-ohm 33.4 --v-load 4.70
"""
import argparse
import csv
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
sys.path.insert(0, str(HERE / "k1"))
import b2_ratio_protocol as bp  # noqa: E402
import e1_host  # noqa: E402
import e1_campaign as EC  # noqa: E402
import e1b_campaign as EB  # noqa: E402
import k1_lib as KL  # noqa: E402

FIELDS, CapMeter, cnvr_check, now = EC.FIELDS, EC.CapMeter, EC.cnvr_check, EC.now
retry, write_json_atomic, sha, check_lock = EB.retry, EB.write_json_atomic, EB.sha, EB.check_lock
MAX_MAKEUP, T_MAX_C = EC.MAX_MAKEUP, EC.T_MAX_C
CODE_LOCK = ROOT / "prereg" / "K1_CODE.sha256"
GRID_FINAL = ROOT / "P2" / "K1_GRID.csv"
REPO = Path(r"D:\Repos\shunt-monitor-uncertainty")


class StopCampaign(Exception):
    pass


# ───────────────────────── giả lập ─────────────────────────
class SimK1:
    I_ON, I_OFF = 127.0, -0.1

    def __init__(self, seed):
        self.rng = np.random.default_rng(seed + 1000)
        self.cfg = KL.CFG_STD
        t128 = 66640.56 * 1.00001
        self.tr = {"0x3FFF": 2 * t128, "0x3FEF": t128 * (17020 + 68100) / 68100, "0x387F": t128 * (68100 + 84) / 68100}

    def set_cfg(self, cfg):
        self.cfg = cfg
        sh, bus = KL.NOMINAL[cfg]
        return cfg, int(sh), int(bus)

    def measure_tr(self, seconds):
        Tr = self.tr[self.cfg]
        n = int(seconds * 1e6 / Tr)
        t = 1e6 + np.arange(n) * Tr + self.rng.normal(0, 300, n)
        return e1_host.cnvr_period(t), t

    def run(self, g):
        rng = self.rng
        cfg = g["cfg"]
        kap = KL.kappa_nominal(cfg)
        w = round(float(g["w_ms"]) * 1e3); gap = float(g["gap_us"]); n = int(g["n_pulses"]); P = w + gap
        Tr = self.tr[cfg] * (1 + rng.normal(0, 5e-5))
        t0 = 3.4e6 + rng.uniform(0, 2e5)
        t1 = t0 + (n - 1) * P + w
        ion = self.I_ON * (1 + rng.normal(0, 0.002))
        phi = rng.uniform(0, Tr)
        s = phi + np.arange(int((t1 + 0.5e6) / Tr) + 1) * Tr
        Tc = kap * Tr
        sh_nom, bus_nom = KL.NOMINAL[cfg]
        tlab = s + Tc + bus_nom + 1250 + rng.normal(0, 320, s.size)

        def cum_train(x):
            u = np.clip(x - t0, 0, None); q = np.minimum(np.floor(u / P), n - 1)
            return q * w + np.minimum(u - q * P, w)

        def cum_plat(x):
            return np.clip(x, t0 - 10.56e6, t0 - 0.56e6) - (t0 - 10.56e6)

        frac = (cum_train(s + Tc) - cum_train(s) + cum_plat(s + Tc) - cum_plat(s)) / Tc
        sig = 0.0289 * (2.0 if cfg == "0x3FEF" else 1.0)
        raw_sh = np.round((self.I_OFF + (ion - self.I_OFF) * frac + rng.normal(0, sig, s.size)) / 0.1).astype(int)
        I = raw_sh * 0.1
        raw_bus = np.where(frac > 0.5, 9010, 10130)
        per = e1_host.cnvr_period(tlab)
        al = e1_host.alpha_I_m3(tlab, I, self.I_OFF, ion, t0, t1, n * w, per["Tr_us"], sh_nom, bus_nom)["alpha_I"]
        row = dict(w_ms=w / 1e3, D_pct=100 * w / P, n_pulse=n, gap_ms=gap / 1e3, D_meas=n * w / (t1 - t0), P_off_W=self.I_OFF * 5.064e-3,
                   P_plat_W=ion * 4.504e-3, P_train_W="", alpha=al, alpha_I_m3=round(al, 7), alpha_I_mwin=al, alpha_P_mwin=al,
                   n_windows_m3=int(s.size), Tr_us=per["Tr_us"], se_Tr_us=per["se_Tr_us"], cnvr_jitter_us=per["jitter_rms_us"],
                   P_us=P, rho=Tr / P, K="", res_a="", res_b="", K_b_stop="", sd_pred_m2_run="", T_plat_C="31.5",
                   T_train_C="31.6", n_off=int(10e6 / Tr), n_in_plat=int(10e6 / Tr) - 2, n_span_plat=int(10e6 / Tr),
                   n_in_train=int((t1 - t0) / Tr) - 2, n_span_train=int((t1 - t0) / Tr), Vbus_plat_V=4.504, I_plat_A=ion / 1e3)
        return row, (tlab, raw_bus, raw_sh, I), dict(t0_us=t0, t1_us=t1)


# ───────────────────────── rig: cấu hình INA219 ─────────────────────────
def set_cfg(ctx, cfg):
    """INACFG + đọc lại. Trả (readback, t_sh_us, t_bus_us); readback ≠ cfg ⇒ StopCampaign."""
    if ctx["args"].simulate:
        rb, sh, bus = ctx["sim"].set_cfg(cfg)
    else:
        r = ctx["rig"].cmd("INACFG %s" % cfg[2:], "OK,inacfg", timeout=10).split(",")
        rb, sh, bus = r[2], int(r[3]), int(r[4])
        f = ctx["rig"].config().split(",")
        if f[11].upper() != cfg.upper() or f[10] != "1":
            raise StopCampaign("CONFIG sau INACFG: ina_ok=%s cfg=%s ≠ %s" % (f[10], f[11], cfg))
    if rb.upper() != cfg.upper():
        raise StopCampaign("INACFG %s đọc lại %s" % (cfg, rb))
    ctx["cfg_set"] = cfg
    if ctx.get("cfg") is not None:
        ctx["cfg"]["t_sh_us"], ctx["cfg"]["t_bus_us"] = sh, bus
        ctx["cfg"]["N_win"] = lambda span_ms, s=sh, b=bus: max(1, int(round(span_ms * 1000 / (s + b))))
    ctx["ev"]("INACFG %s: đọc lại %s, t_sh %d µs, t_bus %d µs" % (cfg, rb, sh, bus))
    return rb, sh, bus


def measure_tr_open(ctx, seconds, chunk=100.0):
    """Đo T_r bằng nhãn CNVR (cổng đang mở). Vòng MDUMP `chunk` s < dung lượng ring ở T_r ngắn nhất (2048 × 66,7 ms)."""
    if ctx["args"].simulate:
        return ctx["sim"].measure_tr(seconds)
    rig, meter = ctx["rig"], ctx["meter"]
    rig.off()
    # P2E_DEVIATIONS E-6: ring còn nhãn của cấu hình TRƯỚC INACFG; khúc đầu (+2 s lề) kéo chúng vào. Chờ ổn định 3 s,
    # lấy nhãn mới nhất làm mốc, chỉ giữ nhãn SAU mốc.
    rig.keepalive_wait(3.0)
    t_b, _, _, _ = meter.mdump(1500)
    ts, last = [], (float(t_b[-1]) if len(t_b) else -1.0)
    t_end = time.monotonic() + seconds
    while time.monotonic() < t_end:
        c = min(chunk, max(1.0, t_end - time.monotonic()))
        rig.keepalive_wait(c)
        t, _, _, _ = meter.mdump(c * 1000 + 2000)
        new = t[t > last]
        ts.extend(new.tolist())
        if len(new):
            last = float(new[-1])
    t = np.array(sorted(set(ts)))
    return e1_host.cnvr_period(t), t


def restore_std(ctx):
    """Trả cấu hình về 0x3FFF và đọc lại; ghi kết quả. Không ném lỗi."""
    try:
        if ctx["args"].simulate:
            rb = ctx["sim"].set_cfg(KL.CFG_STD)[0]
            ctx["ev"]("KẾT THÚC: cấu hình trả về %s (giả lập)" % rb)
            return True
        if ctx.get("rig") is None:
            ctx["open_rig"]()
        ctx["rig"].off()
        r = ctx["rig"].cmd("INACFG %s" % KL.CFG_STD[2:], "OK,inacfg", timeout=10).split(",")
        f = ctx["rig"].config().split(",")
        ok = r[2].upper() == KL.CFG_STD.upper() and f[11].upper() == KL.CFG_STD.upper()
        ctx["ev"]("KẾT THÚC: INACFG 3FFF đọc lại %s; CONFIG cfg=%s ina_ok=%s ⇒ %s" % (r[2], f[11], f[10], "ĐÃ VỀ 0x3FFF" if ok else "!! CHƯA VỀ"))
        return ok
    except Exception as e:
        ctx["ev"]("!! không trả được cấu hình về 0x3FFF: %s" % e)
        return False


# ───────────────────────── một khối cấu hình ─────────────────────────
def run_block(ctx, grid_rows, cfg, outdir):
    a, ev = ctx["args"], ctx["ev"]
    (outdir / "raw").mkdir(parents=True, exist_ok=True)
    runs_csv = outdir / "runs.csv"
    rows_b = [r for r in grid_rows if r["cfg"] == cfg]
    gmap = {r["point_id"]: r for r in rows_b}
    order = [r["point_id"] for r in rows_b]
    random.Random("%d-%s" % (a.seed, cfg)).shuffle(order)
    done = list(csv.DictReader(open(runs_csv, encoding="utf-8"))) if runs_csv.exists() else []
    session = ctx["session"]

    def by_cell(pid):
        return [r for r in done if r["point_id"] == pid]

    def need(pid):
        rr = by_cell(pid)
        v, x = KL.classify_cell_k1(rr, cfg)
        n_main = len([r for r in rr if r.get("kind") == "main"])
        n_mk = len([r for r in rr if r.get("kind") == "makeup"])
        return n_main < a.reps or (len(v) < a.reps and n_mk < MAX_MAKEUP and n_mk < len(x))

    if not any(need(p) for p in order):
        ev("[%s] khối đã xong — bỏ qua" % cfg)
        return
    set_cfg(ctx, cfg)

    def status(cur=None, phase="run"):
        tv = 0
        cells = {}
        for r in grid_rows:
            rr = [x for x in (list(csv.DictReader(open(runs_csv, encoding="utf-8"))) if runs_csv.exists() else []) if x["point_id"] == r["point_id"]]
            v, xx = KL.classify_cell_k1(rr, r["cfg"]) if rr else ([], [])
            cells[r["point_id"]] = dict(attempts=len(rr), valid=len(v), excluded=len(xx))
            tv += len(v)
        st = dict(session=session, updated=now(), phase=phase, block=cfg, current=cur, cells=cells, valid_total=tv,
                  target_total=a.reps * len(grid_rows), simulate=a.simulate)
        write_json_atomic(outdir / "status.json", st)
        ctx["top_status"]("grid", phase, cur, tv, a.reps * len(grid_rows))

    def append_row(row):
        unknown = [k for k in row if k not in FIELDS]
        if unknown:
            raise RuntimeError("cột lạ %s" % unknown)
        new = not runs_csv.exists()

        def _w():
            with open(runs_csv, "a", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=FIELDS)
                if new:
                    w.writeheader()
                w.writerow({k: ("" if row.get(k) is None else row.get(k)) for k in FIELDS})
        retry(_w)
        done.append({k: ("" if row.get(k) is None else str(row.get(k))) for k in FIELDS})

    rig, meter, rcfg = ctx.get("rig"), ctx.get("meter"), ctx.get("cfg")

    def one_run(pid, k, kind):
        g = gmap[pid]
        w_ms, gap_us, n_lock = float(g["w_ms"]), int(g["gap_us"]), int(g["n_pulses"])
        d_pct = float(g["D_actual_pct"])
        base = dict(point_id=pid, run=k, kind=kind, session=session, started=now(), error="")
        tag = "%s_r%02d" % (pid, k)
        try:
            if a.simulate:
                row, md, win = ctx["sim"].run(g)
                ina_ok, ina_cfg, temps = 1, ctx["sim"].cfg, [31.5]
            else:
                meter.reset()
                _, rr = bp.run_point(rig, bp.INA219_B1, w_ms, d_pct, 1, rcfg, sim_rng=None, gap_us=gap_us, n_lock=n_lock)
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
            cc = cnvr_check(t_us, win.get("t0_us", 0), win.get("t1_us", 0), float(row.get("Tr_us") or g["Tr_us"]))
            base.update(row)
            base.update(ina_ok=ina_ok, ina_cfg=ina_cfg, T_after_C=";".join("%.3f" % x for x in temps),
                        t0_us=win.get("t0_us", ""), t1_us=win.get("t1_us", ""),
                        cnvr_n=cc["n_labels"], cnvr_frac=round(cc["frac"], 4), cnvr_max_gap_Tr=round(cc["max_gap_Tr"], 3),
                        cnvr_bad=int(cc["bad"]), finished=now())
            stop = None
            if str(ina_ok) != "1" or str(ina_cfg).upper() != cfg.upper():
                stop = "INA mất/POR (ina_ok=%s cfg=%s, đặt %s)" % (ina_ok, ina_cfg, cfg)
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
                valid, exc = KL.classify_cell_k1(rr, cfg)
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
                status(cur=dict(point_id=pid, run=k, kind=kind, started=now()), phase=phase)
                row, stop = one_run(pid, k, kind)
                append_row(row)
                ctx["n_this"] += 1
                ev("[%s] %s r%02d %s α_m3=%s I_plat=%s cnvr=%s cfg=%s%s" % (cfg, pid, k, kind, row.get("alpha_I_m3", ""),
                   row.get("I_plat_A", ""), row.get("cnvr_frac", ""), row.get("ina_cfg", ""), (" ERR " + row["error"]) if row.get("error") else ""))
                if stop == "soft":
                    ctx["safe_off"]()
                    soft += 1
                    ev("lỗi mềm %d liên tiếp: %s" % (soft, row.get("error")))
                    stop = "3 lỗi mềm liên tiếp" if soft >= 3 else None
                else:
                    soft = 0
                if stop:
                    ctx["safe_off"]()
                    status(phase="stopped:" + stop)
                    raise StopCampaign(stop)
                if a.max_runs and ctx["n_this"] >= a.max_runs:
                    ctx["safe_off"](); status(phase="paused:max-runs")
                    raise StopCampaign("max-runs")
    status(phase="block-complete:" + cfg)
    ev("[%s] khối XONG" % cfg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", default="COM10")
    ap.add_argument("--out", default="P2/k1")
    ap.add_argument("--seed", type=int, default=24)
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--phase", default="all", choices=["all", "tr", "design", "grid"])
    ap.add_argument("--off-s", type=float, default=10.0)
    ap.add_argument("--plat-s", type=float, default=10.0)
    ap.add_argument("--train-s", type=float, default=60.0)
    ap.add_argument("--r-ohm", type=float, default=33.4)
    ap.add_argument("--v-load", type=float, default=4.70)
    ap.add_argument("--r-shunt", type=float, default=0.100)
    ap.add_argument("--tr-s", type=float, default=900.0)
    ap.add_argument("--dry", action="store_true", help="thử khô ~5 phút rồi thoát")
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--no-lock", action="store_true")
    ap.add_argument("--no-git", action="store_true")
    ap.add_argument("--grid-final", default=str(GRID_FINAL))
    ap.add_argument("--max-runs", type=int, default=0)
    a = ap.parse_args()
    if a.no_lock and not a.simulate:
        print("--no-lock chỉ dùng với --simulate"); return 9
    out = (ROOT / a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    ev_p, top_p = out / ("dry_events.log" if a.dry else "events.log"), out / "status.json"
    session = time.strftime("%Y%m%dT%H%M%S")

    def ev(msg):
        line = "%s  %s" % (now(), msg)
        print(line, flush=True)

        def _w():
            with open(ev_p, "a", encoding="utf-8") as f:
                f.write(line + "\n")
        retry(_w, swallow=True)

    def top_status(label, phase, cur=None, valid=None, target=None):
        write_json_atomic(top_p, dict(session=session, updated=now(), stage=label, phase=phase, current=cur, valid=valid,
                                      target=target, simulate=a.simulate))

    ev("== phiên %s, %s%s" % (session, "THỬ KHÔ" if a.dry else "pha " + a.phase, " (MÔ PHỎNG)" if a.simulate else ""))
    ctx = dict(args=a, ev=ev, session=session, top_status=top_status, n_this=0, rig=None, cfg=None,
               sim=SimK1(a.seed) if a.simulate else None)
    if not a.no_lock and not a.dry:
        if not CODE_LOCK.exists():
            ev("!! thiếu %s — chưa băm PREREG K1, DỪNG" % CODE_LOCK); top_status("lock", "stopped:no-code-lock"); return 7
        bad = check_lock(CODE_LOCK)
        if bad:
            ev("!! code/PREREG lệch hash: %s — DỪNG" % bad); top_status("lock", "stopped:code-hash"); return 7
        ev("code lock khớp (%s)" % CODE_LOCK.name)

    def safe_off():
        if ctx.get("rig") is not None:
            try:
                ctx["rig"].off()
            except Exception:
                pass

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

    ctx.update(safe_off=safe_off, open_rig=open_rig)
    py = sys.executable
    try:
        open_rig()
        # ── thử khô ──
        if a.dry:
            rep = {}
            for cfg in KL.CFGS:
                set_cfg(ctx, cfg)
                per, t = measure_tr_open(ctx, 60.0, chunk=30.0)
                d = np.diff(t)
                rep[cfg] = dict(Tr_us=per["Tr_us"], jitter_rms_us=per["jitter_rms_us"], missed=per["missed"], n=per["n"],
                                kappa_nom=KL.kappa_nominal(cfg), max_gap_Tr=float(d.max() / per["Tr_us"]) if d.size else None)
                ok = per["missed"] <= 1 and per["jitter_rms_us"] < 3000 and per["n"] >= 0.95 * 60e6 / per["Tr_us"]
                rep[cfg]["ok"] = bool(ok)
                ev("thử khô %s: T_r %.2f µs, jitter %.0f µs, thiếu %d, n %d ⇒ %s" % (cfg, per["Tr_us"], per["jitter_rms_us"], per["missed"],
                                                                                   per["n"], "OK" if ok else "LỖI"))
            back = restore_std(ctx)
            rep["restored_3FFF"] = back
            (out / "dry_run.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")
            close_rig()
            allok = back and all(rep[c]["ok"] for c in KL.CFGS)
            ev("== THỬ KHÔ %s" % ("ĐẠT" if allok else "KHÔNG ĐẠT"))
            return 0 if allok else 10
        phases = ["tr", "design", "grid"] if a.phase == "all" else [a.phase]
        tr_all = out / "tr" / "tr_all.json"
        # ── tr ──
        if "tr" in phases:
            (out / "tr").mkdir(parents=True, exist_ok=True)
            res = json.load(open(tr_all, encoding="utf-8")) if tr_all.exists() else {}
            for cfg in KL.CFGS:
                if cfg in res:
                    continue
                set_cfg(ctx, cfg)
                top_status("tr", "measure-tr %s" % cfg)
                ev("đo T_r %s trong %d s" % (cfg, a.tr_s))
                per, t = measure_tr_open(ctx, a.tr_s)
                res[cfg] = dict(per, allan=e1_host.allan_tr(t)["points"] if t.size > 100 else [], seconds=a.tr_s)
                tr_all.write_text(json.dumps(res, indent=1), encoding="utf-8")
                ev("T_r %s = %.3f µs (se %.4f, jitter %.0f µs, thiếu %d)" % (cfg, per["Tr_us"], per["se_Tr_us"], per["jitter_rms_us"], per["missed"]))
            kap = KL.kappa_from_tr({c: res[c]["Tr_us"] for c in KL.CFGS})
            ev("κ đo: %s" % {c: (round(v[0], 6), round(v[1], 6)) for c, v in kap.items()})
        # ── design + khoá ──
        bands, lock = out / "k1_bands.json", out / "params_lock.json"
        if "design" in phases:
            if lock.exists():
                ev("design: đã có %s — bỏ qua" % lock.name)
            else:
                top_status("design", "k1_grid finalize")
                rc = subprocess.run([py, str(HERE / "k1" / "k1_grid.py"), "--finalize", "--tr-json", str(tr_all), "--out-grid", a.grid_final,
                                     "--out-json", str(bands), "--seed", str(a.seed)], capture_output=True, text=True, encoding="utf-8")
                (out / "k1_grid.log").write_text(rc.stdout + "\n" + rc.stderr, encoding="utf-8")
                ev("k1_grid: %s" % rc.stdout.strip().replace("\n", " | ")[-600:])
                if rc.returncode == 3:
                    ev("!! công suất K1 không đạt sau khi đo T_r — DỪNG, báo anh"); top_status("design", "stopped:power")
                    restore_std(ctx); close_rig(); return 6
                if rc.returncode != 0:
                    ev("!! k1_grid lỗi (exit %d) — DỪNG" % rc.returncode); top_status("design", "stopped:k1_grid")
                    restore_std(ctx); close_rig(); return 6
                files = [tr_all, Path(a.grid_final), bands]
                lk = dict(created=now(), files={str(Path(f).resolve().relative_to(ROOT)).replace("\\", "/"): sha(f) for f in files})
                lock.write_text(json.dumps(lk, indent=1, ensure_ascii=False), encoding="utf-8")
                if not a.simulate:
                    with open(ROOT / "prereg" / "K1_PARAMS.sha256", "w", encoding="utf-8", newline="\n") as fh:
                        fh.write("".join("%s  %s\n" % (h, p) for p, h in lk["files"].items()))
                        fh.write("%s  %s\n" % (sha(lock), str(lock.relative_to(ROOT)).replace("\\", "/")))
                ev("params_lock: %s" % json.dumps(lk["files"]))
                if not a.simulate and not a.no_git:
                    try:
                        for f in files + [lock, ROOT / "prereg" / "K1_PARAMS.sha256"]:
                            dst = REPO / Path(f).resolve().relative_to(ROOT)
                            dst.parent.mkdir(parents=True, exist_ok=True)
                            shutil.copy2(f, dst)
                        g = lambda *c: subprocess.run(["git", "-C", str(REPO), *c], capture_output=True, text=True)
                        g("add", "-A")
                        g("commit", "-q", "-m", "K1: measured T_r per config, final grid and power locked before first run (job)\n\n"
                          "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>")
                        r = g("tag", "prereg-k1-v1-params")
                        ev("git tag prereg-k1-v1-params: %s" % ("ok" if r.returncode == 0 else r.stderr.strip()))
                    except Exception as e:
                        ev("git lỗi (hash vẫn là căn cứ): %s" % e)
        # ── grid ──
        if "grid" in phases:
            if not lock.exists():
                ev("!! chưa có params_lock.json — từ chối chạy lưới"); top_status("grid", "stopped:no-params"); restore_std(ctx); return 8
            lk = json.load(open(lock, encoding="utf-8"))
            bad = [p for p, h in lk["files"].items() if not (ROOT / p).exists() or sha(ROOT / p) != h]
            if bad:
                ev("!! tham số K1 lệch hash: %s — từ chối" % bad); top_status("grid", "stopped:params-hash"); restore_std(ctx); return 8
            grid_rows = list(csv.DictReader(open(a.grid_final, encoding="utf-8")))
            for cfg in KL.CFGS:
                run_block(ctx, grid_rows, cfg, out / "grid")
            safe_off()
            top_status("grid", "complete")
            ev("[grid] XONG")
        restore_std(ctx)
        ev("== K1 XONG")
        close_rig()
        return 0
    except StopCampaign as e:
        safe_off(); restore_std(ctx); close_rig()
        ev("!! DỪNG AN TOÀN: %s (tải OFF). Chạy lại đúng lệnh cũ để tiếp tục." % e)
        return 0 if str(e) == "max-runs" else 3
    except KeyboardInterrupt:
        safe_off(); restore_std(ctx); top_status("?", "stopped:ctrl-c"); ev("!! Ctrl-C — tải OFF; chạy lại lệnh cũ để tiếp tục"); return 4
    except Exception:
        safe_off(); top_status("?", "stopped:exception"); ev("!! lỗi điều phối:\n" + traceback.format_exc()); restore_std(ctx); return 5


if __name__ == "__main__":
    sys.exit(main())
