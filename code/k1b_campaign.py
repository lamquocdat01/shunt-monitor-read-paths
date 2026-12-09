#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k1b_campaign.py — Đề tài 22, P3R: pilot K1b (κ ≈ 1, 0x387F) theo PREREG prereg-k1b-v1. Không nạp firmware; chỉ INACFG.

Dùng lại k1_campaign (set_cfg, restore_std, run_block, measure_tr_open) — không sửa file đó.
Pha:
  grid   8 ô × 15 run (P3/k1b/K1B_GRID.csv, khoá trước khi chạy), thứ tự ô ngẫu nhiên seed 25, luật loại K1, bù ≤ 3 run/ô;
  itrace (≤ 10 phút, chỉ mô tả): đo trực tiếp I(t) bằng lấy mẫu thời gian tương đương; shunt-only 9 bit 0x3805
         (dự phòng 0x3807 nếu tốc độ nhãn < 150/s); PLATEAU 3 s + chuỗi TRAIN ngắn w = 13 ms và 60 ms; MDUMP sau mỗi train.
  KẾT THÚC (xong / dừng an toàn / lỗi / Ctrl-C): INACFG 3FFF + đọc lại.
--dry: thử khô ~3 phút: đặt 0x387F + đọc lại, đo T_r 40 s, 1 run ngắn (w 13 ms, 6 s train), dò chế độ itrace 3 s, trả 0x3FFF.
--simulate: không mở COM; giả lập κ ≈ 1 có điện tích thừa q0 mỗi xung (vọt mũ a·e^(−t/τ)).

Lệnh K1b: python code/k1b_campaign.py --port COM10 --out P3/k1b --seed 25 --reps 15
"""
import argparse
import csv
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "k1"))
sys.path.insert(0, str(HERE / "k1b"))
import b2_ratio_protocol as bp  # noqa: E402
import e1_host  # noqa: E402
import k1_campaign as KC  # noqa: E402
import k1_lib as KL  # noqa: E402
import k1b_lib as LB  # noqa: E402

CODE_LOCK = ROOT / "prereg" / "K1B_CODE.sha256"
GRID = ROOT / "P3" / "k1b" / "K1B_GRID.csv"
ITRACE_MODES = ("0x3805", "0x3807")
ITRACE_SPECS = ((13000, 25, 61286), (60000, 6, 282857))     # (w µs, n, gap µs)
ITRACE_MAX_S = 570.0
StopCampaign = KC.StopCampaign
now, write_json_atomic, check_lock = KC.now, KC.write_json_atomic, KC.check_lock


# ───────────────────────── giả lập ─────────────────────────
class SimK1B(KC.SimK1):
    Q0_MS, TAU_MS = 0.60, 2.75

    def run(self, g):
        rng = self.rng
        kap = KL.kappa_nominal(g["cfg"])
        w = round(float(g["w_ms"]) * 1e3); gap = float(g["gap_us"]); n = int(g["n_pulses"]); P = w + gap
        Tr = self.tr[g["cfg"]] * (1 + rng.normal(0, 5e-5))
        t0 = 3.4e6 + rng.uniform(0, 2e5)
        t1 = t0 + (n - 1) * P + w
        ion = self.I_ON * (1 + rng.normal(0, 0.002))
        tau = self.TAU_MS * 1e3
        a = self.Q0_MS * 1e3 / tau / (1 - np.exp(-w / tau))

        def cum_train(x):
            u = np.clip(x - t0, 0, None); q = np.minimum(np.floor(u / P), n - 1)
            r = np.minimum(u - q * P, w)
            ex = a * tau * (1 - np.exp(-w / tau))
            return q * (w + ex) + r + a * tau * (1 - np.exp(-r / tau))

        def cum_plat(x):
            return np.clip(x, t0 - 10.56e6, t0 - 0.56e6) - (t0 - 10.56e6)

        s = rng.uniform(0, Tr) + np.arange(int((t1 + 0.5e6) / Tr) + 1) * Tr
        Tc = kap * Tr
        sh_nom, bus_nom = KL.NOMINAL[g["cfg"]]
        tlab = s + Tc + bus_nom + 1250 + rng.normal(0, 320, s.size)
        frac = (cum_train(s + Tc) - cum_train(s) + cum_plat(s + Tc) - cum_plat(s)) / Tc
        raw_sh = np.round((self.I_OFF + (ion - self.I_OFF) * frac + rng.normal(0, 0.0289, s.size)) / 0.1).astype(int)
        I = raw_sh * 0.1
        per = e1_host.cnvr_period(tlab)
        al = e1_host.alpha_I_m3(tlab, I, self.I_OFF, ion, t0, t1, n * w, per["Tr_us"], sh_nom, bus_nom)["alpha_I"]
        row = dict(w_ms=w / 1e3, D_pct=100 * w / P, n_pulse=n, gap_ms=gap / 1e3, D_meas=n * w / (t1 - t0), P_off_W=self.I_OFF * 5.064e-3,
                   P_plat_W=ion * 4.504e-3, P_train_W="", alpha=al, alpha_I_m3=round(al, 7), alpha_I_mwin=al, alpha_P_mwin=al,
                   n_windows_m3=int(s.size), Tr_us=per["Tr_us"], se_Tr_us=per["se_Tr_us"], cnvr_jitter_us=per["jitter_rms_us"],
                   P_us=P, rho=Tr / P, K="", res_a="", res_b="", K_b_stop="", sd_pred_m2_run="", T_plat_C="31.5",
                   T_train_C="31.6", n_off=int(10e6 / Tr), n_in_plat=int(10e6 / Tr) - 2, n_span_plat=int(10e6 / Tr),
                   n_in_train=int((t1 - t0) / Tr) - 2, n_span_train=int((t1 - t0) / Tr), Vbus_plat_V=4.504, I_plat_A=ion / 1e3)
        return row, (tlab, np.where(frac > 0.5, 9010, 10130), raw_sh, I), dict(t0_us=t0, t1_us=t1)

    def itrace(self, w, n, gap, t0=5e6):
        """Mẫu tức thời (shunt-only 84 µs), chu kỳ hỏi ≈ 2,4 ms ± jitter; dạng 1 + a e^(−t/τ) lúc bật, sườn tắt 0,1 ms."""
        rng, tau, P = self.rng, self.TAU_MS * 1e3, w + gap
        a = self.Q0_MS * 1e3 / tau / (1 - np.exp(-w / tau))
        t = t0 - 0.3e6 + np.cumsum(rng.uniform(2.0e3, 2.8e3, int(((n - 1) * P + w + 0.8e6) / 2.0e3)))
        u = t - 84 - 300 - t0
        q = np.clip(np.floor(u / P), 0, n - 1)
        ph = u - q * P
        on = (u >= 0) & (ph < w)
        lvl = np.where(on, 1 + a * np.exp(-ph / tau), np.where((u >= 0) & (ph < w + 100), 1 - (ph - w) / 100, 0.0))
        lvl = np.where(u < 0, 0.0, lvl)
        I = self.I_OFF + (self.I_ON - self.I_OFF) * lvl + rng.normal(0, 0.4, t.size)
        I = np.round(I / 0.8) * 0.8
        return t, I, dict(t0_us=t0, t1_us=t0 + (n - 1) * P + w, sum_on_us=n * w, span_us=(n - 1) * P + w, n=n)


# ───────────────────────── itrace ─────────────────────────
def mwin_raw(rig):
    f = rig.query("MWIN 0", "MWIN,").split(",")
    return int(f[9]), int(f[10])


def itrace_phase(ctx, out):
    """≤ 10 phút, mô tả. Ghi out/itrace/*.npz + itrace.json. Không ném lỗi ra ngoài (pha phụ)."""
    a, ev = ctx["args"], ctx["ev"]
    d = out / "itrace"
    d.mkdir(parents=True, exist_ok=True)
    meta = dict(started=now(), mode=None, probe={}, trains=[], plateaus=[])
    t_start = time.monotonic()
    try:
        if a.simulate:
            meta["mode"] = "0x3805"
            for (w, n, gap) in ITRACE_SPECS:
                for k in range(6):
                    t, I, info = ctx["sim"].itrace(w, n, gap)
                    tag = "tr_w%05d_%02d" % (w // 1000, k)
                    np.savez_compressed(d / (tag + ".npz"), t_us=t, I_mA=I, raw_sh=np.round(I / 0.1), **{k2: v for k2, v in info.items()},
                                        w_us=w, gap_us=gap, P_us=w + gap)
                    meta["trains"].append(dict(tag=tag, w_us=w, n=n, gap_us=gap, n_samples=int(t.size)))
                t = np.arange(4.0e6, 6.0e6, 2400.0); I = np.round((KC.SimK1.I_ON + np.random.default_rng(1).normal(0, 0.4, t.size)) / 0.8) * 0.8
                to = np.arange(2.0e6, 3.8e6, 2400.0); Io = np.round((KC.SimK1.I_OFF + np.random.default_rng(2).normal(0, 0.4, to.size)) / 0.8) * 0.8
                np.savez_compressed(d / ("plat_w%05d.npz" % (w // 1000)), t_us=np.r_[to, t], I_mA=np.r_[Io, I], t0_us=4.0e6, t1_us=6.0e6)
                meta["plateaus"].append(dict(tag="plat_w%05d" % (w // 1000)))
        else:
            rig, meter = ctx["rig"], ctx["meter"]
            for mode in ITRACE_MODES:
                rig.off()
                KC.set_cfg(ctx, mode)
                rig.keepalive_wait(1.5)
                t, _, _, _ = meter.mdump(1000)
                rate = float(t.size) / 1.0
                meta["probe"][mode] = dict(rate_per_s=rate)
                ev("itrace dò %s: %d nhãn/s" % (mode, rate))
                if rate >= 150:
                    meta["mode"] = mode
                    break
            if meta["mode"] is None:
                ev("itrace: không chế độ nào đủ nhanh — bỏ pha I(t)")
                return meta
            per_spec = (ITRACE_MAX_S - (time.monotonic() - t_start)) / len(ITRACE_SPECS)
            for (w, n, gap) in ITRACE_SPECS:
                t_spec = time.monotonic()
                rig.off(); rig.keepalive_wait(2.0)
                rig.plateau(3000)
                t0p, t1p = mwin_raw(rig)
                t, b, s, i = meter.mdump(6500)
                tag = "plat_w%05d" % (w // 1000)
                np.savez_compressed(d / (tag + ".npz"), t_us=t, raw_bus=b, raw_sh=s, I_mA=i, t0_us=t0p, t1_us=t1p)
                meta["plateaus"].append(dict(tag=tag, n_samples=int(t.size)))
                k = 0
                while time.monotonic() - t_spec < per_spec - 15:
                    rig.off(); rig.keepalive_wait(1.0)
                    tr = rig.train(w, n, gap)
                    t0, t1 = mwin_raw(rig)
                    span_ms = (t1 - t0) / 1000.0
                    t, b, s, i = meter.mdump(span_ms + 1500)
                    tag = "tr_w%05d_%02d" % (w // 1000, k)
                    np.savez_compressed(d / (tag + ".npz"), t_us=t, raw_bus=b, raw_sh=s, I_mA=i, t0_us=t0, t1_us=t1,
                                        sum_on_us=tr["sum_on_s"] * 1e6, span_us=tr["span_s"] * 1e6, n=tr["n"], w_us=w, gap_us=gap,
                                        P_us=e1_host.train_period_us(tr["span_s"] * 1e6, tr["n"], tr["sum_on_s"] * 1e6))
                    meta["trains"].append(dict(tag=tag, w_us=w, n=tr["n"], gap_us=gap, n_samples=int(t.size)))
                    k += 1
                ev("itrace w %d µs: %d train" % (w, k))
            rig.off()
    except Exception as e:
        meta["error"] = "%s: %s" % (type(e).__name__, e)
        ev("!! itrace lỗi (pha phụ, bỏ qua): %s" % meta["error"])
        ctx["safe_off"]()
    meta["finished"] = now()
    meta["seconds"] = round(time.monotonic() - t_start, 1)
    (d / "itrace.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False), encoding="utf-8")
    return meta


# ───────────────────────── main ─────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", default="COM10")
    ap.add_argument("--out", default="P3/k1b")
    ap.add_argument("--seed", type=int, default=LB.SEED)
    ap.add_argument("--reps", type=int, default=LB.REPS)
    ap.add_argument("--phase", default="all", choices=["all", "grid", "itrace"])
    ap.add_argument("--off-s", type=float, default=10.0)
    ap.add_argument("--plat-s", type=float, default=10.0)
    ap.add_argument("--train-s", type=float, default=60.0)
    ap.add_argument("--r-ohm", type=float, default=33.4)
    ap.add_argument("--v-load", type=float, default=4.70)
    ap.add_argument("--r-shunt", type=float, default=0.100)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--simulate", action="store_true")
    ap.add_argument("--no-lock", action="store_true")
    ap.add_argument("--grid", default=str(GRID))
    ap.add_argument("--max-runs", type=int, default=0)
    a = ap.parse_args()
    a.grid_final = a.grid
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
            with open(ev_p, "a", encoding="utf-8") as fh:
                fh.write(line + "\n")
        KC.retry(_w, swallow=True)

    def top_status(label, phase, cur=None, valid=None, target=None):
        write_json_atomic(top_p, dict(session=session, updated=now(), stage=label, phase=phase, current=cur, valid=valid,
                                      target=target, simulate=a.simulate, dry=a.dry))

    ev("== K1b phiên %s, %s%s" % (session, "THỬ KHÔ" if a.dry else "pha " + a.phase, " (MÔ PHỎNG)" if a.simulate else ""))
    ctx = dict(args=a, ev=ev, session=session, top_status=top_status, n_this=0, rig=None, cfg=None,
               sim=SimK1B(a.seed) if a.simulate else None)
    if not a.no_lock and not a.dry:
        if not CODE_LOCK.exists():
            ev("!! thiếu %s — chưa băm PREREG K1b, DỪNG" % CODE_LOCK); top_status("lock", "stopped:no-code-lock"); return 7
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
        meter = KC.CapMeter(bp.RigIna219Meter(rig, a.r_shunt))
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
            ev("đóng cổng COM")

    ctx.update(safe_off=safe_off, open_rig=open_rig)
    try:
        open_rig()
        if a.dry:
            rep = {}
            KC.set_cfg(ctx, LB.CFG)
            per, t = KC.measure_tr_open(ctx, 40.0, chunk=20.0)
            rep["tr"] = dict(Tr_us=per["Tr_us"], jitter_rms_us=per["jitter_rms_us"], missed=per["missed"], n=per["n"])
            ok_tr = per["missed"] <= 1 and abs(per["Tr_us"] / 66730.118 - 1) < 1e-3
            ev("thử khô T_r 0x387F %.2f µs (K1 66 730,12), thiếu %d ⇒ %s" % (per["Tr_us"], per["missed"], "OK" if ok_tr else "LỖI"))
            g = dict(point_id="dry_W13", cfg=LB.CFG, w_ms=13.0, gap_us=61286, n_pulses=81, D_actual_pct=17.5, Tr_us=66730.118)
            a2 = dict(vars(a)); a2.update(off_s=3.0, plat_s=3.0)
            ctx["cfg"].update(off_s=3.0, plat_s=3.0)
            _, rr = bp.run_point(ctx["rig"], bp.INA219_B1, 13.0, 17.5, 1, ctx["cfg"], gap_us=61286, n_lock=81)
            r0 = rr[0]
            f = ctx["rig"].config().split(",")
            ok_run = f[11].upper() == LB.CFG.upper() and f[10] == "1" and abs(float(r0["alpha_I_m3"])) < 0.15
            rep["run"] = dict(alpha_I_m3=r0["alpha_I_m3"], I_plat_A=r0["I_plat_A"], Tr_us=r0["Tr_us"], cfg=f[11], ina_ok=f[10],
                              T=r0.get("T_train_C"))
            ev("thử khô 1 run W13 (6 s): α_m3 %s, I_plat %s, cfg %s ⇒ %s" % (r0["alpha_I_m3"], r0["I_plat_A"], f[11], "OK" if ok_run else "LỖI"))
            probe = {}
            for mode in ITRACE_MODES:
                ctx["rig"].off()
                KC.set_cfg(ctx, mode)
                ctx["rig"].keepalive_wait(1.5)
                tt, _, ss, _ = ctx["meter"].mdump(3000)
                sel = tt > tt.max() - 1.0e6 if tt.size else tt.astype(bool)
                probe[mode] = dict(rate_per_s=int(sel.sum()), raw_sh_q=int(np.min(np.diff(np.unique(ss)))) if np.unique(ss).size > 1 else None)
                ev("thử khô itrace %s: %d nhãn/s, lượng tử raw_sh %s" % (mode, probe[mode]["rate_per_s"], probe[mode]["raw_sh_q"]))
            rep["itrace_probe"] = probe
            back = KC.restore_std(ctx)
            rep["restored_3FFF"] = back
            (out / "dry_run.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
            close_rig()
            allok = back and ok_tr and ok_run
            ev("== THỬ KHÔ %s (itrace chỉ dò, không thuộc điều kiện)" % ("ĐẠT" if allok else "KHÔNG ĐẠT"))
            return 0 if allok else 10
        phases = ["grid", "itrace"] if a.phase == "all" else [a.phase]
        if "grid" in phases:
            grid_rows = list(csv.DictReader(open(a.grid, encoding="utf-8")))
            if any(r["cfg"] != LB.CFG for r in grid_rows):
                raise StopCampaign("lưới có cfg khác 0x387F")
            KC.run_block(ctx, grid_rows, LB.CFG, out / "grid")
            safe_off()
            top_status("grid", "complete")
            ev("[grid] XONG")
        if "itrace" in phases:
            top_status("itrace", "running")
            m = itrace_phase(ctx, out)
            ev("[itrace] XONG: chế độ %s, %d train, %s s%s" % (m.get("mode"), len(m["trains"]), m.get("seconds"),
                                                            (" (lỗi: %s)" % m["error"]) if m.get("error") else ""))
        back = KC.restore_std(ctx)
        top_status("end", "complete" if back else "complete:cfg-not-restored")
        ev("== K1b XONG")
        close_rig()
        return 0
    except StopCampaign as e:
        safe_off(); KC.restore_std(ctx); close_rig()
        top_status("?", "stopped:" + str(e))
        ev("!! DỪNG AN TOÀN: %s (tải OFF). Chạy lại đúng lệnh cũ để tiếp tục." % e)
        return 0 if str(e) == "max-runs" else 3
    except KeyboardInterrupt:
        safe_off(); KC.restore_std(ctx); top_status("?", "stopped:ctrl-c"); ev("!! Ctrl-C — tải OFF"); return 4
    except Exception:
        safe_off(); top_status("?", "stopped:exception"); ev("!! lỗi điều phối:\n" + traceback.format_exc()); KC.restore_std(ctx); return 5


if __name__ == "__main__":
    sys.exit(main())
