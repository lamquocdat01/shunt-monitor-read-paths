"""(f) δ chuyển mạch — TANG0_PAUSE_20261014 (f), phương án (i) đã chốt 14-10:
hai lệnh TRAIN liền nhau, MWIN 0 sau mỗi lệnh, CÙNG CHU KỲ (gap' = gap - w), chế độ chỉ-shunt liên tục
12 bit 1 mẫu (INACFG 0x399D), P_off riêng (MSTART/MREAD), đảo thứ tự ở lặp chẵn.

  Q(w)  = (I_win - I_off) * span_us / n      [mA·µs mỗi xung]
  I_on  = [Q(2w) - Q(w)] / [m(2w) - m(w)]     m = sum_meas_us / n
  δ     = Q(w) / I_on - m(w)                  [µs]

argv: PORT OUTDIR [W_US=1000] [N=150] [GAP_US=9000] [REPS=10]
Ghi OUTDIR/fswitch.log (thô) + OUTDIR/fswitch.json. Kết thúc luôn trả INACFG 0x3FFF và kiểm đọc lại."""
import sys, time, json, statistics, pathlib, serial

port, outdir = sys.argv[1], pathlib.Path(sys.argv[2])
W = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
N = int(sys.argv[4]) if len(sys.argv) > 4 else 150
GAP = int(sys.argv[5]) if len(sys.argv) > 5 else 9000
REPS = int(sys.argv[6]) if len(sys.argv) > 6 else 10
CFG_F, CFG_STD = "0x399D", "0x3FFF"
outdir.mkdir(parents=True, exist_ok=True)
f = open(outdir / "fswitch.log", "a", encoding="utf-8")
s = serial.Serial(); s.port, s.baudrate, s.timeout = port, 115200, 0.2
s.dtr = False; s.rts = False; s.open(); time.sleep(0.3); s.reset_input_buffer()
t0 = time.monotonic()


def log(x):
    l = "%9.3f  %s" % (time.monotonic() - t0, x); f.write(l + "\n"); f.flush(); print(l, flush=True)


def q(c, until, wait=5.0):
    log(">> " + c); s.write((c + "\n").encode()); t = time.monotonic()
    while time.monotonic() - t < wait:
        r = s.readline().decode(errors="replace").strip()
        if not r:
            continue
        log("   " + r)
        if r.startswith(until):
            return r
        if r.startswith("ERR"):
            raise RuntimeError(r)
    raise RuntimeError("timeout: " + c)


def idle(sec):
    t = time.monotonic()
    while time.monotonic() - t < sec:
        q("PING", "PONG"); time.sleep(0.4)


def train(w, gap):
    r = q("TRAIN %d %d %d" % (w, N, gap), "TRAIN_DONE", wait=N * (w + gap) / 1e6 + 5).split(",")
    n, sum_meas, span = int(r[1]), int(r[2]), int(r[3])
    m = q("MWIN 0", "MWIN,").split(",")
    n_in, i_win, n_sat, wt0, wt1 = int(m[2]), float(m[6]), int(m[8]), int(m[9]), int(m[10])
    return dict(w=w, gap=gap, n=n, sum_meas_us=sum_meas, span_us=span, n_in=n_in, I_win_mA=i_win,
                n_sat=n_sat, win_us=wt1 - wt0)


def p_off():
    q("MSTART", "OK,mstart"); idle(1.5)
    r = q("MREAD", "MREAD,").split(",")
    return float(r[4]), int(r[1])


res = dict(W_us=W, N=N, gap_us=GAP, gap2_us=GAP - W, period_us=W + GAP, reps=[], cfg=CFG_F)
try:
    q("OFF", "OK,off"); q("VERBOSE 0", "OK,verbose")
    rb = q("INACFG " + CFG_F, "OK,inacfg").split(",")
    res["inacfg_readback"], t_sh = rb[2], int(rb[3])
    res["t_sh_us"] = t_sh
    if rb[2].upper() != CFG_F.upper():
        raise RuntimeError("INACFG readback %s != %s" % (rb[2], CFG_F))
    # độ phủ (~1 phút ở bản đầy đủ; ở đây 1 chuỗi w)
    idle(0.5)
    c = train(W, GAP)
    cov = c["n_in"] / (c["span_us"] / t_sh)
    res["coverage"] = dict(c, coverage=cov)
    log("== độ phủ: n_in=%d span=%d µs t_sh=%d µs -> %.3f" % (c["n_in"], c["span_us"], t_sh, cov))
    if cov < 0.90:
        raise RuntimeError("độ phủ %.3f < 0,90 — DỪNG (theo (f): cân nhắc sửa fw, không tự sửa)" % cov)
    idle(c["span_us"] / 1e6 + 0.5)  # nguội >= thời gian bật
    for k in range(REPS):
        ioff, noff = p_off()
        order = [(W, GAP), (2 * W, GAP - W)] if k % 2 == 0 else [(2 * W, GAP - W), (W, GAP)]
        legs = {}
        for w, g in order:
            legs[w] = train(w, g); idle(1.0)
        a, b = legs[W], legs[2 * W]
        Qa = (a["I_win_mA"] - ioff) * a["span_us"] / a["n"]
        Qb = (b["I_win_mA"] - ioff) * b["span_us"] / b["n"]
        ma, mb = a["sum_meas_us"] / a["n"], b["sum_meas_us"] / b["n"]
        Ion = (Qb - Qa) / (mb - ma)
        d = Qa / Ion - ma
        rep = dict(k=k, order="w,2w" if k % 2 == 0 else "2w,w", I_off_mA=ioff, n_off=noff, w=a, w2=b,
                   Q_w=Qa, Q_2w=Qb, m_w=ma, m_2w=mb, I_on_mA=Ion, delta_us=d)
        res["reps"].append(rep)
        log("== lặp %d (%s): I_off=%.3f I_on=%.2f mA  δ=%.2f µs" % (k, rep["order"], ioff, Ion, d))
    ds = [r["delta_us"] for r in res["reps"]]
    res["delta_mean_us"] = statistics.mean(ds)
    res["delta_sd_us"] = statistics.stdev(ds) if len(ds) > 1 else None
    res["delta_u_typeA_us"] = res["delta_sd_us"] / len(ds) ** 0.5 if len(ds) > 1 else None
    res["status"] = "OK"
except Exception as e:
    res["status"] = "FAIL: %s" % e
    log("!! " + res["status"])
finally:
    try:
        q("OFF", "OK,off")
        rb = q("INACFG " + CFG_STD, "OK,inacfg").split(",")
        res["restore_readback"] = rb[2]
    except Exception as e:
        res["restore_readback"] = "FAIL: %s" % e
    (outdir / "fswitch.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    log("== %s; δ = %s µs (sd %s, n=%d); INACFG trả về %s" % (
        res["status"], res.get("delta_mean_us"), res.get("delta_sd_us"), len(res["reps"]), res.get("restore_readback")))
    s.close()
