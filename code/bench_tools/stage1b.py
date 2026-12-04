"""Tầng 1 bản b: không để host im > 0,5 s (watchdog 2 s).
kiểm tắt -> INACFG 0x399F -> PULSE 5000 -> MDUMP 60 (cửa sổ quanh xung) -> kiểm I_max
-> INACFG 0x3FFF (đọc lại) -> PLATEAU 2000 -> OFF -> MWIN 0 -> METER. argv: PORT LOG"""
import sys, time, serial
s = serial.Serial(); s.port, s.baudrate, s.timeout = sys.argv[1], 115200, 0.2
s.dtr = False; s.rts = False; s.open(); time.sleep(0.3); s.reset_input_buffer()
f = open(sys.argv[2], "a", encoding="utf-8"); t0 = time.monotonic()
def log(x, show=True):
    l = "%8.3f  %s" % (time.monotonic() - t0, x); f.write(l + "\n"); f.flush()
    if show: print(l, flush=True)
def q(c, until, wait=5.0, show=True):
    log(">> " + c); s.write((c + "\n").encode()); t = time.monotonic(); got = []
    while time.monotonic() - t < wait:
        r = s.readline().decode(errors="replace").strip()
        if not r: continue
        got.append(r); log("   " + r, show and not r.startswith("MD,"))
        if r.startswith(until) or r.startswith("ERR"): break
    return got
def stop(m):
    log("!! DỪNG: " + m); q("OFF", "OK,off"); s.close(); sys.exit(2)
q("OFF", "OK,off"); q("VERBOSE 1", "OK,verbose")
ms = []
for _ in range(5):
    r = [x for x in q("METER", "METER") if x.startswith("METER,")]
    p = r[0].split(","); ms.append((float(p[3]), float(p[5]))); time.sleep(0.15)
if any(abs(i) > 5 for _, i in ms): stop("I > 5 mA khi MOSFET tắt")
if any(not 4.8 <= v <= 5.2 for v, _ in ms): stop("V_bus ngoài 4,8–5,2 V")
log("== tắt OK: V_bus %.3f V, I %.1f…%.1f mA" % (ms[-1][0], min(i for _, i in ms), max(i for _, i in ms)))
r = [x for x in q("INACFG 0x399F", "OK,inacfg") if x.startswith("OK,")]
if not r or "399F" not in r[0].upper(): stop("INACFG 0x399F lỗi")
time.sleep(0.1); q("PING", "PONG")
q("PULSE 5000", "PULSE,")
time.sleep(0.05)
md = q("MDUMP 250", "MDUMP_DONE", show=True)
rows = [x.split(",") for x in md if x.startswith("MD,")]
I = [float(p[4]) for p in rows]; vb = [(int(p[2], 16) >> 3) * 0.004 for p in rows]
on = [k for k, x in enumerate(I) if x > 100]
log("== MDUMP: %d mẫu; I_max %.1f mA; số mẫu I>100 mA: %d; I trong xung: %s; V_bus trong xung: %s" % (
    len(I), max(I) if I else float('nan'), len(on), [I[k] for k in on], ["%.3f" % vb[k] for k in on]))
r = [x for x in q("INACFG 0x3FFF", "OK,inacfg") if x.startswith("OK,")]
if not r or "3FFF" not in r[0].upper(): stop("INACFG 0x3FFF lỗi")
if not on: stop("PULSE 5000 không thấy dòng (I_max %.1f mA) — chẩn đoán trước khi PLATEAU" % (max(I) if I else 0))
if max(I) > 600: stop("I trong xung %.0f mA > 600 mA" % max(I))
for _ in range(3): time.sleep(0.15); q("PING", "PONG", show=False)
q("PLATEAU 2000", "PLATEAU_DONE", wait=10)
q("OFF", "OK,off")
r = [x for x in q("MWIN 0", "MWIN") if x.startswith("MWIN,")]
if r:
    p = r[0].split(","); vb0, I0, P0 = float(p[4]), float(p[6]), float(p[7])
    log("== PLATEAU: n_in=%s V_bus=%.3f V I=%.1f mA P=%.0f mW; lệch so 445 mA: %+.1f %%" % (p[2], vb0, I0, P0, (I0 - 445) / 4.45))
for _ in range(3): time.sleep(0.2); q("METER", "METER")
q("OFF", "OK,off"); s.close(); log("== xong")
