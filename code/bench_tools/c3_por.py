"""c2+c3: giữ cổng mở, METER mỗi 0,5 s (nuôi watchdog, ghi log) cho tới khi có file trigger,
rồi reset ESP qua RTS->EN (DTR giữ False = IO0 cao, boot thường), nghe dòng boot 4 s, rồi PING/CONFIG/METER.
argv: PORT LOG TRIGGER [MAX_S]"""
import sys, os, time, serial
port, logf, trig = sys.argv[1], sys.argv[2], sys.argv[3]
maxs = float(sys.argv[4]) if len(sys.argv) > 4 else 1500
s = serial.Serial(); s.port, s.baudrate, s.timeout = port, 115200, 0.2
s.dtr = False; s.rts = False; s.open(); time.sleep(0.3); s.reset_input_buffer()
f = open(logf, "a", encoding="utf-8"); t0 = time.monotonic()
def log(x):
    l = "%8.2f  %s" % (time.monotonic() - t0, x); print(l, flush=True); f.write(l + "\n"); f.flush()
def q(c, wait=1.5):
    s.write((c + "\n").encode()); t = time.monotonic(); got = []
    while time.monotonic() - t < wait:
        r = s.readline().decode(errors="replace").strip()
        if r:
            got.append(r)
            if not r.startswith("WATCHDOG"): break
    return got
log("== mở cổng, OFF"); [log(" " + r) for r in q("OFF")]
while not os.path.exists(trig):
    if time.monotonic() - t0 > maxs: log("== hết giờ, không có trigger"); sys.exit(1)
    for r in q("METER"): log(" " + r)
    time.sleep(0.5)
log("== TRIGGER: reset ESP qua RTS (EN thấp 200 ms)")
s.rts = True; time.sleep(0.2); s.rts = False
end = time.monotonic() + 4
while time.monotonic() < end:
    r = s.readline().decode(errors="replace").strip()
    if r: log(" BOOT| " + r)
for c in ("OFF", "PING", "CONFIG", "STATUS", "METER", "METER", "METER", "OFF"):
    log(">> " + c); [log(" " + r) for r in q(c)]; time.sleep(0.4)
s.close()
