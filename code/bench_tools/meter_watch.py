"""METER mỗi 0,5 s trong N giây, cổng mở liên tục (nuôi watchdog). argv: PORT SECONDS LOG"""
import sys, time, serial
s = serial.Serial(); s.port, s.baudrate, s.timeout = sys.argv[1], 115200, 0.3
s.dtr = False; s.rts = False; s.open(); time.sleep(0.3); s.reset_input_buffer()
f = open(sys.argv[3], "a", encoding="utf-8"); t0 = time.monotonic()
def q(c):
    s.write((c + "\n").encode()); t = time.monotonic()
    while time.monotonic() - t < 2:
        r = s.readline().decode(errors="replace").strip()
        if r and not r.startswith("WATCHDOG"): return r
q("OFF")
while time.monotonic() - t0 < float(sys.argv[2]):
    line = "%7.2f %s" % (time.monotonic() - t0, q("METER")); print(line, flush=True); f.write(line + "\n"); f.flush()
    time.sleep(0.5)
q("OFF"); s.close()
