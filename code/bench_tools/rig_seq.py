"""Gửi chuỗi lệnh tới pulse_fw qua serial, ghi log có mốc thời gian.
usage: rig_seq.py PORT LOGFILE  CMD1 ; CMD2 ; ...   ('SLEEP x' = im lặng x giây, nghe)"""
import sys, time, serial
port, logf = sys.argv[1], sys.argv[2]
cmds = [c.strip() for c in " ".join(sys.argv[3:]).split(";") if c.strip()]
s = serial.Serial(); s.port, s.baudrate, s.timeout = port, 115200, 0.05
s.dtr = False; s.rts = False; s.open()
t0 = time.monotonic(); out = []
def log(line):
    l = "%7.3f  %s" % (time.monotonic() - t0, line); out.append(l); print(l, flush=True)
def drain(sec):
    end = time.monotonic() + sec
    while time.monotonic() < end:
        r = s.readline().decode(errors="replace").strip()
        if r: log(" " + r)
drain(0.4)
for c in cmds:
    if c.upper().startswith("SLEEP"):
        sec = float(c.split()[1]); log("-- im lặng %g s" % sec); drain(sec); continue
    log(">> " + c); s.write((c + "\n").encode()); drain(1.2 if c.upper().startswith("TEMP") else 0.45)
s.close()
open(logf, "a", encoding="utf-8").write("\n".join(out) + "\n")
