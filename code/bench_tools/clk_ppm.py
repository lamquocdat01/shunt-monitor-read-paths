"""Việc 4.4 δ_clk: so đồng hồ ESP32 (t_us trong OK,mstart) với đồng hồ host (perf_counter, điểm giữa gửi–nhận).
MSTART mỗi STEP giây trong DUR giây; hồi quy t_esp theo t_host -> ppm. Không đóng cắt tải.
argv: PORT OUTDIR [DUR=900] [STEP=5]"""
import sys, time, json, pathlib, serial
import numpy as np
port, out = sys.argv[1], pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
DUR = float(sys.argv[3]) if len(sys.argv) > 3 else 900; STEP = float(sys.argv[4]) if len(sys.argv) > 4 else 5
s = serial.Serial(); s.port, s.baudrate, s.timeout = port, 115200, 0.2
s.dtr = False; s.rts = False; s.open(); time.sleep(0.3); s.reset_input_buffer()
f = open(out / "clk_ppm.log", "a", encoding="utf-8")
def q(c, until):
    t1 = time.perf_counter(); s.write((c + "\n").encode())
    while time.perf_counter() - t1 < 3:
        r = s.readline().decode(errors="replace").strip()
        if r.startswith(until): return (t1 + time.perf_counter()) / 2, time.perf_counter() - t1, r
    raise RuntimeError("timeout " + c)
q("OFF", "OK,off"); h, e, rt = [], [], []
t0 = time.perf_counter()
while time.perf_counter() - t0 < DUR:
    tm, rtt, r = q("MSTART", "OK,mstart"); h.append(tm); e.append(int(r.split(",")[2])); rt.append(rtt)
    f.write("%.6f %s %.6f\n" % (tm, r, rtt)); f.flush()
    tn = time.perf_counter()
    while time.perf_counter() - tn < STEP:
        q("PING", "PONG"); time.sleep(0.4)
q("OFF", "OK,off"); s.close()
h = np.array(h); e = np.array(e, float) / 1e6
A = np.vstack([h - h[0], np.ones_like(h)]).T; c, *_ = np.linalg.lstsq(A, e - e[0], rcond=None)
res = dict(n=len(h), dur_s=float(h[-1] - h[0]), slope=float(c[0]), ppm=float((c[0] - 1) * 1e6),
           resid_rms_ms=float(np.std(e - e[0] - A @ c) * 1e3), rtt_median_ms=float(np.median(rt) * 1e3),
           note="ppm = (t_esp/t_host - 1)*1e6; host = perf_counter (đồng hồ PC, chưa đối chiếu chuẩn ngoài)")
(out / "clk_ppm.json").write_text(json.dumps(res, indent=1), encoding="utf-8"); print(json.dumps(res))
