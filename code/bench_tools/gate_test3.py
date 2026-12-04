"""3 lượt PLATEAU 3000 bắt đầu đúng giờ đồng hồ (START, mỗi lượt cách 15 s); nuôi watchdog bằng PING khi chờ.
Sau mỗi lượt: OFF, MWIN 0, MDUMP 3600 (từng chuyển đổi trong cửa sổ). argv: PORT LOG START_EPOCH"""
import sys, time, serial
s = serial.Serial(); s.port, s.baudrate, s.timeout = sys.argv[1], 115200, 0.2
s.dtr = False; s.rts = False; s.open(); time.sleep(0.3); s.reset_input_buffer()
f = open(sys.argv[2], "a", encoding="utf-8"); start = float(sys.argv[3])
def log(x, show=True):
    l = "%s  %s" % (time.strftime("%H:%M:%S", time.localtime()) + ".%03d" % (int(time.time()*1000) % 1000), x)
    f.write(l + "\n"); f.flush()
    if show: print(l, flush=True)
def q(c, until, wait=5.0, show=True):
    log(">> " + c, show); s.write((c + "\n").encode()); t = time.monotonic(); got = []
    while time.monotonic() - t < wait:
        r = s.readline().decode(errors="replace").strip()
        if not r: continue
        got.append(r); log("   " + r, show and not r.startswith("MD,"))
        if r.startswith(until) or r.startswith("ERR"): break
    return got
q("OFF", "OK,off"); q("VERBOSE 1", "OK,verbose")
r = q("INACFG 0x3FFF", "OK,inacfg")
for k in range(3):
    tk = start + 20 * k
    while time.time() < tk - 0.6:
        q("PING", "PONG", show=False); time.sleep(0.4)
    q("OFF", "OK,off", show=False); q("INACFG 0x3FFF", "OK,inacfg", show=False)  # xoá chốt watchdog + phòng INA tự POR
    while time.time() < tk: pass
    log("== LƯỢT %d: PLATEAU 3000 BẮT ĐẦU" % (k + 1))
    q("PLATEAU 3000", "PLATEAU_DONE", wait=10)
    log("== LƯỢT %d: KẾT THÚC" % (k + 1))
    q("OFF", "OK,off")
    w = [x for x in q("MWIN 0", "MWIN") if x.startswith("MWIN,")]
    md = q("MDUMP 3600", "MDUMP_DONE", show=False)
    I = [float(x.split(",")[4]) for x in md if x.startswith("MD,")]
    if w:
        p = w[0].split(",")
        log("== LƯỢT %d tóm tắt: MWIN n_in=%s V_bus=%s V I=%s mA P=%s mW | MDUMP %d mẫu, I max %.1f mA" % (
            k + 1, p[2], p[4], p[6], p[7], len(I), max(I) if I else float('nan')))
q("OFF", "OK,off"); s.close(); log("== xong")
