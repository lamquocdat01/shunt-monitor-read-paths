#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
b2_ratio_protocol.py — Đề tài 22 / B2 **bản 2**: aliasing bằng TỈ SỐ VỚI PLATEAU.

THAY THẾ giao thức cũ trong `aliasing_matrix.py` (một xung đơn, so E_meas với
E_true). Lý do thay, đo ngày 21-09-2026:

  * INA3221 trên Orin: thanh ghi là TRUNG BÌNH TRƯỢT 512 phép chuyển đổi trên
    419,06 ms, cập nhật mỗi 818,5 µs, mỗi phép chỉ nhìn 136,4 µs (lược 16,67 %).
  * Sàn phát hiện MỘT sự kiện đơn của một monitor như vậy là 13–193 mJ tuỳ mức
    nền. Một xung 0,5 ms ở 2,5 W chỉ có 1,25 mJ — thấp hơn sàn hai bậc.
  * ⇒ Không có R hợp lý nào cứu được giao thức xung đơn. Phải đổi ĐẠI LƯỢNG ĐO.

ĐẠI LƯỢNG MỚI

    α(w, D) = (P_train − P_off) / [ D_đo · (P_plat − P_off) ] − 1

  `P_plat` là số đọc khi tải bật LIÊN TỤC — tức chính cảm biến đó, cùng cấu
  hình, cùng đường dây, ở chế độ mà nó không thể sai vì aliasing. Lấy tỉ số thì
  mọi hệ số NHÂN dùng chung triệt hết: thang shunt `g_R`, `V_ref`, hiệu suất
  DC-DC ở cùng điểm tải, sai số hiệu chuẩn của module. Số hạng CỘNG đã trừ bằng
  `P_off`. Cái còn lại đúng là thứ ta muốn: sai số do cấu trúc lấy mẫu.

  `D_đo` lấy từ firmware (`TRAIN_DONE` báo tổng on-time ĐO ĐƯỢC và khoảng
  wall-clock ĐO ĐƯỢC), không phải duty được yêu cầu — cùng nguyên tắc với t_on.

ĐIỀU KIỆN HIỆU LỰC PHẢI KIỂM, KHÔNG ĐƯỢC GIẢ ĐỊNH
  `P_plat` và `P_train` có dòng trung bình khác nhau (1 vs D), nên hiệu suất
  DC-DC ở hai điểm tải có thể khác. `--dcdc-check` chạy thêm một plateau thứ hai
  ở mức công suất thấp (trở lớn hơn) khớp dòng trung bình với train; chênh lệch
  giữa hai plateau CHÍNH LÀ số hạng DC-DC, đo được chứ không đoán.

LƯỚI QUÉT — bám hai thời gian đặc trưng ĐO ĐƯỢC, không phải dải 0,5–50 ms cũ
  vùng "lược"     w quanh 818,5 µs  → phách với comb mạnh nhất
  vùng "cửa sổ"   w quanh 68,10 ms  → INA219; pulse_fw-1.2 cho tới 300 ms (1.1: 60 ms)
                  INA3221 419 ms    → không đo xung trên rig này (CP0 §5: chỉ mô hình)
  đối chứng       w ≥ 5 s           → α phải → 0; nếu không thì lỗi ở chỗ khác

≥ 30 run/điểm (CP0 §2, gộp ≥ 30 replicate của #74). Thứ tự các run xáo trộn bằng seed 22.
Lưới E1 đọc từ --grid-csv (P1/E1_GRID_DRAFT.csv là NHÁP, đóng băng ở PREREG P2).

Dùng:
    python code/b2_ratio_protocol.py --dry-run --instrument ina3221
    python code/b2_ratio_protocol.py --dry-run --instrument ina219
    python code/b2_ratio_protocol.py --pulse-port COM5 --instrument ina219 \
        --meter-port COM6 --r-ohm 10.02 --v-load 4.98 --reps 10
"""
from __future__ import annotations

import argparse, io, json, math, os, pathlib, random, statistics, sys, time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import e1_host  # noqa: E402  (P1b: CNVR timing, M3, K, dcdc)

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results_22"

# ── hằng số đo được 21-09-2026 (rig_spec.md §INA3221) ──────────────────────
INA3221 = dict(
    name="INA3221/Orin",
    conv_window_s=136.4e-6,     # phần được quan sát của mỗi khe
    conv_stride_s=818.5e-6,     # khoảng giữa hai lần quay lại cùng kênh
    avg_n=512,                  # chiều sâu trung bình trượt
    read_period_s=1.0,          # nhịp log của chiến dịch
    lsb_w=0.040,                # lượng tử công suất @5 V
    noise_w=0.0087,             # Allan(1 s) nền đã LỌC, đo 21-09 (t05_idle48h)
)
# ── INA219 giàn B1 (pulse_fw-1.2, MODE 111, đọc theo CNVR) ── P1b, thay cho mô hình C2b khi --instrument ina219
# Shunt đổi 68,10 ms rồi bus 68,10 ms: cửa sổ shunt 68,10 ms lặp mỗi Tr = 136,2 ms (khoảng mù 50 %), host nhận
# MỌI lần chuyển đổi. Bản cũ dưới đây (C2b, host hỏi vòng 155 ms, không có khoảng mù) giữ tên ina219_c2b.
INA219_B1 = dict(
    name="INA219/ESP32-S3 B1 (MODE 111, CNVR)",
    conv_window_s=68.10e-3,
    conv_stride_s=136.2e-3,
    avg_n=1,
    read_period_s=136.2e-3,
    lsb_w=0.1e-3 * 5.0,
    noise_w=0.0005,             # CHƯA ĐO trên giàn mới, như bản C2b
)
# ── INA219 giàn C2b (rig_spec.md §INA219, Deep3) ───────────────────────────
INA219 = dict(
    name="INA219/ESP32-S3 C2b (Deep3, host poll)",
    conv_window_s=68.10e-3,     # boxcar thật, 128 mẫu
    conv_stride_s=68.10e-3,     # boxcar liền mạch, không có khe mù bên trong
    avg_n=1,                    # tầng cứng đã trung bình rồi
    read_period_s=0.155,        # host đọc ~6,45 Hz
    lsb_w=0.1e-3 * 5.0,         # LSB dòng 0,1 mA @5 V = 0,48 mW
    noise_w=0.0005,             # CHƯA ĐO trên giàn mới — tạm đặt ~1 LSB, phải đo lại
)

# Lưới cũ (18-10): dừng ở 52,4 ms < T_conv 68,10 ms. Giữ làm mặc định khi không có --grid-csv
# chỉ để so với các file dry-run cũ; E1 luôn chạy bằng --grid-csv.
GRID_W_MS = [0.41, 0.82, 1.64, 3.27, 6.55, 13.1, 26.2, 52.4]   # ~ bội của 818,5 µs
GRID_D_PCT = [1.0, 2.0, 5.0, 10.0, 20.0]
REPS_DEFAULT = 30
MIN_GAP_US, MAX_GAP_US = 1000, 2000000      # pulse_fw: MIN_GAP_US, MAX_GAP_US
MAX_PULSE_US = 300000                       # pulse_fw-1.2


def gap_us_for(w_ms, d_pct):
    """Gap nguyên µs cho (w, D). Làm tròn LÊN để duty không vượt danh định: ở D = 25 % làm tròn xuống
    sẽ cho 25,00x % và firmware trả ERR,duty_..._exceeds_25.0."""
    d = d_pct / 100.0
    return int(math.ceil(w_ms * 1e3 * (1.0 - d) / d - 1e-6))


LOCKED_N = {}   # P2A 04-12-2026: n khoá theo ô từ cột n_pulses của lưới PREREG (CP1d quyết định 1, 3)


def load_grid_csv(path):
    """Đọc lưới E1: cột bắt buộc point_id, w_ms, D_pct, gap_us, feasible. Từ chối ô vượt chốt firmware."""
    import csv                                     # noqa: PLC0415
    pts = []
    with io.open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r.get("feasible", "1") not in ("1", "True", "true"):
                continue
            w_ms, d_pct, gap_us = float(r["w_ms"]), float(r.get("D_pct") or r["D_actual_pct"]), int(r["gap_us"])  # v2 grid: D_actual_pct
            w_us = int(round(w_ms * 1e3))
            if not (MIN_GAP_US <= gap_us <= MAX_GAP_US) or w_us > MAX_PULSE_US:
                raise ValueError("ô %s vượt chốt firmware: w=%d µs gap=%d µs" % (r["point_id"], w_us, gap_us))
            if 100.0 * w_us / (w_us + gap_us) > 25.0:
                raise ValueError("ô %s duty > 25 %%: w=%d µs gap=%d µs" % (r["point_id"], w_us, gap_us))
            if r.get("n_pulses"):
                LOCKED_N[r["point_id"]] = int(r["n_pulses"])
            pts.append((w_ms, d_pct, gap_us, r["point_id"]))
    if not pts:
        raise ValueError("lưới rỗng: %s" % path)
    return pts


# ══════════════════════════ mô phỏng cảm biến ══════════════════════════
def simulate_reading(inst, p_on_w, p_off_w, w_s, gap_s, dur_s, rng, dt=10e-6,
                     settle_s=None):
    """Trả số đọc TRUNG BÌNH của cảm biến trên `dur_s` giây, với dạng sóng
    tải vuông (w_s bật / gap_s tắt). gap_s = 0 nghĩa là plateau; w_s = 0 nghĩa
    là tắt hoàn toàn.

    Mô hình hoá ĐÚNG cấu trúc đã đo: lấy mẫu kiểu lược (chỉ `conv_window_s`
    trong mỗi `conv_stride_s` được nhìn), rồi trung bình trượt `avg_n` phép,
    rồi host đọc rời rạc. Đây là chỗ sai số aliasing sinh ra — nếu mô phỏng
    dùng trung bình liên tục thì α sẽ ra 0 và cả script thành vô nghĩa.
    """
    n = int(dur_s / dt)
    t = np.arange(n, dtype=np.float64) * dt
    if w_s <= 0:
        p = np.full(n, p_off_w)
    elif gap_s <= 0:
        p = np.full(n, p_on_w)
    else:
        period = w_s + gap_s
        phase0 = rng.random() * period          # pha ngẫu nhiên: chính là biến
        p = np.where(((t + phase0) % period) < w_s, p_on_w, p_off_w)

    # tầng 1: lược — trung bình trên conv_window_s mỗi conv_stride_s
    stride = max(1, int(round(inst["conv_stride_s"] / dt)))
    win = max(1, int(round(inst["conv_window_s"] / dt)))
    n_conv = (n - win) // stride + 1
    if n_conv < 2:
        return float(p.mean())
    # tổng tích luỹ: O(n) bất kể win lớn hay nhỏ. Cách lập chỉ số 2 chiều tạo
    # mảng n_conv×win — với boxcar 68,1 ms của INA219 thì đó là hàng triệu ô
    # cho MỖI lần gọi, và script gọi hơn một nghìn lần.
    c = np.cumsum(np.insert(p, 0, 0.0))
    starts = np.arange(n_conv) * stride
    conv = (c[starts + win] - c[starts]) / win

    # tầng 2: trung bình trượt avg_n phép chuyển đổi
    m = int(inst["avg_n"])
    if m > 1:
        if conv.size < m:
            return float(conv.mean())
        c = np.cumsum(np.insert(conv, 0, 0.0))
        roll = (c[m:] - c[:-m]) / m
        conv_t = (np.arange(m - 1, n_conv) * stride) * dt
    else:
        roll = conv
        conv_t = np.arange(n_conv) * stride * dt

    # tầng 3: host đọc rời rạc; lấy giá trị trượt gần nhất TRƯỚC mỗi lần đọc
    rp = inst["read_period_s"]
    # BỎ cửa sổ ổn định ở đầu mỗi pha: trung bình trượt dài `conv_stride*avg_n`
    # (419 ms với INA3221), nên các lần đọc đầu còn chứa TRẠNG THÁI TRƯỚC ĐÓ.
    # Đây là phòng ngừa đúng về nguyên tắc và bắt buộc phải làm trên phần cứng
    # thật.
    #
    # Nói rõ để khỏi hiểu nhầm: khi thêm, nó KHÔNG đổi kết quả ablation. Phần dư
    # 0,2–1,0 % ở biến thể "tắt cả lược lẫn lượng tử hoá" từng bị tôi nghi là do
    # chưa ổn định; kiểm lại thì nó là NHIỄU HỮU HẠN MẪU: với σ nền 8,7 mW, pha
    # 30 s ở 1 Hz cho σ của trung bình ≈ 1,6 mW, và α = ε/(D·ΔP_plat) khuếch đại
    # đúng theo 1/D — khớp cả độ lớn lẫn cách nó giảm khi D tăng. Không phải
    # thiên lệch. Cách chữa là tăng n hoặc kéo dài pha, không phải cắt thêm.
    if settle_s is None:
        settle_s = 2.0 * inst["conv_stride_s"] * max(1, int(inst["avg_n"]))
    reads_t = np.arange(rp, dur_s, rp)
    reads_t = reads_t[reads_t >= settle_s]
    if reads_t.size == 0:
        return float(roll.mean())
    j = np.searchsorted(conv_t, reads_t, side="right") - 1
    j = np.clip(j, 0, roll.size - 1)
    vals = roll[j]

    # tầng 4: NHIỄU rồi mới lượng tử hoá — thứ tự này quan trọng.
    # Không có nhiễu thì một tín hiệu hằng số luôn làm tròn về CÙNG một bậc ở
    # mọi lần đọc, nên trung bình hoá không gỡ được gì và lượng tử hoá biến
    # thành thiên lệch CỨNG. Nền thật có nhiễu, nhiễu đó dither qua bậc lượng
    # tử, và trung bình hoá khôi phục được phân giải dưới một LSB. Mô phỏng bỏ
    # nhiễu sẽ dự đoán sai số bi quan tới hàng chục phần trăm — đã kiểm bằng
    # ablation (results_22/b2_ratio/ina3221/ablation_luoc_vs_luongtu.json).
    nz = inst.get("noise_w", 0.0)
    if nz > 0:
        vals = vals + rng.normal(0.0, nz, size=vals.shape)
    q = inst["lsb_w"]
    vals = np.round(vals / q) * q
    return float(vals.mean())


# ══════════════════════════ phần cứng thật ══════════════════════════
class PulseRig:
    """ESP32-S3 chạy pulse_fw-1.2 qua serial (từ 1.1: pulse kết thúc bằng ISR
    GPTimer cùng lõi — 1.0 đo meas_us SAI do CCOUNT khác lõi, xem pulse_fw.ino)."""

    def __init__(self, port, baud=115200):
        import serial                                  # noqa: PLC0415
        self.s = serial.Serial()
        self.s.port, self.s.baudrate, self.s.timeout = port, baud, 0.5
        # không đụng DTR/RTS lúc mở: trên DevKit cổng UART (CH343) hai chân này
        # nối mạch auto-reset — bật lên là giữ EN thấp, board treo reset.
        self.s.dtr = False
        self.s.rts = False
        self.s.open()
        time.sleep(0.3)
        self.s.reset_input_buffer()
        # watchdog firmware chạy từ lúc boot: host im > 2 s là board đã CHỐT.
        # OFF trước tiên để gỡ chốt; VERBOSE 0 vì mỗi dòng PULSE tốn ~3 ms TX ở
        # 115200 baud và kéo dãn các gap ngắn.
        self.off()
        self.cmd("VERBOSE 0", "OK,verbose", timeout=5)

    def cmd(self, line, expect_prefix, timeout=120.0):
        self.s.write((line + "\n").encode())
        t0 = time.monotonic()
        last = None
        while time.monotonic() - t0 < timeout:
            raw = self.s.readline().decode(errors="replace").strip()
            if not raw:
                continue
            if raw.startswith("ERR,"):
                raise RuntimeError("rig báo lỗi cho %r: %s" % (line, raw))
            last = raw
            if raw.startswith(expect_prefix):
                return raw
        raise TimeoutError("không thấy %s sau %r (dòng cuối: %r)"
                           % (expect_prefix, line, last))

    def collect(self, line, done_prefix, timeout=60.0):
        """Lệnh trả NHIỀU dòng (MDUMP): gom mọi dòng tới dòng bắt đầu bằng done_prefix."""
        self.s.write((line + "\n").encode())
        t0 = time.monotonic()
        out = []
        while time.monotonic() - t0 < timeout:
            raw = self.s.readline().decode(errors="replace").strip()
            if not raw:
                continue
            if raw.startswith("ERR,"):
                raise RuntimeError("rig báo lỗi cho %r: %s" % (line, raw))
            out.append(raw)
            if raw.startswith(done_prefix):
                return out
        raise TimeoutError("không thấy %s sau %r" % (done_prefix, line))

    def query(self, line, expect_prefix, timeout=10.0):
        """Lệnh hỏi đáp ngắn (METER, MREAD, MWIN, TEMP, ...)."""
        return self.cmd(line, expect_prefix, timeout=timeout)

    def keepalive_wait(self, seconds):
        """Đợi `seconds` giây mà vẫn nuôi watchdog (2 s): PING mỗi ~0,5 s."""
        t_end = time.monotonic() + seconds
        while True:
            left = t_end - time.monotonic()
            if left <= 0:
                return
            self.cmd("PING", "PONG,", timeout=5)
            time.sleep(min(0.5, max(0.0, t_end - time.monotonic())))

    def version(self):
        return self.cmd("PING", "PONG,", timeout=5).split(",")[1]

    def config(self):
        return self.cmd("CONFIG", "CONFIG,")

    def off(self):
        return self.cmd("OFF", "OK,off", timeout=10)

    def plateau(self, ms):
        # chốt nguội của firmware (nghỉ ≥ 1× plateau): nếu còn, đợi rồi thử lại
        for _ in range(2):
            try:
                r = self.cmd("PLATEAU %d" % ms, "PLATEAU_DONE,",
                             timeout=ms / 1000 + 30)
                break
            except RuntimeError as e:
                if "plateau_cooldown" not in str(e):
                    raise
                left_us = int(str(e).split("plateau_cooldown,")[1].split("_")[0])
                self.keepalive_wait(left_us * 1e-6 + 0.2)
        else:
            raise RuntimeError("plateau vẫn bị chốt nguội sau khi đợi")
        _, req, meas = r.split(",")
        return int(meas) * 1e-6

    def train(self, w_us, n, gap_us):
        # VERBOSE 0 ⇒ không có dòng PULSE nào; timeout chỉ theo thời lượng train
        r = self.cmd("TRAIN %d %d %d" % (w_us, n, gap_us), "TRAIN_DONE,",
                     timeout=n * (w_us + gap_us) * 1e-6 + 60)
        _, nn, sum_us, span_us, duty_ppm = r.split(",")
        return dict(n=int(nn), sum_on_s=int(sum_us) * 1e-6,
                    span_s=int(span_us) * 1e-6, duty=int(duty_ppm) * 1e-6)


class RigIna219Meter:
    """INA219 đọc NGAY TRÊN board phát xung (pulse_fw-1.2), cùng một cổng serial.

    Firmware lấy mẫu INA219 theo cờ CNVR, gắn nhãn thời gian mỗi phép chuyển đổi
    bằng systimer chung, rồi:
      * MSTART/MREAD  — trung bình MỌI phép trong một khoảng tự do (dùng cho P_off);
      * MWIN k        — trung bình chỉ các phép có cửa sổ shunt NẰM TRỌN trong
                        plateau/train vừa chạy; các phép vắt qua mép bị loại,
                        không âm thầm pha loãng P_plat.
    Công suất firmware tính bằng R_shunt của nó (lệnh RSHUNT); host gửi RSHUNT
    lúc khởi tạo, KIỂM giá trị vọng lại ở mọi dòng, và vẫn quy đổi lại
    P = P_fw · r_fw / r_shunt cho chắc.
    """

    MIN_N_IN = 3
    SETTLE_S = 0.5          # > 1 cặp shunt+bus (136,2 ms) + trễ CNVR: bỏ đuôi tải

    def __init__(self, rig, r_shunt_ohm):
        self.rig = rig
        self.r = float(r_shunt_ohm)
        echo = rig.query("RSHUNT %.5f" % self.r, "OK,rshunt")
        r_fw = float(echo.split(",")[2])
        if abs(r_fw - self.r) > 1e-5 * max(1.0, self.r):
            raise RuntimeError("RSHUNT vọng lại %r ≠ %r" % (r_fw, self.r))

    def _scale(self, p_mw, r_fw):
        if abs(r_fw - self.r) > 1e-5 * max(1.0, self.r):
            raise RuntimeError("firmware đang dùng R_shunt=%g, host=%g — ai đó đã "
                               "đổi RSHUNT giữa chừng" % (r_fw, self.r))
        return p_mw * r_fw / self.r

    @staticmethod
    def parse_mread(line):
        f = line.split(",")
        if f[0] != "MREAD" or len(f) != 10:
            raise ValueError("dòng MREAD sai định dạng: %r" % line)
        return dict(n=int(f[1]), Vbus_V=float(f[2]), Vsh_mV=float(f[3]),
                    I_mA=float(f[4]), P_mW=float(f[5]), n_sat=int(f[6]),
                    n_ovf=int(f[7]), span_ms=int(f[8]), r_fw=float(f[9]))

    @staticmethod
    def parse_mwin(line):
        f = line.split(",")
        if f[0] != "MWIN" or len(f) != 12:
            raise ValueError("dòng MWIN sai định dạng: %r" % line)
        return dict(k=int(f[1]), n_in=int(f[2]), n_span=int(f[3]),
                    Vbus_V=float(f[4]), Vsh_mV=float(f[5]), I_mA=float(f[6]),
                    P_mW=float(f[7]), n_sat=int(f[8]), t0_us=int(f[9]),
                    t1_us=int(f[10]), r_fw=float(f[11]))

    def _finish(self, d, n_key):
        if d["n_sat"] > 0:
            raise RuntimeError("shunt BÃO HOÀ (PGA/8 ±320 mV) ở %d phép — số đọc "
                               "vô nghĩa, kiểm R_shunt/dòng: %r" % (d["n_sat"], d))
        if d[n_key] < self.MIN_N_IN:
            raise RuntimeError("chỉ %d phép chuyển đổi hợp lệ (< %d): cửa sổ quá "
                               "ngắn so với 136 ms/cặp: %r"
                               % (d[n_key], self.MIN_N_IN, d))
        p_mw = self._scale(d["P_mW"], d["r_fw"])
        # I quy đổi theo R của host (firmware tính I = Vsh / r_fw)
        d.update(P_W=p_mw * 1e-3, I_A=d["Vsh_mV"] / self.r * 1e-3)
        return d

    def off_mean(self, seconds):
        self.rig.keepalive_wait(self.SETTLE_S)
        self.rig.query("MSTART", "OK,mstart")
        self.rig.keepalive_wait(seconds)
        d = self.parse_mread(self.rig.query("MREAD", "MREAD,"))
        return self._finish(d, "n")

    def window_mean(self, k=0):
        # đợi phép chuyển đổi cuối cùng (kết thúc ≤ t1 + 136 ms + trễ) vào ring
        self.rig.keepalive_wait(self.SETTLE_S)
        d = self.parse_mwin(self.rig.query("MWIN %d" % k, "MWIN,"))
        return self._finish(d, "n_in")

    def mdump(self, ms):
        """P1b: mọi phép chuyển đổi trong `ms` cuối, có nhãn thời gian CNVR. I quy đổi theo R_shunt của host."""
        lines = self.rig.collect("MDUMP %d" % int(ms), "MDUMP_DONE", timeout=ms / 1000 + 60)
        t, b, s, i = e1_host.parse_mdump(lines)
        return t, b, s, s * 0.01 / self.r            # mA = Vsh[mV] / R; raw_sh LSB 10 uV

    def temps(self):
        """P1b: DS18B20 (GPIO5). Trả list nhiệt độ °C; [] nếu chưa lắp."""
        f = self.rig.query("TEMP", "TEMP,", timeout=10).split(",")
        return [float(x.split(":")[1]) for x in f[2:] if ":" in x]


class SimPulseRig:
    def __init__(self, rng):
        self.rng = rng

    def config(self):
        return "CONFIG,6,240,2000,task,0,1000,60000  (MÔ PHỎNG)"

    def off(self):
        return "OK,off"

    def plateau(self, ms):
        return ms * 1e-3 * (1 + self.rng.gauss(0, 2e-5))

    def train(self, w_us, n, gap_us):
        # jitter thực tế: mỗi xung lệch vài µs so với yêu cầu
        on = sum(w_us * 1e-6 * (1 + self.rng.gauss(0, 3e-3)) for _ in range(n))
        span = on + n * gap_us * 1e-6 * (1 + self.rng.gauss(0, 1e-4))
        return dict(n=n, sum_on_s=on, span_s=span, duty=on / span)


# ══════════════════════════ một điểm lưới ══════════════════════════
def run_point(rig, inst, w_ms, d_pct, reps, cfg, sim_rng=None, gap_us=None, n_lock=None):
    """Trả danh sách `reps` giá trị α cho một điểm (w, D)."""
    w_s = w_ms * 1e-3
    gap_s = (gap_us_for(w_ms, d_pct) if gap_us is None else gap_us) * 1e-6
    n_pulse = int(n_lock) if n_lock else max(1, int(round(cfg["train_s"] / (w_s + gap_s))))

    alphas, rows = [], []
    for r in range(reps):
        # --- P_off ---
        rig.off()
        if sim_rng is not None:
            p_off = simulate_reading(inst, cfg["p_on"], cfg["p_base"], 0, 0,
                                     cfg["off_s"], sim_rng)
        else:
            m_off = cfg["meter"].off_mean(cfg["off_s"])
            p_off = m_off["P_W"]

        # --- P_plat ---
        if sim_rng is not None:
            rig.plateau(int(cfg["plat_s"] * 1000))
            p_plat = simulate_reading(inst, cfg["p_on"], cfg["p_base"], 1.0, 0,
                                      cfg["plat_s"], sim_rng)
        else:
            # MWIN 0: chỉ các phép chuyển đổi nằm TRỌN trong plateau
            rig.plateau(int(cfg["plat_s"] * 1000))
            m_plat = cfg["meter"].window_mean(0)
            p_plat = m_plat["P_W"]

        # --- P_train ---
        if sim_rng is not None:
            tr = rig.train(int(round(w_s * 1e6)), n_pulse, int(round(gap_s * 1e6)))
            p_train = simulate_reading(inst, cfg["p_on"], cfg["p_base"], w_s,
                                       gap_s, cfg["train_s"], sim_rng)
        else:
            temp_plat = cfg["meter"].temps()
            tr = rig.train(int(round(w_s * 1e6)), n_pulse, int(round(gap_s * 1e6)))
            m_train = cfg["meter"].window_mean(0)
            p_train = m_train["P_W"]
            temp_train = cfg["meter"].temps()
            # P1b: mọi cửa sổ có nhãn CNVR -> Tr, K, ước lượng M3 (đếm mọi cửa sổ) từ DÒNG
            span_ms = (m_train["t1_us"] - m_train["t0_us"]) / 1000.0
            t_us, _, _, i_mA = cfg["meter"].mdump(span_ms + 4000)
            per = e1_host.cnvr_period(t_us)
            P_us = e1_host.train_period_us(tr["span_s"] * 1e6, tr["n"], tr["sum_on_s"] * 1e6)
            # P1c (R-M1): corrected resonance set, Tc = Tr/2 constrained; was e1_host.beats(Tr, P, N) with b <= 8
            w_meas_us = tr["sum_on_s"] * 1e6 / max(tr["n"], 1)
            bk = e1_host.beats_v3(per["Tr_us"], P_us, w_meas_us, per["Tr_us"] / 2, cfg["N_win"](span_ms))
            # P1c (R-M2): Model-2 prediction for this run from the fitted window times (THEORY_22_v3 §4.3 rule 1)
            st = e1_host.fitted_window_starts_us(t_us, cfg["t_sh_us"], cfg["t_bus_us"])
            var_m2 = e1_host.predicted_var_m2_from_starts(st / 1000.0, m_train["t0_us"] / 1000.0, P_us / 1000.0, w_meas_us / 1000.0,
                                                          tr["n"], per["Tr_us"] / 2000.0, per["Tr_us"] / 1000.0)
            m3 = e1_host.alpha_I_m3(t_us, i_mA, m_off["I_A"] * 1e3, m_plat["I_A"] * 1e3, m_train["t0_us"], m_train["t1_us"],
                                    tr["sum_on_s"] * 1e6, per["Tr_us"], cfg["t_sh_us"], cfg["t_bus_us"])

        d_meas = tr["duty"]
        denom = d_meas * (p_plat - p_off)
        alpha = float("nan") if denom == 0 else (p_train - p_off) / denom - 1.0
        alphas.append(alpha)
        rows.append(dict(rep=r + 1, w_ms=w_ms, D_pct=d_pct,
                         n_pulse=n_pulse, gap_ms=round(gap_s * 1e3, 4),
                         D_meas=round(d_meas, 8),
                         P_off_W=round(p_off, 6), P_plat_W=round(p_plat, 6),
                         P_train_W=round(p_train, 6), alpha=round(alpha, 6)))
        if sim_rng is None:
            i_off, i_plat, i_tr = m_off["I_A"], m_plat["I_A"], m_train["I_A"]
            den_i = d_meas * (i_plat - i_off)
            rows[-1].update(alpha_P_mwin=round(alpha, 6),
                            alpha_I_mwin=round((i_tr - i_off) / den_i - 1.0, 6) if den_i else float("nan"),
                            alpha_I_m3=round(m3["alpha_I"], 6), n_windows_m3=m3["n_windows"],
                            Tr_us=round(per["Tr_us"], 3), se_Tr_us=round(per["se_Tr_us"], 4), cnvr_jitter_us=round(per["jitter_rms_us"], 1),
                            P_us=round(P_us, 2), rho=round(bk["rho"], 8), K=round(bk["K"], 4), res_a=bk["a"], res_b=bk["b"],
                            K_b_stop=bk["b_stop"], sd_pred_m2_run=round(math.sqrt(max(var_m2, 0.0)), 7),
                            T_plat_C=";".join("%.3f" % x for x in temp_plat), T_train_C=";".join("%.3f" % x for x in temp_train))
            rows[-1].update(n_off=m_off["n"], n_in_plat=m_plat["n_in"],
                            n_span_plat=m_plat["n_span"],
                            n_in_train=m_train["n_in"],
                            n_span_train=m_train["n_span"],
                            Vbus_plat_V=round(m_plat["Vbus_V"], 4),
                            I_plat_A=round(m_plat["I_A"], 6))
    return alphas, rows


def check_rig(rig):
    """Từ chối chạy trên firmware cũ hoặc INA219 chưa sẵn sàng. Trả dict CONFIG."""
    fw = rig.version()
    f = rig.config().split(",")
    cfg = dict(fw=fw, pulse_gpio=int(f[1]), dispatch=f[4], loop_core=int(f[8]), isr_core=int(f[9]),
               ina_ok=int(f[10]), ina_cfg=f[11], r_shunt_fw=float(f[12]),
               t_sh_us=int(f[13]), t_bus_us=int(f[14]), n_ds18b20=int(f[15]))
    bad = []
    if not fw.startswith("pulse_fw-1.2"):
        bad.append("firmware %s ≠ pulse_fw-1.2 (1.0 đo meas_us SAI; 1.1 lái GPIO4 đã bỏ và chặn xung ở 60 ms)" % fw)
    if cfg["pulse_gpio"] != 6:
        bad.append("chân xung GPIO%d ≠ GPIO6 (mạch gate nối GPIO6 từ 1.2)" % cfg["pulse_gpio"])
    if cfg["dispatch"] != "gptimer_isr":
        bad.append("dispatch %s ≠ gptimer_isr" % cfg["dispatch"])
    if cfg["ina_ok"] != 1:
        bad.append("INA219 chưa sẵn sàng (ina_ok=0) — chạy I2CSCAN")
    if bad:
        raise RuntimeError("; ".join(bad))
    return cfg


def dcdc_check(args):
    """P1b: --dcdc-check. Đo điện trở nguồn từ plateau so với tắt tải, rồi in cận |δ_dc| ≤ R_src·I_on·(1−D)/V_on
    cho từng D của lưới. Phần thứ hai trong mô tả gốc (plateau thứ hai ở dòng trung bình bằng train) cần một tải
    thứ hai do người lắp: KHÔNG tự động hoá ở đây. Ghi JSON vào --out."""
    rig = PulseRig(args.pulse_port)
    check_rig(rig)
    meter = RigIna219Meter(rig, args.r_shunt)
    rows = []
    for r in range(args.dcdc_reps):
        rig.off()
        m_off = meter.off_mean(10.0)
        rig.plateau(10000)
        m_on = meter.window_mean(0)
        rig.off()
        for d in sorted({0.05, 0.10, 0.25}):
            rows.append(dict(rep=r + 1, D=d, V_off=m_off["Vbus_V"], V_on=m_on["Vbus_V"], I_on_A=m_on["I_A"] - m_off["I_A"],
                             **e1_host.dcdc_bound(m_off["Vbus_V"], m_on["Vbus_V"], m_on["I_A"] - m_off["I_A"], d)))
    out = pathlib.Path(args.out); out.mkdir(parents=True, exist_ok=True)
    (out / "dcdc_check.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
    for x in rows:
        print("rep %d D=%.2f  R_src=%.4f Ω  |δ_dc| ≤ %.4f %%" % (x["rep"], x["D"], x["R_src_ohm"], 100 * x["delta_dc_bound"]))
    return 0


def measure_tr(args):
    """P1b: --measure-tr S. Gom nhãn thời gian CNVR S giây (MDUMP từng khúc 240 s < vòng ring 2048 × 136 ms),
    tính Tr và độ lệch Allan của đồng hồ chuyển đổi. Không đóng cắt tải. Ghi JSON vào --out."""
    rig = PulseRig(args.pulse_port)
    check_rig(rig)
    meter = RigIna219Meter(rig, args.r_shunt)
    rig.off()
    ts, last = [], -1.0
    t_end = time.monotonic() + args.measure_tr
    while time.monotonic() < t_end:
        chunk = min(240.0, max(1.0, t_end - time.monotonic()))
        rig.keepalive_wait(chunk)
        t, _, _, _ = meter.mdump(chunk * 1000 + 2000)
        new = t[t > last]
        ts.extend(new.tolist())
        if len(new):
            last = float(new[-1])
        # 04-12-2026: lưu từng khúc để tiến trình bị dừng giữa chừng không mất dữ liệu
        ck = pathlib.Path(args.out); ck.mkdir(parents=True, exist_ok=True)
        (ck / "tr_partial.json").write_text(json.dumps(dict(t_us=ts, seconds_target=args.measure_tr)), encoding="utf-8")
    t = np.array(sorted(set(ts)))
    res = dict(period=e1_host.cnvr_period(t), allan=e1_host.allan_tr(t), n=len(t), seconds=args.measure_tr)
    out = pathlib.Path(args.out); out.mkdir(parents=True, exist_ok=True)
    (out / "tr_allan.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res["period"], indent=1))
    return 0


def selftest(args):
    """Kiểm đường ống thật mà KHÔNG đóng cắt tải. Trả mã thoát."""
    rig = PulseRig(args.pulse_port)
    try:
        cfg = check_rig(rig)
    except RuntimeError as e:
        print("SELFTEST FAIL:", e)
        return 1
    print("CONFIG:", cfg)
    meter = RigIna219Meter(rig, args.r_shunt)
    print("METER :", rig.query("METER", "METER,"))
    m = meter.off_mean(3.0)
    print("MREAD 3 s: n=%d  Vbus=%.4f V  Vsh=%.4f mV  I=%.4f mA  P=%.4f mW  "
          "sat=%d ovf=%d  (R_shunt host %.5f Ω)"
          % (m["n"], m["Vbus_V"], m["Vsh_mV"], m["I_A"] * 1e3, m["P_W"] * 1e3,
             m["n_sat"], m["n_ovf"], args.r_shunt))
    rig.off()
    t, _, _, _ = meter.mdump(3000)
    print("MDUMP 3 s:", len(t), "phép; Tr =", e1_host.cnvr_period(t) if len(t) >= 3 else "chưa đủ phép")
    print("TEMP  :", meter.temps())
    rig.off()
    print("SELFTEST OK")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true",
                    help="không cần phần cứng; dùng mô hình cảm biến ĐÃ ĐO")
    ap.add_argument("--instrument", choices=["ina3221", "ina219", "ina219_c2b"], default="ina219",
                    help="ina219 = giàn B1 (MODE 111, CNVR; P1b); ina219_c2b = mô hình cũ của giàn Deep3")
    ap.add_argument("--pulse-port")
    ap.add_argument("--meter-port")
    ap.add_argument("--r-ohm", type=float, default=10.0)
    ap.add_argument("--v-load", type=float, default=4.984)
    ap.add_argument("--p-base", type=float, default=0.0,
                    help="công suất nền của nhánh tải khi TẮT (W)")
    ap.add_argument("--reps", type=int, default=REPS_DEFAULT)
    ap.add_argument("--grid-csv", default=None,
                    help="lưới E1 (P1/E1_GRID_DRAFT.csv; bản chốt ở PREREG P2). Không có thì dùng lưới cũ")
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--off-s", type=float, default=30.0)
    ap.add_argument("--plat-s", type=float, default=30.0)
    ap.add_argument("--train-s", type=float, default=60.0)
    ap.add_argument("--quick", action="store_true",
                    help="dry-run nhanh: rút ngắn thời lượng, chỉ để soi đường ống")
    ap.add_argument("--r-shunt", type=float, default=0.100,
                    help="R_shunt của module INA219 (Ω). PHẢI là số ĐO trên bàn "
                         "theo RIG_REBUILD_CHECKLIST §2.3 (phương pháp tỉ số với "
                         "R_ref); 0,100 chỉ là danh định R100 trên module")
    ap.add_argument("--selftest", action="store_true",
                    help="mở cổng, CONFIG + MSTART/MREAD 3 s, KHÔNG đóng cắt tải")
    ap.add_argument("--dcdc-check", action="store_true",
                    help="đo R nguồn (plateau so với tắt) và in cận δ_dc theo D; không chạy lưới")
    ap.add_argument("--dcdc-reps", type=int, default=3)
    ap.add_argument("--measure-tr", type=float, default=None, metavar="S",
                    help="chỉ ghi nhãn CNVR S giây, tính Tr và Allan; không đóng cắt tải")
    ap.add_argument("--out", default=None,
                    help="mặc định: dry-run → results_22/b2_ratio (dự đoán đặt "
                         "trước); chạy thật → results_22/b2_ratio/real_<giờ>")
    args = ap.parse_args()

    if args.out is None:
        args.out = str(OUT_DIR / "b2_ratio") if args.dry_run else str(
            OUT_DIR / "b2_ratio" / ("real_" + time.strftime("%Y%m%d_%H%M%S")))
    if not args.dry_run and not args.pulse_port:
        sys.exit("cần --pulse-port, hoặc --dry-run")
    if not args.dry_run:
        if args.instrument != "ina219":
            sys.exit("chạy thật mới hỗ trợ --instrument ina219 (INA219 trên board "
                     "pulse_fw-1.2); INA3221/Orin chưa có đường đọc")
        if args.meter_port is None:
            args.meter_port = args.pulse_port
        if args.meter_port != args.pulse_port:
            sys.exit("--meter-port khác --pulse-port: đồng hồ ở cổng riêng CHƯA "
                     "được viết. Với giàn B1, INA219 đọc ngay trên board xung ⇒ "
                     "dùng cùng một cổng.")
    if args.selftest:
        sys.exit(selftest(args))
    if args.dcdc_check:
        sys.exit(dcdc_check(args))
    if args.measure_tr:
        sys.exit(measure_tr(args))

    inst = {"ina3221": INA3221, "ina219": INA219_B1, "ina219_c2b": INA219}[args.instrument]
    if args.quick:
        args.off_s, args.plat_s, args.train_s = 5.0, 5.0, 10.0

    rng = random.Random(args.seed)
    nprng = np.random.default_rng(args.seed)
    rig = SimPulseRig(rng) if args.dry_run else PulseRig(args.pulse_port)

    p_on = args.v_load ** 2 / args.r_ohm
    cfg = dict(p_on=p_on, p_base=args.p_base, off_s=args.off_s,
               plat_s=args.plat_s, train_s=args.train_s)
    if not args.dry_run:
        rc = check_rig(rig)
        cfg["meter"] = RigIna219Meter(rig, args.r_shunt)
        cfg["t_sh_us"], cfg["t_bus_us"] = rc["t_sh_us"], rc["t_bus_us"]
        cfg["N_win"] = lambda span_ms: max(1, int(round(span_ms * 1000 / (rc["t_sh_us"] + rc["t_bus_us"]))))

    if args.grid_csv:
        points = load_grid_csv(args.grid_csv)
    else:
        points = [(w, d, gap_us_for(w, d), "w%g_D%g" % (w, d)) for w in GRID_W_MS for d in GRID_D_PCT]
    rng.shuffle(points)

    results, rows = [], []
    t0 = time.time()
    for i, (w, d, gap_us, point_id) in enumerate(points, 1):
        if not MIN_GAP_US <= gap_us <= MAX_GAP_US:   # chốt gap của firmware
            continue
        al, rr = run_point(rig, inst, w, d, args.reps, cfg,
                           sim_rng=nprng if args.dry_run else None, gap_us=gap_us, n_lock=LOCKED_N.get(point_id))
        rows.extend(rr)
        good = [a for a in al if not math.isnan(a)]
        results.append(dict(
            point_id=point_id, w_ms=w, D_pct=d, gap_us=gap_us, n=len(good),
            w_over_conv_stride=round(w * 1e-3 / inst["conv_stride_s"], 4),
            w_over_avg_window=round(w * 1e-3 /
                                    (inst["conv_stride_s"] * inst["avg_n"]), 6),
            alpha_mean=round(statistics.fmean(good), 6) if good else None,
            alpha_sd=round(statistics.pstdev(good), 6) if len(good) > 1 else None,
            alpha_sem=round(statistics.pstdev(good) / math.sqrt(len(good)), 6)
                      if len(good) > 1 else None,
            alpha_min=round(min(good), 6) if good else None,
            alpha_max=round(max(good), 6) if good else None,
        ))
        print("[%2d/%2d] w=%6.2f ms  D=%4.1f%%  α = %+.4f ± %.4f  (n=%d)"
              % (i, len(points), w, d,
                 results[-1]["alpha_mean"] or float("nan"),
                 results[-1]["alpha_sd"] or 0.0, len(good)), flush=True)

    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    payload = {
        "simulated": bool(args.dry_run),
        "CANH_BAO": ("SỐ MÔ PHỎNG — KHÔNG ĐƯỢC TRÍCH DẪN NHƯ SỐ ĐO. Sinh ra để "
                     "soi đường ống phân tích và để có DỰ ĐOÁN ĐẶT TRƯỚC cho α "
                     "trước khi có phần cứng.") if args.dry_run else None,
        "tao_luc": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "giao_thuc": "B2 v2 — chuỗi xung + tỉ số plateau",
        "cong_thuc": "alpha = (P_train - P_off) / (D_do * (P_plat - P_off)) - 1",
        "instrument": inst,
        "rig_config": rig.config(),
        "tham_so": {k: getattr(args, k) for k in
                    ("instrument", "r_ohm", "v_load", "p_base", "reps", "seed",
                     "off_s", "plat_s", "train_s")},
        **({} if args.dry_run else {
            "r_shunt_ohm": args.r_shunt, "port": args.pulse_port,
            "fw_version": rig.version(),
            "luu_y": "P tính bằng R_shunt host; MWIN chỉ lấy phép chuyển đổi "
                     "nằm trọn trong plateau/train"}),
        "P_on_W": round(p_on, 5),
        "n_diem": len(results),
        "reps_moi_diem": args.reps,
        "thoi_gian_chay_s": round(time.time() - t0, 1),
        "ket_qua": results,
    }
    with io.open(out / "b2_ratio_results.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=1, ensure_ascii=False)
    with io.open(out / "b2_ratio_runs.csv", "w", encoding="utf-8", newline="") as f:
        if rows:
            f.write(",".join(rows[0].keys()) + "\n")
            for r in rows:
                f.write(",".join(str(v) for v in r.values()) + "\n")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7.2, 4.6))
        for d in sorted({r["D_pct"] for r in results}):
            sel = sorted([r for r in results if r["D_pct"] == d],
                         key=lambda r: r["w_over_conv_stride"])
            if not sel:
                continue
            ax.errorbar([r["w_over_conv_stride"] for r in sel],
                        [100 * (r["alpha_mean"] or 0) for r in sel],
                        yerr=[100 * (r["alpha_sd"] or 0) for r in sel],
                        marker="o", ms=4, capsize=2, label="D = %g %%" % d)
        ax.axhline(0, color="k", lw=.8)
        ax.axvline(1.0, ls=":", color="#c0392b", lw=1,
                   label="w = bước lược (%.0f µs)" % (inst["conv_stride_s"] * 1e6))
        ax.set_xscale("log")
        ax.set_xlabel("w / bước lấy mẫu của cảm biến")
        ax.set_ylabel(r"$\alpha$  (%)")
        ax.set_title("Sai số aliasing tương đối — %s%s"
                     % (inst["name"], "  [MÔ PHỎNG]" if args.dry_run else ""))
        ax.legend(fontsize=8); ax.grid(alpha=.3, which="both")
        fig.tight_layout()
        fig.savefig(out / "b2_ratio_alpha.png", dpi=200)
        plt.close(fig)
    except Exception as e:                                  # noqa: BLE001
        print("(bỏ qua hình: %s)" % e)

    print("\n→ %s" % (out / "b2_ratio_results.json"))
    if args.dry_run:
        print("⚠ MÔ PHỎNG — mọi số trên là DỰ ĐOÁN ĐẶT TRƯỚC, không phải phép đo.")


if __name__ == "__main__":
    main()
