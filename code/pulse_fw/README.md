# `pulse_fw` — firmware phát xung ground-truth (B1)

**Trạng thái 07-11-2026: `pulse_fw-1.2` — BUILD ĐÃ KIỂM CHỨNG, CHƯA NẠP** (CP0 #22 §4: GPIO6, `MAX_PULSE_US` 300 ms).
1.1 lưu nguyên văn ở `../pulse_fw_archive/1.1/`. Số build: `BUILD.md`.

*Dòng lịch sử:* 21-09-2026: `pulse_fw-1.0`, 281 965 byte (21 %), 0 lỗi, 0 cảnh báo; arduino-cli 1.5.2-rc.1 + core esp32 3.3.11.
Chi tiết và lệnh: **`BUILD.md`**. Linh kiện đang chờ mua (phương án A duyệt 21-09).

> ⚠ Dòng "build được" của bản nháp 0.1 (05-09) là **SAI** — bản đó không biên dịch
> được (`ESP_TIMER_ISR` không tồn tại trong core Arduino). Xem `BUILD.md` §lỗi.

## Vai trò
Đóng/cắt MOSFET vào tải trở đã biết R, tạo xung năng lượng **biết trước**:
`E_true = V_load² / R × t_on`. Dùng làm chuẩn để đo sai số aliasing của INA219/INA3221
(`code/aliasing_matrix.py`).

## Nguyên tắc thiết kế quan trọng nhất
**Độ rộng xung YÊU CẦU ≠ độ rộng xung THỰC TẾ.** Giữa hai giá trị đó có: lịch FreeRTOS,
độ trễ ngắt, thời gian chuyển mạch MOSFET. Một firmware báo về đúng con số nó được yêu cầu
là đang **tự chế ground-truth cho chính mình** — và sẽ làm lệch mọi con số aliasing suy ra
từ đó.

Nên firmware này:
- điều khiển GPIO từ **ISR của timer phần cứng** (`dispatch_method = ESP_TIMER_ISR`), không
  qua task scheduler;
- đo `t_on` **thực tế** bằng bộ đếm chu kỳ CPU (`esp_cpu_get_cycle_count`) chốt trong ISR
  ở cả hai sườn;
- báo về **CẢ HAI** giá trị mỗi xung. Host dùng giá trị ĐO. Chênh lệch giữa hai giá trị
  chính là một số hạng bất định, được `aliasing_matrix.py` thống kê lại.

## Build

Không cần nạp để kiểm tra biên dịch.

**Arduino CLI:**
```bash
arduino-cli core install esp32:esp32
arduino-cli compile --fqbn esp32:esp32:esp32s3 code/pulse_fw
```

**Arduino IDE:** mở `pulse_fw.ino`, chọn board *ESP32S3 Dev Module*, bấm Verify.

Nạp (SAU khi mạch đã lắp và qua checklist an toàn §5 của BOM):
```bash
arduino-cli upload -p COM<N> --fqbn esp32:esp32:esp32s3 code/pulse_fw
```

## Giao thức serial (115200 8N1, mỗi lệnh một dòng `\n`)

| Lệnh | Trả về |
|---|---|
| `PING` | `PONG,<fw_version>,<cpu_mhz>` |
| `CONFIG` | `CONFIG,<gpio>,<cpu_mhz>,<watchdog_ms>,<dispatch>,<switch_corr_ns>,<switch_u_ns>,<max_plateau_ms>` |
| `PULSE <us>` | `PULSE,<seq>,<req_us>,<meas_us>,<jitter_us>` |
| `TRAIN <us> <n> <gap_us>` | n dòng `PULSE,...` rồi `TRAIN_DONE,<n>,<sum_meas_us>,<span_us>,<duty_ppm>` |
| `PLATEAU <ms>` | `PLATEAU_DONE,<req_ms>,<meas_us>` — tải bật LIÊN TỤC, là mẫu so của giao thức tỉ số |
| `TWOWIDTH <us> <n> <gap_us>` | chạy TRAIN ở `w` rồi ở `2w` — để khử số hạng chuyển mạch bằng hiệu, xem `RIG_REBUILD_CHECKLIST.md` §2.5 |
| `OFF` | `OK,off` — tắt tải, xoá chốt watchdog |
| `STATUS` | `STATUS,<pulses>,<last_meas_us>,<latched>` |
| sai cú pháp | `ERR,<lý do>` |

## Chốt an toàn trong firmware

| Chốt | Giá trị | Ý nghĩa |
|---|---|---|
| `MIN_PULSE_US` | 100 µs | dưới ngưỡng này thời gian chuyển mạch chi phối |
| `MAX_PULSE_US` | 300 ms (1.1: 60 ms) | lưới E1 phải vượt cửa sổ INA219 68,10 ms |
| `MIN_GAP_US` | 1 ms | cho tụ bulk hồi phục |
| `MAX_GAP_US` | 2 s | duty 0,05 % ở w = 1 ms |
| `MAX_PLATEAU_MS` | 60 s | 10 Ω ở 5 V = **2,5 W liên tục** vào linh kiện 5 W |
| `PLATEAU_COOL_RATIO` | 1× | ép nghỉ bằng đúng thời lượng plateau vừa chạy |
| `MAX_DUTY_PCT` | 25% | chốt NHIỆT cho trở tải |
| `WATCHDOG_MS` | 2000 ms | host im lặng → **tắt tải**, chốt lại tới khi có `OFF` |

⚠ Chốt phần mềm KHÔNG thay thế **trở kéo xuống gate 10 kΩ trong phần cứng**. Khi ESP32
reset, chân GPIO thả nổi và chỉ phần cứng mới giữ MOSFET tắt được. Xem `BOM_pulse_rig.md` §5.

## Việc còn lại trước khi chạy thật
1. Lắp mạch, chạy checklist an toàn.
2. Đo R 4 dây (§3 của BOM) → cập nhật `SHUNT_REL_HALF` / hằng số R trong script phân tích.
3. `PING` → `PULSE 1000` với duty rất thấp, soi bằng oscilloscope nếu mượn được, xác nhận
   `meas_us` khớp với dạng sóng thật.
4. Chỉ khi bước 3 khớp mới chạy **`code/b2_ratio_protocol.py`**.

> `code/aliasing_matrix.py` (giao thức xung đơn) **ĐÃ BỊ THAY** ngày 21-09 —
> sàn phát hiện sự kiện đơn của các monitor này là 13–193 mJ, trong khi một xung
> 0,5 ms ở 2,5 W chỉ có 1,25 mJ. Giữ lại làm hồ sơ, không chạy.
