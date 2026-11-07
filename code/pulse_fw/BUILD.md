# BUILD — `pulse_fw`

## Kết quả build đã KIỂM CHỨNG

**07-11-2026, `pulse_fw-1.2`, chỉ biên dịch, chưa nạp:** arduino-cli 1.5.2-rc.1, core `esp32:esp32` 3.3.11,
`--warnings all`, `--clean`: 349 978 byte (26 %), RAM tĩnh 56 584 byte (17 %), bằng đúng cỡ bản 1.1 biên dịch cùng ngày.
4 cảnh báo, đều trong thư viện OneWire và macro `GPIO_IS_VALID_GPIO`, 0 cảnh báo từ sketch. Log: `P1/fw12_build.log`.

*Các dòng dưới là lịch sử của 1.0.*

**21-09-2026, build sạch:**

```
Sketch uses 281965 bytes (21%) of program storage space. Maximum is 1310720 bytes.
Global variables use 22024 bytes (6%) of dynamic memory, leaving 305656 bytes
for local variables. Maximum is 327680 bytes.
```

0 lỗi, 0 cảnh báo với `--warnings all`.

| | |
|---|---|
| Toolchain | `arduino-cli` **1.5.2-rc.1** |
| Core | `esp32:esp32` **3.3.11** |
| FQBN | `esp32:esp32:esp32s3` |
| Firmware | `pulse_fw-1.0` |

## Lệnh

Toolchain đã cài sẵn trong workspace tại `02. Working/.tools/arduino-cli/`
(tải 21-09; core nằm ở `%LOCALAPPDATA%\Arduino15`, ~1,2 GB).

```bash
cd "D:/PhD Program/02. Working/.tools/arduino-cli"

# chỉ kiểm biên dịch — KHÔNG cần phần cứng
./arduino-cli.exe compile --fqbn esp32:esp32:esp32s3 --warnings all \
    "D:/PhD Program/02. Working/22_Millijoule_Uncertainty/code/pulse_fw"

# nạp (CHỈ sau khi mạch đã lắp và qua checklist an toàn)
./arduino-cli.exe upload -p COM<N> --fqbn esp32:esp32:esp32s3 \
    "D:/PhD Program/02. Working/22_Millijoule_Uncertainty/code/pulse_fw"
```

Cài lại từ đầu nếu cần:
```bash
./arduino-cli.exe core update-index
./arduino-cli.exe core install esp32:esp32
```

## Lỗi mà lần build thật này bắt được — đáng nhớ

Bản nháp 0.1 (05-09) được ghi trong README là **"build được"**. Nó **không build được**.

```
pulse_fw.ino:221:26: error: 'ESP_TIMER_ISR' was not declared in this scope;
                            did you mean 'ESP_TIMER_TASK'?
```

Core Arduino-ESP32 dựng với `CONFIG_ESP_TIMER_SUPPORTS_ISR_DISPATCH_METHOD` **tắt**,
và khi đó enumerator `ESP_TIMER_ISR` **không được khai báo** — nó bị cắt khỏi header,
chứ không phải bị từ chối lúc chạy. Nghĩa là:

1. không thể kiểm bằng mã trả về lúc chạy như bản 0.1 định làm — phải là `#if defined(...)`;
2. dòng "build được" trong README 05-09 là **một tuyên bố chưa bao giờ được kiểm**.

Bài học ghi vào sổ: **không ghi "build được" khi chưa chạy trình biên dịch.**

## Chế độ dispatch — phải ghi lại khi nạp

Với core hiện tại, firmware sẽ báo `READY,pulse_fw-1.0,<mhz>,task`.
`task` nghĩa là sườn xuống của xung do **bộ lập lịch FreeRTOS** phát, không phải ISR
trần — jitter lớn hơn. Đó là lý do mọi xung đều báo `meas_us` đo bằng bộ đếm chu kỳ,
và host **luôn dùng `meas_us`**, không bao giờ dùng `req_us`.

Muốn có `isr` thì phải dựng lại core với `CONFIG_ESP_TIMER_SUPPORTS_ISR_DISPATCH_METHOD=y`.
**Chưa cần**: `meas_us` đã đóng được số hạng đó bằng phép đo. Chỉ xét lại nếu
`sd(meas_us)` hoá ra lớn tới mức chi phối budget.
