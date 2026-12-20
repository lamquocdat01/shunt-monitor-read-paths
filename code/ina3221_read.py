#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ina3221_read.py — Đề tài 22. Đọc INA3221 qua I2C_RDWR (giao dịch GHÉP, NGUYÊN TỬ).

VÌ SAO PHẢI VIẾT CÁI NÀY (bài học 21-09-2026, xem PREP_DO_REPORT §T02.6):
Cách ngây thơ — `write(fd, [reg])` rồi `read(fd, 2)` — là HAI giao dịch I2C rời.
Giữa chúng, driver hwmon `ina3221` (do tegrastats / mọi lần đọc sysfs kích hoạt)
có thể chen vào và ĐẶT LẠI con trỏ thanh ghi. Lần đọc sau đó trả về nội dung của
MỘT THANH GHI KHÁC. Quan sát thật: công suất VDD_IN nhảy lên 24,8 W và xuống
0,18 W trên một bo 15 W — đó là thanh ghi điện áp bus bị đọc nhầm thành điện áp
shunt, KHÔNG phải nhiễu.

I2C_RDWR gửi cả hai message trong MỘT lần gọi; nhân giữ khoá adapter suốt giao
dịch nên không ai chen được vào giữa.

Hệ quả cho bài: bất kỳ ai trộn hai đường truy cập (sysfs của driver + /dev/i2c thô)
mà không dùng giao dịch ghép sẽ thu được ngoại lai câm — và ngoại lai đó đi thẳng
vào trung bình. Trung vị sống sót; trung bình thì không.
"""
import ctypes, fcntl, os

I2C_SLAVE_FORCE = 0x0706
I2C_RDWR = 0x0707
I2C_M_RD = 0x0001

SHUNT_OHM = 5e-3          # shunt{1,2,3}_resistor = 5000 µΩ (đọc từ sysfs 21-09)
VSH_LSB_V = 40e-6         # LSB điện áp shunt INA3221
VBUS_LSB_V = 8e-3         # LSB điện áp bus INA3221
I_LSB_A = VSH_LSB_V / SHUNT_OHM        # = 8 mA
P_LSB_W_AT_5V = I_LSB_A * 5.0          # = 40 mW

# thanh ghi: (shunt, bus) theo kênh
REG = {1: (0x01, 0x02), 2: (0x03, 0x04), 3: (0x05, 0x06)}
REG_CONFIG = 0x00
REG_MASK_ENABLE = 0x0F


class i2c_msg(ctypes.Structure):
    _fields_ = [("addr", ctypes.c_uint16), ("flags", ctypes.c_uint16),
                ("len", ctypes.c_uint16), ("buf", ctypes.POINTER(ctypes.c_uint8))]


class i2c_rdwr_ioctl_data(ctypes.Structure):
    _fields_ = [("msgs", ctypes.POINTER(i2c_msg)), ("nmsgs", ctypes.c_uint32)]


class INA3221:
    def __init__(self, bus=1, addr=0x40):
        self.addr = addr
        self.fd = os.open("/dev/i2c-%d" % bus, os.O_RDWR)
        fcntl.ioctl(self.fd, I2C_SLAVE_FORCE, addr)

    def read_reg(self, reg):
        """Một giao dịch ghép write(1 byte)+read(2 byte). Trả u16 (big-endian của chip)."""
        wbuf = (ctypes.c_uint8 * 1)(reg)
        rbuf = (ctypes.c_uint8 * 2)()
        msgs = (i2c_msg * 2)(
            i2c_msg(self.addr, 0, 1, ctypes.cast(wbuf, ctypes.POINTER(ctypes.c_uint8))),
            i2c_msg(self.addr, I2C_M_RD, 2, ctypes.cast(rbuf, ctypes.POINTER(ctypes.c_uint8))),
        )
        data = i2c_rdwr_ioctl_data(msgs, 2)
        fcntl.ioctl(self.fd, I2C_RDWR, data)
        return (rbuf[0] << 8) | rbuf[1]

    @staticmethod
    def _s16(v):
        return v - 65536 if v & 0x8000 else v

    def shunt_V(self, ch=1):
        return (self._s16(self.read_reg(REG[ch][0])) >> 3) * VSH_LSB_V

    def bus_V(self, ch=1):
        return (self._s16(self.read_reg(REG[ch][1])) >> 3) * VBUS_LSB_V

    def power_W(self, ch=1):
        """(V_shunt/R) × V_bus. Đọc hai thanh ghi = hai giao dịch: hai đại lượng
        KHÔNG đồng thời, cách nhau ~0,3 ms. Với bus gần như hằng số thì bỏ qua được,
        nhưng phải khai khi tính bất định."""
        return self.shunt_V(ch) / SHUNT_OHM * self.bus_V(ch)

    def config(self):
        """Giải mã thanh ghi CONFIG 0x00 theo datasheet INA3221."""
        v = self.read_reg(REG_CONFIG)
        avg_tbl = [1, 4, 16, 64, 128, 256, 512, 1024]
        ct_tbl = [140, 204, 332, 588, 1100, 2116, 4156, 8244]   # µs
        ch_en = [(v >> 14) & 1, (v >> 13) & 1, (v >> 12) & 1]
        avg = avg_tbl[(v >> 9) & 0x7]
        vbus_ct = ct_tbl[(v >> 6) & 0x7]
        vsh_ct = ct_tbl[(v >> 3) & 0x7]
        mode = v & 0x7
        n_ch = sum(ch_en)
        return {"raw": "0x%04X" % v, "rst": (v >> 15) & 1, "ch_enable": ch_en,
                "avg_samples": avg, "vbus_ct_us": vbus_ct, "vsh_ct_us": vsh_ct,
                "mode": mode, "mode_desc": {7: "continuous shunt+bus"}.get(mode, str(mode)),
                "chu_ky_danh_dinh_ms": round(n_ch * (vbus_ct + vsh_ct) * avg / 1000.0, 3),
                "buoc_chuyen_doi_danh_dinh_us": round(n_ch * (vbus_ct + vsh_ct), 1)}

    def cvrf(self):
        """Đọc Mask/Enable; bit0 = CVRF. LƯU Ý: ĐỌC LÀ XOÁ cờ."""
        return self.read_reg(REG_MASK_ENABLE) & 1

    def close(self):
        os.close(self.fd)


if __name__ == "__main__":
    import json
    d = INA3221()
    print(json.dumps({
        "config": d.config(),
        "I_LSB_A": I_LSB_A, "P_LSB_W_at_5V": P_LSB_W_AT_5V,
        "VDD_IN_W": round(d.power_W(1), 4),
        "VDD_CPU_GPU_CV_W": round(d.power_W(2), 4),
        "VDD_SOC_W": round(d.power_W(3), 4),
    }, indent=1, ensure_ascii=False))
