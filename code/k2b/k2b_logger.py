#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k2b_logger.py — Đề tài 22, K2b. Logger sysfs 1 Hz THẬT, tiến trình rời (unit riêng), chạy tự do, không biết gì về tải.
Nhịp như code/t05_logger.py: đọc xong ngủ phần còn lại của giây, time.sleep(1.0 - elapsed). Đọc file hwmon của driver nhân
(ti,ina3221), không mở /dev/i2c-1. Mỗi dòng: ta,tb,curr2_mA,in2_mV (ta, tb = CLOCK_MONOTONIC trước/sau lần đọc curr2)."""
import os, sys, time
HW = '/sys/bus/i2c/drivers/ina3221/1-0040/hwmon/hwmon1'
OUT = os.path.expanduser(sys.argv[1])
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, 'a') as f:
    while True:
        ta = time.monotonic()
        with open(HW + '/curr2_input') as g:
            i = int(g.read())
        tb = time.monotonic()
        with open(HW + '/in2_input') as g:
            v = int(g.read())
        f.write('%.6f,%.6f,%d,%d\n' % (ta, tb, i, v)); f.flush()
        time.sleep(max(0.0, 1.0 - (time.monotonic() - ta)))
