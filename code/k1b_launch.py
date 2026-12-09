#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k1b_launch.py — launcher cho job K1b (P3R, 09-12-2026). KHÔNG đổi code đã băm (k1b_campaign.py vẫn tự kiểm lock).

Lý do: chạy từ Task Scheduler (ưu tiên 7, process nền), sau 5–10 phút MDUMP chậm dần (85 → 154 → 179 s/run) rồi timeout
(run 5, run 9 của k1b_W13); cùng lệnh MDUMP chạy tay từ phiên tương tác mất 2,6 s. Nghi Windows tiết lưu (EcoQoS /
power throttling) process nền. Launcher: tắt power throttling cho chính process (SetProcessInformation,
ProcessPowerThrottling), đặt NORMAL_PRIORITY_CLASS, rồi gọi k1b_campaign.main() với nguyên tham số dòng lệnh."""
import ctypes
import sys
from ctypes import wintypes
from pathlib import Path


class PPTS(ctypes.Structure):
    _fields_ = [("Version", wintypes.ULONG), ("ControlMask", wintypes.ULONG), ("StateMask", wintypes.ULONG)]


def no_throttle():
    k = ctypes.windll.kernel32
    h = k.GetCurrentProcess()
    st = PPTS(1, 0x1 | 0x4, 0)            # EXECUTION_SPEED | IGNORE_TIMER_RESOLUTION, state 0 = tắt tiết lưu
    ok1 = k.SetProcessInformation(h, 4, ctypes.byref(st), ctypes.sizeof(st))
    ok2 = k.SetPriorityClass(h, 0x20)     # NORMAL_PRIORITY_CLASS
    return bool(ok1), bool(ok2)


if __name__ == "__main__":
    r = no_throttle()
    print("k1b_launch: power throttling off=%s, normal priority=%s" % r, flush=True)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import k1b_campaign
    sys.exit(k1b_campaign.main())
