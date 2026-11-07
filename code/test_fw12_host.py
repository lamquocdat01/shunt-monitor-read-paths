#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""test_fw12_host.py -- Topic 22 / P1 Viec 4. Host checks for pulse_fw-1.2 with a fake rig. No serial port is opened.
Writes P1/fw12_host_test.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import b2_ratio_protocol as b2  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
GOOD = 'CONFIG,6,240,2000,gptimer_isr,0,1000,60000,1,1,1,0x3FFF,0.10000,68100,68100,2'


class Fake:
    def __init__(self, fw, cfg):
        self.fw, self.cfg = fw, cfg

    def version(self):
        return self.fw

    def config(self):
        return self.cfg


def check(fw, cfg):
    try:
        b2.check_rig(Fake(fw, cfg))
        return 'accept'
    except RuntimeError as exc:
        return 'reject: ' + str(exc)


def main():
    res = dict(
        fw12_gpio6=check('pulse_fw-1.2', GOOD),
        fw11_gpio4=check('pulse_fw-1.1', GOOD.replace('CONFIG,6', 'CONFIG,4')),
        fw11_gpio6=check('pulse_fw-1.1', GOOD),
        fw12_gpio4=check('pulse_fw-1.2', GOOD.replace('CONFIG,6', 'CONFIG,4')),
        fw12_task=check('pulse_fw-1.2', GOOD.replace('gptimer_isr', 'task')),
    )
    grid = b2.load_grid_csv(ROOT / 'P1' / 'E1_GRID_DRAFT.csv')
    res['grid_points_loaded'] = len(grid)
    res['grid_max_w_ms'] = max(g[0] for g in grid)
    res['grid_max_duty_pct'] = max(100.0 * round(g[0] * 1e3) / (round(g[0] * 1e3) + g[2]) for g in grid)
    res['gap_us_for_6p81ms_25pct'] = b2.gap_us_for(6.81, 25.0)
    res['duty_at_that_gap_pct'] = 100.0 * 6810 / (6810 + b2.gap_us_for(6.81, 25.0))
    res['pass'] = (res['fw12_gpio6'] == 'accept' and all(res[k].startswith('reject') for k in ('fw11_gpio4', 'fw11_gpio6', 'fw12_gpio4', 'fw12_task'))
                   and res['grid_max_duty_pct'] <= 25.0 and res['grid_max_w_ms'] <= 300.0)
    (ROOT / 'P1' / 'fw12_host_test.json').write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(res, indent=1, ensure_ascii=False))
    return 0 if res['pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
