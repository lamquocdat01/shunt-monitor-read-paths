#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""test_e1_host.py -- Topic 22 / P1b Viec 4. Offline tests of the P1b host code. No COM port is opened.

1. Unit tests of code/e1_host.py on synthetic data (seeded): Tr and Allan recovery, beat count, M3 unbiasedness.
2. A firmware emulator (FakePort) that speaks the pulse_fw-1.2 serial protocol with a simulated INA219
   (MODE 111, CNVR every 136.2 ms, shunt window 68.10 ms, latency jitter), plugged into PulseRig so that
   check_rig, selftest, --measure-tr, --dcdc-check and the real-rig branch of run_point run end to end.
Usage: python code/test_e1_host.py --seed 22      Writes P1/e1_host_test.json
"""
import argparse
import json
import math
import sys
import time
import types
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import b2_ratio_protocol as b2  # noqa: E402
import e1_host as eh  # noqa: E402
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC_US, TR_US = 68100.0, 136200.0


class FakePort:
    """pulse_fw-1.2 emulator. Virtual time = real elapsed time + time consumed by PLATEAU/TRAIN, so the load phase
    relative to the free-running conversions is set by the host's real timing, as on the rig."""

    def __init__(self, rng, i_on_mA=450.0, i_off_mA=1.0, v_off=5.06, r_src=0.15, tr_us=TR_US, tr_drift_ppm=0.0):
        self.rng, self.i_on, self.i_off, self.v_off, self.r_src = rng, i_on_mA, i_off_mA, v_off, r_src
        self.tr, self.drift = tr_us, tr_drift_ppm
        self.t_real0 = time.monotonic()
        self.extra_us = 0.0
        self.phase0 = rng.random() * tr_us
        self.on = []                 # load ON intervals (us)
        self.out = []
        self.win = {0: (0.0, 0.0)}
        self.acc_t0 = 0.0
        self.r_shunt = 0.1
        self.timeout = 0.5

    # --- clock and physics
    def now(self):
        return (time.monotonic() - self.t_real0) * 1e6 + self.extra_us

    def conv_end_times(self, t_from, t_to):
        k0 = max(0, int(math.floor((t_from - self.phase0) / self.tr)))
        k1 = int(math.floor((t_to - self.phase0) / self.tr))
        k = np.arange(k0, k1 + 1)
        return self.phase0 + k * self.tr * (1 + self.drift * 1e-6 * k * self.tr / 1e7)

    def mean_current(self, a, b):
        if b <= a:
            return self.i_off
        ov = sum(max(0.0, min(b, e) - max(a, s)) for s, e in self.on if e > a and s < b)
        return self.i_off + (self.i_on - self.i_off) * ov / (b - a)

    def conversion(self, t_end):
        """Shunt window [t_end - 2Tc, t_end - Tc], bus window [t_end - Tc, t_end]. Returns detection time and values."""
        sh_a, sh_b = t_end - 2 * TC_US, t_end - TC_US
        i = self.mean_current(sh_a, sh_b) + self.rng.normal(0, 0.05)
        ib = self.mean_current(sh_b, t_end)
        vb = self.v_off - self.r_src * ib * 1e-3
        raw_sh = int(round(i * 1e-3 * self.r_shunt / 10e-6))
        raw_bus = (int(round(vb / 0.004)) << 3) | 0x2
        t_det = t_end + self.rng.uniform(0, 2500)
        return t_det, raw_bus, raw_sh

    def convs(self, t_from, t_to):
        return [self.conversion(te) for te in self.conv_end_times(t_from, t_to)]

    # --- serial
    def write(self, data):
        for ln in data.decode().strip().split('\n'):
            self.handle(ln.strip())

    def readline(self):
        return (self.out.pop(0) + '\n').encode() if self.out else b''

    def reset_input_buffer(self):
        self.out = []

    def open(self):
        pass

    def emit(self, s):
        self.out.append(s)

    def mean_of(self, cs):
        n = len(cs)
        vb = np.mean([(b >> 3) * 0.004 for _, b, _ in cs]) if n else 0
        vs = np.mean([s * 0.01 for _, _, s in cs]) if n else 0
        prod = np.mean([(b >> 3) * 0.004 * s * 0.01 for _, b, s in cs]) if n else 0
        return n, vb, vs, prod

    def handle(self, ln):
        if ln == 'PING':
            self.emit('PONG,pulse_fw-1.2,240')
        elif ln == 'CONFIG':
            self.emit('CONFIG,6,240,2000,gptimer_isr,0,1000,60000,1,1,1,0x3FFF,%.5f,68100,68100,1' % self.r_shunt)
        elif ln == 'OFF':
            self.emit('OK,off')
        elif ln.startswith('VERBOSE'):
            self.emit('OK,verbose,0')
        elif ln.startswith('RSHUNT '):
            self.r_shunt = float(ln.split()[1])
            self.emit('OK,rshunt,%.5f' % self.r_shunt)
        elif ln == 'METER':
            t, b, s = self.conversion(self.now())
            self.emit('METER,1,0,%.4f,%.3f,%.3f,%.3f,0x%04X,%d,0,0' % ((b >> 3) * 0.004, s * 0.01, s * 0.01 / self.r_shunt, 0.0, b, s))
        elif ln == 'MSTART':
            self.acc_t0 = self.now()
            self.emit('OK,mstart,%d' % self.acc_t0)
        elif ln == 'MREAD':
            cs = self.convs(self.acc_t0 + 2 * TC_US, self.now())
            n, vb, vs, pr = self.mean_of(cs)
            self.emit('MREAD,%d,%.4f,%.4f,%.4f,%.4f,0,0,%d,%.5f' % (n, vb, vs, vs / self.r_shunt, pr / self.r_shunt, (self.now() - self.acc_t0) / 1e3, self.r_shunt))
        elif ln.startswith('PLATEAU '):
            ms = int(ln.split()[1])
            t0 = self.now()
            self.extra_us += ms * 1e3
            self.on.append((t0, t0 + ms * 1e3))
            self.win[0] = (t0, t0 + ms * 1e3)
            self.emit('PLATEAU_DONE,%d,%d' % (ms, ms * 1000))
        elif ln.startswith('TRAIN '):
            w, n, gap = (int(x) for x in ln.split()[1:])
            t = self.now() + 20.0
            first = t
            for j in range(n):
                wj = w + self.rng.normal(0, 1)
                self.on.append((t, t + wj))
                last_fall = t + wj
                t = t + wj + (gap + 30.0 if j + 1 < n else 0)          # 30 us loop overhead per period
            span = last_fall - (first - 20.0)
            self.extra_us += span
            self.win[0] = (first, last_fall)
            self.emit('TRAIN_DONE,%d,%d,%d,%d' % (n, int(n * w), int(span), int(1e6 * n * w / span)))
        elif ln.startswith('MWIN'):
            t0, t1 = self.win[0]
            cs = [c for c in self.convs(t0, t1 + 3 * TC_US) if c[0] - 2500 - 2 * TC_US >= t0 and c[0] - TC_US <= t1]
            n, vb, vs, pr = self.mean_of(cs)
            self.emit('MWIN,0,%d,%d,%.4f,%.4f,%.4f,%.4f,0,%d,%d,%.5f' % (n, n, vb, vs, vs / self.r_shunt, pr / self.r_shunt, t0, t1, self.r_shunt))
        elif ln.startswith('MDUMP '):
            ms = int(ln.split()[1])
            now = self.now()
            cs = [c for c in self.convs(now - ms * 1e3 - 3 * TC_US, now) if now - ms * 1e3 <= c[0] <= now]
            for t, b, s in cs:
                self.emit('MD,%d,0x%04X,%d,%.3f' % (t, b, s, s * 0.01 / self.r_shunt))
            self.emit('MDUMP_DONE,%d' % len(cs))
        elif ln == 'TEMP':
            self.emit('TEMP,1,28FF000000000001:%.4f' % (30 + 2 * len(self.on) / 100))
        else:
            self.emit('ERR,unknown_command')


REAL_PULSERIG = b2.PulseRig


def fake_rig(port):
    rig = REAL_PULSERIG.__new__(REAL_PULSERIG)
    rig.s = port
    rig.off()
    rig.cmd('VERBOSE 0', 'OK,verbose', timeout=5)
    return rig


def unit_tests(seed):
    rng = np.random.default_rng(seed)
    out = {}
    # Tr recovery with latency jitter and one missed CNVR
    k = np.arange(2000)
    t = 1000.0 + k * TR_US + rng.uniform(0, 2500, k.size)
    t = np.delete(t, 777)
    p = eh.cnvr_period(t)
    out['tr'] = dict(true=TR_US, est=p['Tr_us'], se=p['se_Tr_us'], missed=p['missed'], z=(p['Tr_us'] - TR_US) / p['se_Tr_us'])
    # Allan of white phase noise only: adev(tau) ~ falls as 1/tau
    al = eh.allan_tr(t)
    out['allan_slope'] = float(np.polyfit(np.log([q['tau_s'] for q in al['points']]), np.log([q['adev'] for q in al['points']]), 1)[0])
    # beat count
    b = eh.beats(TR_US, TR_US / (1 - 1 / 441), 441)
    out['beats'] = b
    # M3 unbiased by Monte Carlo over the window phase, and its SD vs t1_model.rvn
    w, P, n = 68100.0, 272400.0, 20
    vals = []
    for _ in range(4000):
        ph = rng.random() * TR_US
        ends = ph + np.arange(-3, int((n * P) / TR_US) + 6) * TR_US + 2 * TC_US
        sh_a, sh_b = ends - 2 * TC_US, ends - TC_US
        S = lambda x: np.floor(np.clip(x, 0, (n - 1) * P + w) / P) * w + np.minimum(np.clip(x, 0, (n - 1) * P + w) - np.floor(np.clip(x, 0, (n - 1) * P + w) / P) * P, w)
        cur = 1.0 + 449.0 * (S(sh_b) - S(sh_a)) / TC_US
        r = eh.alpha_I_m3(sh_b + 1250 + TC_US, cur, 1.0, 450.0, 0.0, (n - 1) * P + w, n * w, TR_US, TC_US, TC_US)
        vals.append(r['alpha_I'])
    vals = np.array(vals)
    sd_pred = math.sqrt(tm.rvn(w / 1e3, P / 1e3, n, TC_US / 1e3, TR_US / 1e3))
    out['m3'] = dict(mean=float(vals.mean()), se=float(vals.std(ddof=1) / math.sqrt(len(vals))), z=float(vals.mean() / (vals.std(ddof=1) / math.sqrt(len(vals)))),
                     sd=float(vals.std(ddof=1)), sd_pred=sd_pred)
    out['dcdc'] = eh.dcdc_bound(5.06, 4.99, 0.449, 0.25)
    out['pass'] = (abs(out['tr']['z']) < 4 and out['tr']['missed'] == 1 and out['allan_slope'] < -0.8 and abs(out['beats']['K'] - 1.0) < 1e-6
                   and abs(out['m3']['z']) < 3 and abs(out['m3']['sd'] / out['m3']['sd_pred'] - 1) < 0.08)
    return out


def emulator_tests(seed):
    res = {}
    rng = np.random.default_rng(seed + 1)
    port = FakePort(rng)
    rig = fake_rig(port)
    res['check_rig'] = b2.check_rig(rig)
    args = types.SimpleNamespace(pulse_port='FAKE', r_shunt=0.1, out=str(ROOT / 'P1' / '_e1_host_emul'), dcdc_reps=1, measure_tr=20.0)
    orig = b2.PulseRig
    b2.PulseRig = lambda port_name: fake_rig(FakePort(np.random.default_rng(seed + 2)))
    try:
        res['selftest_exit'] = b2.selftest(args)
        res['dcdc_exit'] = b2.dcdc_check(args)
        res['measure_tr_exit'] = b2.measure_tr(args)
        res['tr_allan'] = json.loads((Path(args.out) / 'tr_allan.json').read_text(encoding='utf-8'))['period']
    finally:
        b2.PulseRig = orig
    # real-rig branch of run_point, short phases
    rig = fake_rig(FakePort(np.random.default_rng(seed + 3)))
    rc = b2.check_rig(rig)
    cfg = dict(p_on=5 * 0.45, p_base=0.0, off_s=3.0, plat_s=3.0, train_s=6.0, meter=b2.RigIna219Meter(rig, 0.1),
               t_sh_us=rc['t_sh_us'], t_bus_us=rc['t_bus_us'], N_win=lambda span_ms: max(1, int(round(span_ms * 1000 / (rc['t_sh_us'] + rc['t_bus_us'])))))
    al, rows = b2.run_point(rig, b2.INA219_B1, 68.1, 25.0, 3, cfg, sim_rng=None, gap_us=b2.gap_us_for(68.1, 25.0))
    res['run_point_rows'] = rows
    keys = ['alpha_P_mwin', 'alpha_I_mwin', 'alpha_I_m3', 'Tr_us', 'K', 'res_a', 'res_b', 'T_plat_C', 'n_windows_m3']
    res['run_point_has_fields'] = all(all(k in r for k in keys) for r in rows)
    res['pass'] = (res['selftest_exit'] == 0 and res['dcdc_exit'] == 0 and res['measure_tr_exit'] == 0 and res['run_point_has_fields']
                   and abs(res['tr_allan']['Tr_us'] - TR_US) < 5)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    a = ap.parse_args()
    u = unit_tests(a.seed)
    e = emulator_tests(a.seed)
    out = dict(seed=a.seed, unit=u, emulator={k: v for k, v in e.items() if k != 'run_point_rows'}, run_point_rows=e['run_point_rows'],
               pass_all=bool(u['pass'] and e['pass']))
    (ROOT / 'P1' / 'e1_host_test.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
    print(json.dumps({'unit': u, 'emulator': {k: v for k, v in e.items() if k not in ('run_point_rows', 'check_rig')}}, indent=1, default=float)[:3000])
    for r in e['run_point_rows']:
        print({k: r.get(k) for k in ('alpha', 'alpha_I_mwin', 'alpha_I_m3', 'Tr_us', 'K', 'res_a', 'res_b', 'n_windows_m3')})
    print('PASS' if out['pass_all'] else 'FAIL')
    return 0 if out['pass_all'] else 1


if __name__ == '__main__':
    sys.exit(main())
