#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k2_orin.py — Đề tài 22, K2. Chạy TRÊN Orin (dat@100.72.207.8), thư mục ~/topic22_k2/.

MỘT đường đọc duy nhất: vòng hỏi I2C_RDWR (giao dịch ghép, ina3221_read.INA3221) đọc thanh ghi Mask/Enable 0x0F
(bit 0 = CVRF; đọc thanh ghi này xoá cờ) và thanh ghi shunt kênh 2 (VDD_CPU_GPU_CV, 0x03); cứ 64 vòng đọc thêm bus
kênh 2 (0x04) để ghi sổ. Thời điểm = time.monotonic() (CLOCK_MONOTONIC, cùng đồng hồ với gemm_load).
Không đọc sysfs song song, trừ lệnh `sysfs_check` (đối chiếu một lần, có khai).

Lệnh:
  run   --label L --P s --w s --n N [--pre 9 --post 7] [--t0 abs_mono]  -> data/<L>.npz + data/<L>.json
  job   --plan plan.json  (resume theo state.json, dừng an toàn khi nhiệt, tạm hoãn quanh timer bảo trì)
  sysfs_check --dur 300   (đọc thô + logger sysfs 1 Hz song song, có tải bật/tắt)
  idle  --dur s           (chỉ đọc thô, không tải)
"""
import argparse, json, os, random, subprocess, sys, threading, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ina3221_read import INA3221  # noqa: E402

ROOT = os.path.expanduser('~/topic22_k2')
DATA = os.path.join(ROOT, 'data')
GEMM = os.path.join(HERE, 'gemm_load')
GEMM_ITERS = 20000
HWMON = '/sys/bus/i2c/drivers/ina3221/1-0040/hwmon/hwmon1'
MAINT_UNITS = ['apt-daily', 'apt-daily-upgrade', 'fwupd-refresh', 'man-db', 'logrotate', 'dpkg-db-backup',
               'fstrim', 'e2scrub_all', 'motd-news', 'update-notifier-download', 'update-notifier-motd',
               'systemd-tmpfiles-clean', 'anacron']   # chỉ đơn vị oneshot; packagekit là daemon thường trực
TEMP_STOP_C = 85.0
TEMP_RESUME_C = 72.0


def temps():
    out = {}
    for z in range(9):
        p = '/sys/devices/virtual/thermal/thermal_zone%d' % z
        try:
            out[open(p + '/type').read().strip()] = int(open(p + '/temp').read()) / 1000.0
        except Exception:
            pass
    return out


def ssh_sessions():
    try:
        r = subprocess.run(['pgrep', '-c', '-f', 'sshd: dat'], capture_output=True, text=True)
        return int(r.stdout.strip() or 0)
    except Exception:
        return -1


def active_maint():
    try:
        r = subprocess.run(['systemctl', 'list-units', '--type=service', '--state=active,activating', '--no-legend',
                            '--plain', '--no-pager'], capture_output=True, text=True, timeout=10)
        act = [l.split()[0] for l in r.stdout.splitlines() if l.strip()]
    except Exception:
        return ['?']
    return [u for u in act if any(u.startswith(m + '.') for m in MAINT_UNITS)]


def journal_maint(since_wall, until_wall):
    """Đơn vị bảo trì khởi động/kết thúc trong [since, until] (journal, không cần sudo nếu thuộc nhóm adm)."""
    try:
        r = subprocess.run(['journalctl', '--no-pager', '-q', '-o', 'short-unix', '--since', '@%d' % int(since_wall),
                            '--until', '@%d' % int(until_wall + 1)], capture_output=True, text=True, timeout=20)
    except Exception:
        return ['?']
    hits = []
    for l in r.stdout.splitlines():
        if ('Starting' in l or 'Started' in l or 'Finished' in l or 'Deactivated' in l) and \
                any((m + '.service') in l or (m + '.timer') in l for m in MAINT_UNITS):
            hits.append(l[:160])
    return hits


def next_timer_window():
    """(giây tới lần chạy timer bảo trì gần nhất). Dùng để tạm hoãn job quanh timer."""
    try:
        r = subprocess.run(['systemctl', 'list-timers', '--all', '--no-legend', '--no-pager', '-o', 'json'],
                           capture_output=True, text=True, timeout=10)
        js = json.loads(r.stdout)
    except Exception:
        return None
    now_us = time.time() * 1e6
    best = None
    for t in js:
        unit = t.get('activates', '') or ''
        if not any(unit.startswith(m + '.') for m in MAINT_UNITS):
            continue
        nxt = t.get('next')
        if not nxt:
            continue
        d = (nxt - now_us) / 1e6
        if best is None or d < best[0]:
            best = (d, unit)
    return best


def read_config(ina):
    return {'config': ina.read_reg(0x00), 'mask': None}


def poll(ina, t_end, stop_evt=None):
    """Vòng hỏi tới t_end (monotonic). Trả mảng (t, mask, shunt_raw_s16>>3, bus_raw or -1)."""
    T, M, S, B = [], [], [], []
    rr = ina.read_reg
    mono = time.monotonic
    k = 0
    while True:
        t = mono()
        if t >= t_end or (stop_evt is not None and stop_evt.is_set()):
            break
        m = rr(0x0F)
        s = rr(0x03)
        b = rr(0x04) if (k & 63) == 0 else -1
        T.append(t); M.append(m); S.append(s); B.append(b)
        k += 1
    s = np.array(S, dtype=np.int32)
    s = np.where(s & 0x8000, s - 65536, s) >> 3
    b = np.array(B, dtype=np.int32)
    b = np.where(b >= 0, (np.where(b & 0x8000, b - 65536, b) >> 3), -1)
    return np.array(T), np.array(M, dtype=np.int32), s.astype(np.int32), b.astype(np.int32)


def do_run(label, P, w, n, pre=9.0, post=7.0, t0=None, extra=None):
    os.makedirs(DATA, exist_ok=True)
    ina = INA3221()
    cfg0 = ina.read_reg(0x00)
    meta = dict(label=label, P=P, w=w, n=n, pre=pre, post=post, gemm_iters=GEMM_ITERS, cfg0=cfg0,
                temps0=temps(), ssh0=ssh_sessions(), maint0=active_maint(), wall0=time.time(), extra=extra or {})
    now = time.monotonic()
    if t0 is None:
        t0 = now + pre
    t_end = t0 + (n - 1) * P + w + post if n > 0 else t0 + post
    edges = os.path.join(DATA, label + '_edges.csv')
    proc = None
    if n > 0:
        proc = subprocess.Popen([GEMM, '%.6f' % t0, '%.6f' % P, '%.6f' % w, str(n), edges, str(GEMM_ITERS)],
                                stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    mid = {}

    def mid_check():
        time.sleep(max(0.0, (t_end - time.monotonic()) / 2))
        mid['ssh'] = ssh_sessions()
        mid['temps'] = temps()
    th = threading.Thread(target=mid_check, daemon=True)
    th.start()
    t, m, s, b = poll(ina, t_end)
    rc = proc.wait(timeout=30) if proc else 0
    err = proc.stderr.read().decode()[-500:] if proc else ''
    meta.update(t0=t0, t_end=t_end, rc=rc, gemm_err=err, cfg1=ina.read_reg(0x00), temps1=temps(), ssh1=ssh_sessions(),
                maint1=active_maint(), wall1=time.time(), mid=mid, n_samples=int(len(t)),
                poll_hz=float(len(t) / max(1e-9, t[-1] - t[0])) if len(t) > 1 else 0.0)
    meta['journal_maint'] = journal_maint(meta['wall0'], meta['wall1'])
    np.savez_compressed(os.path.join(DATA, label + '.npz'), t=t, mask=m, shunt=s, bus=b)
    json.dump(meta, open(os.path.join(DATA, label + '.json'), 'w'), indent=1)
    os.close(ina.fd)
    return meta


def cmd_job(plan_path):
    """plan.json: {"tlog":..,"phi0":..,"runs":[{"label","P","w","n","phase_mode":"tick|none"},...],"replace_max":3}
    Trạng thái: <plan>.state.json (done labels). Có thể dừng/khởi động lại bất kỳ lúc nào."""
    plan = json.load(open(plan_path))
    st_path = plan_path.replace('.json', '.state.json')
    st = json.load(open(st_path)) if os.path.exists(st_path) else dict(done=[], status='new', log=[])

    def save(status=None):
        if status:
            st['status'] = status
        st['updated'] = time.strftime('%Y-%m-%d %H:%M:%S')
        st['n_done'] = len(st['done'])
        st['n_total'] = len(plan['runs'])
        json.dump(st, open(st_path + '.tmp', 'w'), indent=1)
        os.replace(st_path + '.tmp', st_path)
    if st.get('status') == 'new' and plan.get('start_delay_s'):
        save('start_delay'); time.sleep(plan['start_delay_s'])   # để phiên ssh khởi chạy đóng hẳn
    rng = random.Random(plan.get('seed', 22) + len(st['done']))
    TL, phi0 = plan.get('tlog'), plan.get('phi0')
    gap = plan.get('gap_s', 3.0)
    for r in plan['runs']:
        if r['label'] in st['done']:
            continue
        if os.path.exists(os.path.join(ROOT, 'STOP')):
            save('stopped_by_file'); return
        # nhiệt
        tj = temps().get('tj-thermal', 0)
        while tj > TEMP_STOP_C or (st.get('status') == 'cooling' and tj > TEMP_RESUME_C):
            save('cooling'); time.sleep(30); tj = temps().get('tj-thermal', 0)
        # timer bảo trì sắp chạy trong khung run + 60 s -> chờ qua (tối đa 12 phút sau giờ chạy)
        dur = r.get('n', 0) * r.get('P', 0) + 20
        nt = next_timer_window()
        if nt is not None and -60 < nt[0] < dur + 60:
            save('pause_maint:%s' % nt[1]); time.sleep(max(0, nt[0]) + 600)
        while active_maint():
            save('pause_maint_active'); time.sleep(30)
        save('running:' + r['label'])
        if r.get('kind') == 'sysfs_check':
            cmd_sysfs_check(r.get('dur', 300)); st['done'].append(r['label']); save(); continue
        pre = r.get('pre', 9.0)
        t0 = None
        if r.get('phase_mode') == 'tick' and TL:
            # pha của tải so với lưới tick toàn cục φ0 + j·T_log: đều trên [0, T_log)
            base = time.monotonic() + pre
            j = np.ceil((base - phi0) / TL)
            t0 = phi0 + j * TL + rng.uniform(0, TL)
        meta = do_run(r['label'], r['P'], r['w'], r['n'], pre=pre, post=r.get('post', 7.0), t0=t0,
                      extra=dict(cell=r.get('cell'), rep=r.get('rep'), kind=r.get('kind')))
        st['done'].append(r['label'])
        st['log'].append(dict(label=r['label'], ssh=[meta['ssh0'], meta['mid'].get('ssh'), meta['ssh1']],
                              maint=meta['journal_maint'][:3], tj=meta['temps1'].get('tj-thermal'), rc=meta['rc']))
        save()
        time.sleep(gap)
    save('complete')


def cmd_sysfs_check(dur):
    """Đối chiếu một lần: đọc thô (luồng chính) + logger sysfs 1 Hz (luồng phụ, đọc curr2_input như t05_logger, nhịp
    sleep(1)) trong khi tải bật/tắt P = 3.3 s, w = 1.1 s."""
    os.makedirs(DATA, exist_ok=True)
    ina = INA3221()
    t_end = time.monotonic() + dur
    log = []
    stop = threading.Event()

    def logger():
        while not stop.is_set() and time.monotonic() < t_end - 0.5:
            ta = time.monotonic()
            v = int(open(HWMON + '/curr2_input').read())
            tb = time.monotonic()
            log.append((ta, tb, v))
            time.sleep(max(0.0, 1.0 - (time.monotonic() - ta)))   # nhịp như t05_logger (sleep phần còn lại)
    t0 = time.monotonic() + 5
    n = int((dur - 12) / 3.3)
    proc = subprocess.Popen([GEMM, '%.6f' % t0, '3.3', '1.1', str(n), os.path.join(DATA, 'sysfs_check_edges.csv'),
                             str(GEMM_ITERS)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    th = threading.Thread(target=logger, daemon=True)
    th.start()
    t, m, s, b = poll(ina, t_end)
    stop.set(); th.join(timeout=3); proc.wait(timeout=30)
    np.savez_compressed(os.path.join(DATA, 'sysfs_check.npz'), t=t, mask=m, shunt=s, bus=b, log=np.array(log))
    json.dump(dict(dur=dur, n_log=len(log), n_samples=len(t), temps=temps(), ssh=ssh_sessions()),
              open(os.path.join(DATA, 'sysfs_check.json'), 'w'), indent=1)


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest='cmd')
    a = sp.add_parser('run'); a.add_argument('--label'); a.add_argument('--P', type=float); a.add_argument('--w', type=float)
    a.add_argument('--n', type=int); a.add_argument('--pre', type=float, default=9.0); a.add_argument('--post', type=float, default=7.0)
    j = sp.add_parser('job'); j.add_argument('--plan')
    c = sp.add_parser('sysfs_check'); c.add_argument('--dur', type=float, default=300)
    i = sp.add_parser('idle'); i.add_argument('--label'); i.add_argument('--dur', type=float)
    args = ap.parse_args()
    if args.cmd == 'run':
        print(json.dumps(do_run(args.label, args.P, args.w, args.n, args.pre, args.post), default=str)[:800])
    elif args.cmd == 'job':
        cmd_job(args.plan)
    elif args.cmd == 'sysfs_check':
        cmd_sysfs_check(args.dur)
    elif args.cmd == 'idle':
        do_run(args.label, 1.0, 0.0, 0, pre=0.0, post=args.dur)


if __name__ == '__main__':
    main()
