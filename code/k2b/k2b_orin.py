#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k2b_orin.py — Đề tài 22, K2b. Job trên Orin, thư mục ~/topic22_k2b/. Dùng lại hàm của k2_orin.py (đã tag ở K2).
Tiến trình này: đọc thô I2C_RDWR (giao dịch ghép) làm chuẩn nội bộ đủ nhịp + chạy tải. Logger sysfs 1 Hz là unit KHÁC.
Lệnh: job --plan plan.json   (resume theo <plan>.state.json; dừng an toàn: touch ~/topic22_k2b/STOP)
phase_mode: 'uniform' = t0 + U(0, T_log) độc lập với logger; 'fixed' = đặt pha θ so với tick thật của logger (chỉ run sàn).
"""
import argparse, json, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import k2_orin as K
ROOT = os.path.expanduser('~/topic22_k2b')
K.ROOT = ROOT; K.DATA = os.path.join(ROOT, 'data')
LOG = os.path.join(ROOT, 'data', 'logger.csv')


def tail(sec):
    """Các dòng logger có ta > now - sec."""
    out = []
    try:
        with open(LOG, 'rb') as f:
            f.seek(0, 2); size = f.tell(); f.seek(max(0, size - int(sec * 45 + 400)))
            lines = f.read().decode(errors='ignore').splitlines()[1 if size > sec * 45 + 400 else 0:]
    except FileNotFoundError:
        return out
    t0 = time.monotonic() - sec
    for l in lines:
        p = l.split(',')
        if len(p) == 4:
            try:
                x = (float(p[0]), float(p[1]), int(p[2]), int(p[3]))
            except ValueError:
                continue
            if x[0] > t0:
                out.append(x)
    return out


def cmd_job(plan_path):
    plan = json.load(open(plan_path))
    sp = plan_path.replace('.json', '.state.json')
    st = json.load(open(sp)) if os.path.exists(sp) else dict(done=[], status='new', log=[], start_wall=time.time())

    def save(s=None):
        if s: st['status'] = s
        st.update(updated=time.strftime('%Y-%m-%d %H:%M:%S'), n_done=len(st['done']), n_total=len(plan['runs']))
        json.dump(st, open(sp + '.tmp', 'w'), indent=1); os.replace(sp + '.tmp', sp)
    if st['status'] == 'new':
        save('start_delay'); time.sleep(plan.get('start_delay_s', 30))
    rng = random.Random(plan['seed'] + len(st['done']))
    TL = plan['tlog']
    for r in plan['runs']:
        if r['label'] in st['done']:
            continue
        while True:     # cổng trước mỗi run
            if os.path.exists(os.path.join(ROOT, 'STOP')):
                save('stopped_by_file'); return
            if time.time() - st['start_wall'] > plan['deadline_h'] * 3600:
                save('deadline'); return
            tj = K.temps().get('tj-thermal', 0)
            if tj > K.TEMP_STOP_C or (st['status'] == 'cooling' and tj > K.TEMP_RESUME_C):
                save('cooling'); time.sleep(30); continue
            nt = K.next_timer_window()
            dur = r['n'] * r['P'] + 25
            if nt is not None and -60 < nt[0] < dur + 30:      # timer bảo trì rơi vào khung run: chờ qua, rồi 120 s lắng
                save('pause_maint:%s' % nt[1]); time.sleep(max(0, nt[0]) + 120); continue
            if K.active_maint():
                save('pause_maint_active'); time.sleep(60); continue
            lg = tail(5)
            if not lg:
                save('wait_logger'); time.sleep(5); continue
            break
        save('running:' + r['label'])
        pre = r.get('pre', 9.0)
        if r['phase_mode'] == 'fixed':
            lg = tail(60)
            Th = (lg[-1][0] - lg[0][0]) / (len(lg) - 1) if len(lg) > 10 else TL
            j = int((time.monotonic() + pre - lg[-1][0]) / Th) + 1
            t0 = lg[-1][0] + (j + r['theta']) * Th
        else:
            t0 = time.monotonic() + pre + rng.uniform(0, TL)
        meta = K.do_run(r['label'], r['P'], r['w'], r['n'], pre=pre, post=r.get('post', 7.0), t0=t0,
                        extra=dict(cell=r['cell'], rep=r['rep'], kind=r['kind'], theta=r.get('theta')))
        time.sleep(1.2)
        need = meta['t_end'] - meta['t0'] + 25
        with open(os.path.join(K.DATA, r['label'] + '_log.csv'), 'w') as f:
            for x in tail(need):
                f.write('%.6f,%.6f,%d,%d\n' % x)
        st['done'].append(r['label'])
        st['log'].append(dict(label=r['label'], ssh=[meta['ssh0'], meta['mid'].get('ssh'), meta['ssh1']],
                              maint=meta['journal_maint'][:3], tj=meta['temps1'].get('tj-thermal'), rc=meta['rc']))
        save(); time.sleep(plan.get('gap_s', 2.0))
    save('complete')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); s = ap.add_subparsers(dest='cmd')
    j = s.add_parser('job'); j.add_argument('--plan')
    a = ap.parse_args()
    cmd_job(a.plan)
