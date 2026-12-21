"""k3_retro.py — Đề tài 22, K3: phân tích HỒI CỨU trên 120 bản ghi thô của K2 (0 giờ máy). CHỈ để thiết kế K2b.
KHÔNG phải bằng chứng cho công thức: dữ liệu đã thấy, chọn sau K2.
Dùng: python code/k2b/k3_retro.py <grid_data_dir> <char_k2.json> <out.json>

A. Độ rộng hiệu dụng w_eff = Q_full/(n·ΔI) với ΔI = mức đỉnh của chính run (N3a).
B. Với mỗi run và mỗi nhịp log giả định T' (lưới), dựng log tức thời ở 40 pha φ0 đều; SD theo pha TRONG run là số đo trực
   tiếp của phương sai pha trên dạng sóng thật. So với Eq. 5 (nhân K2, sườn đo). Tìm mức SD mà dưới đó dạng xung thật
   làm công thức lệch quá 10 %.
C. Hạng bị che: V_env (thay sinc² bằng đường bao) / V, để đặt luật tránh khoá bị che kiểu 4:5.
"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'k2'))
import k2_lib as L

DD, CHJ, OUT = sys.argv[1:4]
kern = json.load(open(CHJ, encoding='utf-8'))['step']['kernel']


def v_terms(P, w, n, T, qmax=60):
    q = np.arange(1, qmax + 1)
    d2 = L.delta_n(q * P / T, n) ** 2
    h2 = L.H2(q / T, kern)
    x = q * w / T
    env = np.minimum(1.0, 1.0 / (np.pi * x)) ** 2
    return 2 * h2 * np.sinc(x) ** 2 * d2, 2 * h2 * env * d2


TS = np.round(np.concatenate([np.arange(0.70, 1.60, 0.0137), [1.001]]), 5)
acc, weff = {}, {}
for f in sorted(glob.glob(os.path.join(DD, 'k2_*.npz'))):
    lab = os.path.basename(f)[:-4]
    cfg = lab.split('_r')[0][3:]
    if int(lab[-2:]) > 10:      # 10 run/cấu hình đủ cho thiết kế
        continue
    r = L.load_run(f)
    on, off = L.load_edges(f[:-4] + '_edges.csv')
    t, I = r['t'], r['I']
    A, B = on[0] - 3, off[-1] + 3
    bm = ((t > on[0] - 8.5) & (t < on[0] - 3.5)) | ((t > off[-1] + 3.5) & (t < off[-1] + 6.5))
    Ib = I[bm].mean()
    m = (t >= A) & (t <= B)
    qf = np.trapz(I[m] - Ib, t[m])
    n = len(on); P = float(np.mean(np.diff(on))); w = float(np.mean(off - on))
    weff.setdefault(cfg, []).append((qf / n, w))
    for T in TS:
        al = []
        for ph in (np.arange(40) + 0.5) / 40 * T:
            tk = np.arange(np.ceil((A - ph) / T), np.floor((B - ph) / T) + 1) * T + ph
            al.append(T * np.sum(L.value_at(t, I, tk) - Ib) / qf - 1)
        v, ve = v_terms(P, w, n, T)
        acc.setdefault((cfg, float(T)), []).append((np.std(al), np.sqrt(v.sum()), np.sqrt(ve.sum())))

rows = []
for (cfg, T), x in acc.items():
    x = np.array(x)
    rows.append(dict(cfg=cfg, T=T, sd_real=float(np.sqrt(np.mean(x[:, 0] ** 2))), sd_law=float(np.mean(x[:, 1])),
                     sd_env=float(np.mean(x[:, 2]))))
a = np.array([[r['sd_real'], r['sd_law'], r['sd_env']] for r in rows])
rat = a[:, 0] / a[:, 1]
print('bins of law SD: n, median ratio, p05, p95')
bins = [0, .001, .002, .003, .005, .0075, .01, .02, .05, .1, 1]
summ = []
for lo, hi in zip(bins[:-1], bins[1:]):
    for nm, mk in (('all', np.ones(len(a), bool)), ('env/law<1.5', a[:, 2] / a[:, 1] < 1.5)):
        s = (a[:, 1] >= lo) & (a[:, 1] < hi) & mk
        if s.sum() < 3:
            continue
        d = dict(lo=lo, hi=hi, subset=nm, n=int(s.sum()), med=float(np.median(rat[s])), p05=float(np.percentile(rat[s], 5)),
                 p95=float(np.percentile(rat[s], 95)))
        summ.append(d); print(d)
we = {c: dict(Q_per_pulse_As=float(np.mean([x[0] for x in v])), w_edges_s=float(np.mean([x[1] for x in v]))) for c, v in weff.items()}
c = list(we.values())
# ΔI và phần dôi độ rộng từ hồi quy Q/xung = ΔI·(w + δ) qua 4 độ rộng
W = np.array([x['w_edges_s'] for x in c]); Q = np.array([x['Q_per_pulse_As'] for x in c])
dI, b = np.polyfit(W, Q, 1)
print('Q/pulse = dI (w + delta): dI %.4f A, delta %.1f ms' % (dI, 1e3 * b / dI), we)
json.dump(dict(label='HOI CUU (K3), chi de thiet ke K2b', kernel=kern, rows=rows, summary=summ, width=we,
               dI_fit_A=float(dI), delta_w_ms=float(1e3 * b / dI)), open(OUT, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
