# -*- coding: utf-8 -*-
"""K1 (đề tài 22, P2E) — đổi κ = T_c/T_r bằng lệnh INACFG có sẵn (pulse_fw-1.2, không nạp firmware). Thư viện thuần.

Bảng mã cấu hình INA219 (datasheet SBOS448, thanh ghi 0x00: bit 13 BRNG, 12–11 PG, 10–7 BADC, 6–3 SADC, 2–0 MODE;
mã ADC 1xxx = trung bình 2^(xxx) mẫu: 1101 = 32 mẫu 17,02 ms; 1111 = 128 mẫu 68,10 ms; 0000 = 9 bit 84 µs):
  0x3FEF = 0011 1111 1110 1111: BRNG 1, PG 11, BADC 1111 (128 mẫu, 68,10 ms), SADC 1101 (32 mẫu, 17,02 ms), MODE 111
           ⇒ κ danh định 17,02 / 85,12 = 0,19995
  0x3FFF = 0011 1111 1111 1111: BADC 1111, SADC 1111 (128 / 128), MODE 111 ⇒ κ = 0,5 (cấu hình chuẩn của mọi pha trước)
  0x387F = 0011 1000 0111 1111: BADC 0000 (9 bit, 84 µs), SADC 1111 (128 mẫu, 68,10 ms), MODE 111
           ⇒ κ danh định 68,10 / 68,184 = 0,99877
Ba mã khớp datasheet; không sửa (xem PREREG K1 §2).

κ thật lấy từ số đo T_r của từng cấu hình (đồng hồ ADC chung, chỉ khác số mẫu):
  t128 = κ_0·T_r(0x3FFF) với κ_0 = 0,5 ± 0,00075 (P2C, CHAR mini-E1b κ̂ = 0,50025);
  κ(0x3FEF) = 1 − t128 / T_r(0x3FEF)   (bus 128 mẫu chung với 0x3FFF);
  κ(0x387F) = t128 / T_r(0x387F)       (shunt 128 mẫu chung với 0x3FFF).

Mô hình (Model 2, mọi cửa sổ, trọng số T_r, xung chữ nhật; không có dạng xung):
  α(θ) = (T_r / T_c)·Σ_k O_k(θ) / (n w) − 1, T_c = κ T_r, θ ~ U[0, T_r);  V = Var_θ α.
"""
import math

import numpy as np

CFGS = ("0x3FEF", "0x3FFF", "0x387F")
CFG_STD = "0x3FFF"
NOMINAL = {"0x3FEF": (17020.0, 68100.0), "0x3FFF": (68100.0, 68100.0), "0x387F": (68100.0, 84.0)}   # (t_sh, t_bus) µs
SIGMA_UV = {"0x3FEF": 2.89 * 2.0, "0x3FFF": 2.89, "0x387F": 2.89}     # nhiễu shunt ∝ 1/√số mẫu (128 → 32: × 2)
KAPPA0, U_KAPPA0 = 0.5, 0.00075
FLOOR = 0.0025


def kappa_from_tr(tr):
    """tr: dict cfg -> T_r (µs). Trả dict cfg -> (κ, u_κ) với u từ κ_0 (đều ± 0,00075 ⇒ u = 0,00075/√3)."""
    u0 = U_KAPPA0 / math.sqrt(3)
    t128 = KAPPA0 * tr["0x3FFF"]
    out = {"0x3FFF": (KAPPA0, u0)}
    out["0x3FEF"] = (1.0 - t128 / tr["0x3FEF"], u0 * tr["0x3FFF"] / tr["0x3FEF"])
    out["0x387F"] = (t128 / tr["0x387F"], u0 * tr["0x3FFF"] / tr["0x387F"])
    return out


def kappa_nominal(cfg):
    a, b = NOMINAL[cfg]
    return a / (a + b)


def S_rect(x, t0, P, w, n):
    u = np.clip(np.asarray(x, float) - t0, 0.0, None)
    q = np.minimum(np.floor(u / P), n - 1)
    return q * w + np.minimum(u - q * P, w)


def alpha_theta(starts, Tc, Tr, t0, P, w, n, n_th=1024):
    th = (np.arange(n_th) + 0.5) / n_th * Tr
    s = np.asarray(starts, float)
    tot = np.zeros(n_th)
    for i0 in range(0, s.size, 128):
        u = s[i0:i0 + 128][None, :] + th[:, None]
        tot += np.sum(S_rect(u + Tc, t0, P, w, n) - S_rect(u, t0, P, w, n), axis=1)
    return (Tr / Tc) * tot / (n * w) - 1.0


def ideal_starts(Tr, P, w, n, before=3.0e6, after=0.5e6):
    span = (n - 1) * P + w
    return np.arange(-int(math.ceil(before / Tr)), int(math.ceil((span + after) / Tr)) + 1) * Tr


def var_ideal(Tr, kappa, P, w, n, n_th=1024):
    return float(np.var(alpha_theta(ideal_starts(Tr, P, w, n), kappa * Tr, Tr, 0.0, P, w, n, n_th)))


def sd_noise(n, P, w, Tr, kappa, sigma_uV, r_sh=0.100, i_on=0.127, off_s=10.0, plat_s=10.0):
    """Nhiễu chuyển đổi của α_M3 (công thức E1, T_c = κ T_r)."""
    Tc = kappa * Tr
    sr = sigma_uV * 1e-6 / (r_sh * i_on)
    nW = int(((n - 1) * P + w + 2 * Tr) / Tr)
    n_off = int(off_s * 1e6 / Tr)
    n_pl = int((plat_s * 1e6 - Tc) / Tr)
    g = Tr / (n * w)
    return math.sqrt(sr ** 2 * (g ** 2 * nW + (1 - g * nW) ** 2 / n_off + 1.0 / n_pl))


def sd_indep(Tr, kappa, P, w, n, sdn, n_u=4096):
    """H_indep (giả định cửa sổ độc lập, SD/√N): SD của sai số một cửa sổ (pha đều trên P) chia √N cửa sổ trong train."""
    Tc = kappa * Tr
    u = (np.arange(n_u) + 0.5) / n_u * P
    f = (S_rect(u + Tc, 0.0, P, w, 10 ** 6) - S_rect(u, 0.0, P, w, 10 ** 6)) / Tc
    e = f / (w / P) - 1.0
    N = ((n - 1) * P + w) / Tr
    return math.sqrt(float(np.var(e)) / N + sdn ** 2)


def beat_K(Tr, P, w, Tc, n):
    import e1_host  # noqa: PLC0415
    return e1_host.beats_v3(Tr, P, w, Tc, int(round(((n - 1) * P + w) / Tr)))["K"]


# ───────────── luật loại K1 (PREREG E1 §10 + POR theo cfg đã đặt + I_plat 3 %) ─────────────
T_MAX_C, DT_MAX_C, IPLAT_REL_K1 = 45.0, 2.0, 0.03


def exclusion_reasons_k1(row, cell_iplat_median, cfg_set):
    rs = []
    if row.get("error"):
        return ["ERR:" + row["error"][:80]]
    if str(row.get("ina_ok")) != "1" or str(row.get("ina_cfg", "")).upper() != cfg_set.upper():
        rs.append("POR/ina (ok=%s cfg=%s, đặt %s)" % (row.get("ina_ok"), row.get("ina_cfg"), cfg_set))
    if str(row.get("cnvr_bad")) in ("1", "True"):
        rs.append("CNVR (frac=%s gap=%s Tr)" % (row.get("cnvr_frac"), row.get("cnvr_max_gap_Tr")))
    tp = [float(x) for x in str(row.get("T_plat_C", "")).split(";") if x]
    tt = [float(x) for x in str(row.get("T_train_C", "")).split(";") if x]
    if tp and tt:
        if max(abs(a - b) for a, b in zip(tp, tt)) > DT_MAX_C:
            rs.append("dT>2C")
        if max(tp + tt) > T_MAX_C:
            rs.append("T>45C")
    if cell_iplat_median and row.get("I_plat_A") not in (None, ""):
        if abs(float(row["I_plat_A"]) / cell_iplat_median - 1) > IPLAT_REL_K1:
            rs.append("I_plat>3%% (%.5f vs trung vị %.5f)" % (float(row["I_plat_A"]), cell_iplat_median))
    return rs


def classify_cell_k1(rows, cfg_set):
    ip = [float(r["I_plat_A"]) for r in rows if not r.get("error") and r.get("I_plat_A") not in (None, "")]
    med = float(np.median(ip)) if ip else None
    valid, exc = [], []
    for r in rows:
        rs = exclusion_reasons_k1(r, med, cfg_set)
        (exc if rs else valid).append((r, rs) if rs else r)
    return valid, exc


def u_norm_run(t_us, I_mA, t0_us, I_off_mA, I_plat_mA, Tr, n_in_plat):
    """Nhiễu chuẩn hoá từ CHÍNH plateau của run: SD các cửa sổ plateau có trong dump (trước t0 ≥ 0,3 s, dòng > 50 %
    plateau, cách trung vị các cửa sổ đó < 2 % ΔI để bỏ cửa sổ cắt mép plateau) / √(số cửa sổ plateau của MWIN)
    / (I_plat − I_off)."""
    t = np.asarray(t_us, float)
    I = np.asarray(I_mA, float)
    dI = I_plat_mA - I_off_mA
    m = (t < t0_us - 0.3e6) & (I > I_off_mA + 0.5 * dI)
    if m.sum() >= 3:
        m &= np.abs(I - np.median(I[m])) < 0.02 * dI
    if m.sum() < 3 or not n_in_plat:
        return float("nan")
    return float(np.std(I[m], ddof=1) / math.sqrt(float(n_in_plat)) / (I_plat_mA - I_off_mA))
