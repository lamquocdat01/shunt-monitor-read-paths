# K1_RESULTS_22 — Pilot K1: SD(K, κ) khi đổi κ bằng INACFG · 07-12-2026

- **Căn cứ:** `prereg/PREREG_K1_22.md`.
- **Tag:**
  - `prereg-k1-v1` (code), `prereg-k1-v1.1` (sửa E-6 trước run lưới);
  - `prereg-k1-v1-params` (T_r đo, lưới, công suất; job tự tag 21:26:58);
  - `k1-data` (dữ liệu thô).
- **Phân tích:** `code/analyze_k1.py`, hash khớp `K1_CODE.sha256` lúc chạy. Số trong `P2/numbers_k1.json`; hình `P2/fig_k1_sdK.png`.

## Kết cục (nguyên văn)
**K1 ĐẠT.**
- **T1:** R = SD(ô khoá, κ = 0,5) / SD(ô khoá, κ ≈ 1) = **400,6**; khoảng bootstrap 95 % [295,1; 568,2]; cận dưới > 10. Dự đoán 461,9.
- **T2:** trượt **1/6 ô** (≤ 1 được phép): k1_3FEF_U, tỉ số **1,158** so với cận trên 1,154. T2 đạt **đúng ở ngưỡng**.

## 1. Chạy
- **Job:** 06-12 20:41:34 → 07-12 03:44:44 (7 h 03 phút).
- **Run:** 270/270, **0 run loại, 0 run bù, 0 lỗi**.
- **Kết thúc:** cấu hình trả về **0x3FFF**. Job đọc lại xác nhận lúc kết thúc; kiểm lại bằng CONFIG lúc phân tích: cfg = 0x3FFF, ina_ok = 1.
- **T_r (900 s):**

| Cấu hình | T_r (µs) | Nhãn thiếu |
|---|---|---|
| 0x3FEF | 83 313,614 | 144 |
| 0x3FFF | 133 288,519 | 14 |
| 0x387F | 66 730,118 | 288 |

- **κ̂** = 0,20008 / 0,5 / 0,998713 (u = 0,00069 / 0,00043 / 0,00087).
- **Nhãn thiếu ở pha đo T_r** (thử khô có 0): T_r khớp thử khô trong khoảng 2 µs (≤ 30 ppm), nên κ lệch ≤ 1e-4, nhỏ hơn u_κ. Ghi ở E-7.
- **Công suất theo T_r đo:** P(đạt | luật) 0,973; H_indep 0; H_flat 0.

## 2. Bảng ô

| Ô | κ̂ | K | SD_obs | SD_pred | tỉ số | khoảng MC | T2 |
|---|---|---|---|---|---|---|---|
| 3FEF_L | 0,2001 | 0 | 0,5379 | 0,5396 | 0,997 | [0,768; 1,149] | ĐẠT |
| 3FEF_M | 0,2001 | 0,5 | 0,3729 | 0,3737 | 0,998 | [0,844; 1,129] | ĐẠT |
| 3FEF_U | 0,2001 | 13,7 | 0,02343 | 0,02025 | **1,158** | [0,766; 1,154] | **TRƯỢT** |
| 3FFF_L | 0,5 | 0 | 0,3059 | 0,3291 | 0,930 | [0,869; 1,115] | ĐẠT |
| 3FFF_M | 0,5 | 0,5 | 0,2261 | 0,2367 | 0,955 | [0,854; 1,126] | ĐẠT |
| 3FFF_U | 0,5 | 8,4 | 0,03246 | 0,03007 | 1,080 | [0,851; 1,133] | ĐẠT |
| 387F_L | 0,9987 | — | 0,00076 | 0,00071 | 1,07 | [0,19; 2,36] | phụ (T1) |
| 387F_M | 0,9987 | — | 0,00087 | 0,00062 | 1,40 | [0,21; 2,32] | phụ |
| 387F_U | 0,9987 | — | 0,00045 | 0,00051 | 0,89 | [0,73; 1,25] | phụ |

- **Phụ (khai trước, mô tả):**
  - cả ba ô κ ≈ 1 có SD_obs < 0,0025, như dự đoán;
  - tỉ số SD(κ = 0,5)/SD(κ ≈ 1) cùng mức: L 401, M 260, U 71.
- Ô trượt (3FEF_U) là ô không khoá có SD nhỏ nhất trong T2. SD_obs cao hơn dự đoán 16 %, nằm ngoài khoảng 0,004 (theo tỉ số).

## 3. Hậu nghiệm (HN, không thuộc tiêu chí, không diễn giải sâu)
- **Trung bình α ở κ ≈ 1:** +0,012 (L), +0,012 (M), +0,030 (U), trong khi SD chỉ khoảng 0,0005–0,0009. Vậy có **lệch hệ thống 1–3 %** khi phủ liền, vượt xa nhiễu.
  - Ở κ 0,2 / 0,5 lệch này bị SD aliasing che (trung bình −0,15 … +0,04; SE 0,006–0,07).
  - Tiêu chí K1 chỉ về SD, nên lệch này không đổi kết cục. Nhưng nó phải được báo và giải thích trước khi bài viết "phủ liền khử sai số": phủ liền khử **phương sai** aliasing, **không** khử lệch.
  - Giả thuyết cần kiểm, chưa kiểm: lệch giữa dòng train và dòng plateau dùng để chuẩn hoá (vọt dòng ở sườn lên, R_src), lệch này lớn hơn ở U (w = 0,3 T_r, nhiều sườn hơn).
- Ô 387F_M có SD_obs gấp 1,4 lần dự đoán, tức dưới sàn 0,25 %: chỉ là mô tả, phù hợp với sàn hiệu lực đã khai.
