Khám phá; không đổi tiêu chí chính PREREG §5.

# ANALYSIS_NOTE_E1_22 — Ghi chú phân tích khám phá E1 (CP2a QĐ 3, viết trước run đầu, 04-12-2026)

Áp cho dữ liệu `P2/e1/runs.csv` + `P2/e1/raw/*.npz` (script `code/e1_campaign.py`). Thực hiện trong `code/analyze_e1.py`. Chỉ báo kèm; không thay luật theo ô (§5.1) hay luật toàn lưới (§5.2) của PREREG `prereg-e1-v1`.

**Hằng số thời gian nguồn.** Từ `P2/rig_char_20261204/dcdc_check.json` (3 lần plateau 10 s):
τ_src = (R_src ∥ R_tải)·C, với R_src = (V_off − V_on)/I_on, R_tải = V_on/I_on, C = 2200 µF (tụ bulk; 100 nF bỏ qua).

| lần | V_off (V) | V_on (V) | I_on (A) | R_src (Ω) | R_tải (Ω) | τ_src (ms) |
|---|---|---|---|---|---|---|
| 1 | 5,0720 | 4,4716 | 0,12708 | 4,7246 | 35,187 | 9,164 |
| 2 | 5,0698 | 4,4789 | 0,12708 | 4,6497 | 35,244 | 9,037 |
| 3 | 5,0691 | 4,4827 | 0,12686 | 4,6226 | 35,337 | 8,993 |

**τ_src = 9,065 ms** (trung bình 3 lần); 3·τ_src = **27,19 ms**. Ghi chú: C danh định (dung sai tụ hoá thường −20/+80 %, không đo) — ngưỡng 3·τ_src dùng giá trị danh định này, cố định trước dữ liệu.

**Ô có w < 3·τ_src (định trước, 6/39):**
| Ô | w (ms) | w/τ_src |
|---|---|---|
| main_x0.200_D05 | 13,329 | 1,47 |
| main_x0.200_D10 | 13,329 | 1,47 |
| main_x0.200_D25 | 13,329 | 1,47 |
| locked_x0.20_D10 | 13,329 | 1,47 |
| null_x0.35_D05 | 23,325 | 2,57 |
| null_x0.35_D05_pair_n127 | 23,325 | 2,57 |

## (a) Bước nhảy trong run
Mục đích: bắt tiếp xúc breadboard hở/chập chờn xảy ra GIỮA plateau và train của cùng một run (luật §10 chỉ so I_plat giữa các run).
- Với mỗi run hợp lệ theo §10: từ MDUMP của train (`raw/<ô>_rNN.npz`), dựng cửa sổ shunt [s_k, s_k + T_c) bằng `e1_host.shunt_windows` (cùng độ trễ như `alpha_I_m3`), T_c = T_r,run/2.
- Xung j nằm trong [t0 + j·P_us, t0 + j·P_us + w_meas) với t0 = `t0_us` của MWIN train, P_us và w_meas = sum_on/n của run.
- Mẫu "trọn trong xung" = cửa sổ shunt nằm hoàn toàn trong một xung. Mẫu "trọn trong khoảng nghỉ" = cửa sổ không giao xung nào.
- Chỉ số: J = trung vị(I mẫu trọn trong xung) / I_plat − 1 (I_plat từ MWIN plateau); O = trung vị(I mẫu trọn trong khoảng nghỉ) − I_off, tính theo I_plat.
- Cờ "bước nhảy" khi \|J\| > 5 % (cùng ngưỡng §10) hoặc \|O\| > 5 % I_plat. Ô có w < T_c không có mẫu trọn trong xung: J = không xác định, chỉ dùng O.
- Báo: số run có cờ theo ô; SD_obs/SD_pred của ô tính lại khi bỏ run có cờ (chỉ báo kèm).

## (b) SD_obs/SD_pred theo w/τ_src
- Bảng 39 ô: w, w/τ_src, SD_obs/SD_pred, khoảng [lo; hi], PASS/FAIL theo §5.1 (đúng như phân tích chính).
- Hình: tỉ số theo w/τ_src (trục log), vạch đứng tại 3; ô FAIL đánh dấu.
- Tương quan hạng Spearman giữa \|ln(SD_obs/SD_pred)\| và w/τ_src (báo hệ số và p, không kiểm định quyết định).

## (c) Luật diễn giải "rig-limited" (định trước)
- Ô FAIL theo §5.1 có w < 3·τ_src (6 ô ở bảng trên) → ghi **"rig-limited"**: dòng trong xung không chữ nhật (vọt rồi tắt dần, τ_src cùng bậc w), giả định của Model 2 không thoả; ô đó **không** được dùng làm bằng chứng cho hay chống Model 2.
- Ô FAIL có w ≥ 3·τ_src → tính là **bằng chứng chống Model 2**.
- Ô PASS: báo như PREREG, kèm cờ w < 3·τ_src nếu có.
- Kết cục chính E1 (PREREG §5.2: số ô ngoài khoảng ≤ 5) **không đổi** theo luật này; (c) chỉ là cách diễn giải ô trượt trong bài.
