# P2C_PLAN_22 — Kế hoạch phân tích nền nhiễu E1 (khám phá, hậu nghiệm) — viết và băm TRƯỚC khi chạy

Ngày 06-12-2026. Theo `CP2B_DECISION_22_20261206.md` QĐ 2 và `prompts/PROMPT_22_P2C_FLOOR_ANALYSIS_20261206.md`.
**Mọi kết quả P2C là khám phá, hậu nghiệm.** Kết cục E1 (KHÔNG ĐẠT, 10/39) giữ nguyên.

**Đã thấy trước khi viết kế hoạch** (khai cho minh bạch): các bảng tóm tắt trong `E1_RESULTS_22.md`: SD_obs, SD_pred, tỉ số, mean α từng ô, nền 7/8 ô. Cấu trúc file thô: 1 run `main_x3.000_D10` in thử 30 mẫu đầu/cuối để biết định dạng. Từ đó biết: mã shunt trong plateau và trong pha tắt là hằng số (1281 và −1), không có dither; MDUMP bắt đầu khoảng 3,3 s trước t0, gồm khoảng 2,6 s cuối plateau và khoảng 4 cửa sổ tắt tải trước train. Sơ đồ mạch (sổ 30-11): adapter(+) → tụ 2200 µF → VIN+ → shunt → VIN− → R_ref → tải, tức **tụ ở phía nguồn của shunt, shunt đo dòng tải**. Chưa tính thống kê nào của H1–H4.

## 0. Ký hiệu và dữ liệu
- Run i của ô c: α_i = `alpha_I_m3`; mã CNVR t_k; I_k (mA); t0, t1 (sườn lên đầu, sườn xuống cuối); n; P = `P_us`; w = D_meas·(t1 − t0)/n; T_r = `Tr_us`; I_on,i = `I_plat_A`; I_off,i = P_off_W / V_off,i, với V_off,i lấy từ mã bus của các cửa sổ tắt tải trước t0.
- **Cửa sổ shunt** (mặc định host): đường thẳng bình phương nhỏ nhất t̂_k của nhãn CNVR. s_k = t̂_k − L − T_r, độ dài T_c = κ·T_r. Mặc định L = 1250 µs, κ = 0,5.
- **Xung chữ nhật:** [t0 + jP, t0 + jP + w), j = 0..n−1. Hàm tích luỹ dạng xung C(u) cho một xung. Chữ nhật: C(u) = clip(u, 0, w).
- **Tái dựng tất định từng run** (R0): α_det,i(L, κ, C) = (T_r/T_c)·Σ_k [S(s_k + T_c) − S(s_k)] / (n·w) − 1, với S(x) = Σ_j C(x − t0 − jP), lấy trên các cửa sổ mà `alpha_I_m3` chọn. Phần dư e_i = α_i − α_det,i.
- **Ô vùng nền** (8 ô, SD_pred < 0,0025): main_x2.000_D25, main_x2.000_D10, null_x0.35_D05, main_x0.200_D25, main_x0.500_D10, main_x1.500_D10, null_x0.70_D10, main_x3.000_D25. **Ô đối chứng:** 31 ô còn lại.
- **Nền của ô c:** F_c = SD_obs² − SD_pred² (phương sai; có thể âm). "Phần nền giải thích được" của cơ chế m: V_m,c / F_c (theo phương sai), báo từng ô và tổng trên 8 ô (Σ V_m,c / Σ F_c).

## R0 — Đường ống (điều kiện tiên quyết)
- **R0a:** tính lại α từ dữ liệu thô bằng công thức `alpha_I_m3` với I_off,i như trên; phải khớp `alpha_I_m3` đã lưu trong |Δ| ≤ 2e-5 ở ≥ 99 % run. Không đạt → ghi DEVIATION, dùng α đã lưu.
- **R0b — hiệu chỉnh thời gian** (chỉ trên **cửa sổ của ô đối chứng**): khớp L ∈ [−T_r/2; T_r] (bước 100 µs, rồi mịn 10 µs) và κ ∈ [0,45; 0,55] (bước 0,0025). Cực tiểu hoá Σ (I_k − I_pred,k)², với I_pred,k = I_off + (I_on − I_off)·[S(s_k+T_c) − S(s_k)]/T_c (chữ nhật), trên các cửa sổ cắt một sườn xung. Khoảng 95 % lấy bằng bootstrap theo run (200 lượt, `--seed`). L̂, κ̂ dùng cho mọi tái dựng sau.

## H1 — Ổn định chuẩn hoá (I trong train trôi so với Ī_plat)
- **Số hạng:** α_i ≈ α_M2,i + δ_on,i, với δ_on,i = Ī_on,train,i / Ī_plat,i − 1. Nền theo H1: V_H1,c = Var_i(δ_on,i) − (phần lượng tử của ước lượng δ).
- **Thống kê:**
  - (i) Trên các ô x ≥ 2 (main_x2.000_D10/D25, main_x3.000_D10/D25, main_x4.405_D25): J_i = trung vị mã của các cửa sổ nằm trọn trong xung, với điểm đầu cách sườn lên ≥ 30 ms, chia Ī_plat,i, trừ 1. Báo SD_i(J) từng ô, và hồi quy e_i theo J_i (hệ số dốc, R², khoảng 95 %).
  - (ii) Xu hướng mã trong xung theo thời gian trong train (hệ số dốc %/phút từng run).
  - (iii) Plateau: mã của khoảng 2,6 s plateau cuối trong MDUMP, so với Ī_plat (MWIN). Allan trên các mẫu này. Mã hằng số thì báo "giới hạn phân giải 1 LSB = 7,8e-4".
  - (iv) Tương quan e_i (ô vùng nền) với ΔT = T_train − T_plat, V_bus,plat, Ī_plat và thứ tự thời gian.
- **Dự đoán:** nền ≈ SD(J), không phụ thuộc D, x.
- **Bác H1 khi:** SD(J) < 0,5·√F_c (tức giải thích < 25 % nền) ở cả ba ô vùng nền có x ≥ 2, **và** hồi quy e_i theo J_i có khoảng 95 % của hệ số dốc không chứa 1 (hoặc R² < 0,25).

## H2 — Nền tắt tải lượng tử hoá (khuếch đại 1/D)
- **Số hạng:** sai số offset b_i = I_off,true,i − I_off,i chỉ vào các cửa sổ **cắt xung** (cửa sổ tắt hoàn toàn đọc đúng mã −1 = I_off ước lượng). Sai số α ≈ c_i·b_i, với c_i = T_r·N_part,i / ((I_on − I_off)·n·w) và N_part,i là số cửa sổ cắt xung (từ tái dựng R0). Thêm H2b: lượng tử của tham chiếu Ī_plat (mã hằng, không dither), α sai −ε_i/I_on, |ε| ≤ 0,05 mA.
- **Thống kê:**
  - (i) Phân bố mã shunt ở cửa sổ tắt hoàn toàn (trong khe train và trước t0): tỉ lệ mã ≠ −1 từng run.
  - (ii) Cận trên của nền H2: c_i·0,1 mA/√12 (độ trôi offset không quan sát được, đều trong 1 LSB), và cận H2b: 0,1/√12/I_on.
  - (iii) Hồi quy mean α của 39 ô theo 1/D (cùng mô hình với H4 (b1), xem dưới); tỉ số nền D05/D25.
- **Dự đoán:** nền ∝ 1/D.
- **Bác H2 khi:** cận (ii) < 0,5·√F_c ở các ô D25 vùng nền, **và** nền không tăng theo 1/D (√F ở D05 / √F trung vị ở D25 < 2).

## H3 — Nhạy thời gian gần điểm triệt
- **Số hạng:** V_pred tính lại với T_c = κ̂·T_r (thay 0,5), w ± u(w) (u(w) = 1 µs δ_sw ⊕ độ phân giải sum_on/n), T_r ± u(T_r) từng run (`se_Tr_us`), và vị trí cửa sổ theo nhãn CNVR thô thay vì đường khớp.
- **Thống kê:**
  - (i) L̂, κ̂ (R0b), so với κ = 0,5;
  - (ii) hệ số nhạy ∂SD_pred/∂ln T_c và ∂SD_pred/∂w (sai phân hữu hạn) từng ô;
  - (iii) V_H3,c = max(0, SD_pred(κ̂, w, T_r ± u)² − SD_pred²);
  - (iv) SD_i[α_det(nhãn thô) − α_det(đường khớp)].
- **Dự đoán:** ô x = 2,000 và ô null nhạy nhất.
- **Bác H3 khi:** V_H3,c + Var(iv) < 0,25·F_c ở mọi ô vùng nền.

## H4 — Dạng xung (vọt/tắt dần do R_src·C, tụ phía nguồn của shunt)
- **Số hạng:** dòng tải trong xung I(t) = I_on·(1 + a·e^{−t/τ}), tức C(u) = u + aτ(1 − e^{−u/τ}) với u ∈ [0, w]. Tham chiếu vẫn là Ī_plat (plateau 10 s, vọt không đáng kể). Bỏ qua việc tụ chưa nạp lại đủ (khe ≥ 40 ms ≥ 3,9·R_src·C).
- **Thống kê:**
  - (a) a = (V_off − V_on)/V_on và τ = 9,065 ms từ `dcdc_check.json` (không khớp). SD_pred,shape từng ô theo pha đều θ trên các cửa sổ thật (mở rộng `predicted_var_m2_from_starts` với C(u)). V_H4,c = SD_pred,shape² − SD_pred². Per run: s_i = α_det,i(dạng) − α_det,i(chữ nhật). Hồi quy e_i theo s_i trong các ô vùng nền (hệ số dốc, R²).
  - (b) a hiệu dụng từ dữ liệu, **không dùng α của ô vùng nền**:
    - (b1) hồi quy mean α_c của 31 ô đối chứng = β0 + A·g_c + B·(1/D_c)·h_c, với g_c = (τ/w)(1 − e^{−w/τ}) (H4) và h_c = N_part/N (H2). A = a_eff, B = độ lệch offset hiệu dụng. Khoảng 95 % theo SE của mean α.
    - (b2) khớp a (τ = 9,065 ms cố định) cùng L trên phần dư cấp cửa sổ của ô đối chứng.

    Rồi dự đoán V_H4,c với a_eff ở ô vùng nền.
  - (c) dấu hiệu trực tiếp: phần dư cấp cửa sổ (I_k − I_pred,k chữ nhật) theo vị trí sườn lên trong cửa sổ, trên mọi ô. Vọt phía tải thì dư dương khi sườn lên nằm trong cửa sổ.
- **Dự đoán:** ô x = 2,000 (zero bền của xung chữ nhật bị phá) và ô có P/T_r gần số nguyên bị mạnh. Ô null n = 126 (zero do Δ_n, không phụ thuộc dạng xung) không bị. Liên hệ với w/τ_src yếu (ρ = 0,14 của E1).
- **Bác H4 khi:** với a_eff ở (b1) hoặc (b2), V_H4,c < 0,25·F_c ở cả hai ô x = 2,000, **hoặc** hồi quy e_i theo s_i·(a_eff/a) ở hai ô đó có khoảng 95 % của hệ số dốc không chứa 1.

## Ba ô trượt lẻ
- Với main_x0.200_D10, locked_x0.20_D10 và null_x0.70_D10_pair_n127:
  - (i) MC dưới Model 2 + nhiễu: rút 30 run, mỗi run θ đều trên cửa sổ của một run thật (xoay vòng qua 30 run của ô) cộng N(0, sd_noise). 20 000 lượt, `--seed`. Tính P(tỉ số vượt biên theo đúng hướng đã thấy).
  - (ii) Tính P(≥ 3 trong 31 ô đối chứng trượt) bằng nhị thức, với xác suất trượt oan từng ô từ chính MC (i) áp cho cả 31 ô (MC 4 000 lượt/ô).
  - (iii) Riêng locked_x0.20_D10: pha θ_i = (s_0 − t0) mod T_r. Kiểm Rayleigh xem θ có đều không. Tương quan α_i với α_det,i. Mean α_det trên các θ thật so với trên θ đều. Câu hỏi: mean −0,461 do pha rơi lệch hay do cơ chế khác.
  - (iv) Nền H1–H4 (với tham số đã ước) cộng vào hai ô kia có đưa tỉ số về khoảng không (chỉ báo).

## Mô hình nền gộp và kiểm chéo hai nửa (bắt buộc)
- **Mô hình gộp:** SD_pred,new² = SD_pred² + Σ_{m giữ lại} V_m,c. Tham số chỉ lấy từ ô đối chứng, phép đo cấp cửa sổ, hoặc dcdc; **không** khớp vào SD_obs của ô vùng nền. Không chọn số hạng vì nó làm nhiều ô "đạt"; số hạng phải có cơ chế và cách đo độc lập.
- **Hai nửa:**
  - Chia 30 run mỗi ô thành A (run 1–15) và B (run 16–30).
  - Ước mọi tham số (L̂, κ̂, a_eff, σ_H1…) chỉ từ nửa A, dự đoán SD_obs nửa B của 8 ô vùng nền, so với khoảng χ² df 14. Rồi đổi vai A ↔ B.
  - Mốc so sánh: nền hằng số c khớp trên nửa A của ô vùng nền (c² = trung vị F_c,A), dự đoán nửa B.
  - Báo số ô trong khoảng, tỉ số từng ô, kể cả khi không khớp.

## Đầu ra
- `code/p2c/*.py` (`--seed 22`); số vào `P2/numbers_p2c.json` (chỉ do script ghi).
- Hình (nhãn "hậu nghiệm"): SD_obs vs SD_pred trước/sau khi cộng nền; nền theo D; nền theo x; phần dư cấp cửa sổ theo vị trí sườn.
- Mọi lệch khỏi kế hoạch: `P2/P2C_DEVIATIONS.md`.
