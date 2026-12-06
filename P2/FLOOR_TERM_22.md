# FLOOR_TERM_22 — Số hạng "nền" cho E1b theo GUM (NHÁP, chưa đóng băng; P2C Việc 3.1)

Nguồn: phân tích P2C (khám phá, hậu nghiệm; `P2/P2C_REPORT_22.md`). Theo CP2b QĐ 7, công thức và phép đo đặc trưng phải qua kiểm độc lập S3b-E1b (Fable) trước khi băm.

## 1. Mô hình đo
Cho run i của ô c:
α_i = r_n(θ_i; h) + δ_norm,i + ε_q,i
- **r_n(θ; h):** Model 2 (THEORY_22_v3 §2.1: mọi cửa sổ, trọng số T_r), áp cho **dạng xung đo được** thay vì xung chữ nhật:
  h(t) = 1 + a·e^{−t/τ} với t ∈ [0, w), và 0 ngoài xung. Tham chiếu là Ī_plat (plateau 10 s), không đổi.
  - Cửa sổ dài T_c = κ·T_r. Pha θ đều trên [0, T_r).
  - V_M2,h = Var_θ r_n(θ; h), tính số theo các cửa sổ thật của từng run, như `predicted_var_m2_from_starts` nhưng với hàm tích luỹ C(u) = u + aτ(1 − e^{−u/τ}).
  - Dạng Fourier: Var = 2 Σ_q sinc²(qκ)·|Ĥ_w(q/T_r)|²·Δ_n²(qP/T_r), với Ĥ_w là phổ của h chuẩn hoá theo w. Với h chữ nhật thì Ĥ_w = sinc(qw/T_r), về đúng Model 2 của E1.
  - Hệ quả kiểm được: zero "bền" w = m·T_r của xung chữ nhật **không còn bền** khi a ≠ 0, nếu P/T_r gần số nguyên (vọt dòng khoá pha với cửa sổ). Zero do Δ_n (nP/T_r ∈ ℤ) vẫn giữ.
- **δ_norm:** lệch chuẩn hoá, tức dòng bật trong train so với Ī_plat (nhiệt tải, củ sạc, lượng tử không dither của mã bật). Kỳ vọng ≈ 0, u(δ_norm) = u_norm.
- **ε_q:** nhiễu chuyển đổi, SD_noise (công thức E1).

**SD dự đoán của ô:** SD_pred,c² = mean_i V_M2,h,i + SD_noise,c² + u_norm².

## 2. Đại lượng vào
| Đại lượng | Giá trị NHÁP (P2C, E-b) | Loại | Lấy từ (E1b) | Hệ số nhạy |
|---|---|---|---|---|
| a (biên độ vọt) | 0,08 (95 % [0,07; 0,08]) | A | phép đo CHAR (§3) | ∂SD_c/∂a ≈ SD_shape,c/a ở ô có zero bền (SD_shape ∝ a·τ); ≈ 0 ở ô zero Δ_n |
| τ (hằng số tắt) | 4,5 ms (lưới 2–13 ms) | A | CHAR | ∂SD/∂τ ≈ SD_shape/τ ở ô zero bền |
| κ = T_c/T_r | 0,5 | B: 0,5 ± 0,00075 (chữ nhật; P2C E-c từ ô null E1) | E1 (không phải ô kiểm E1b); CHAR kiểm lại | rất lớn ở ô zero Δ_n: ∂SD/∂κ ≈ 2,2 (null_x0.35_D05); phải đưa vào khoảng chấp nhận |
| u_norm | 0,00084 (SD(J) ở ô x ≥ 2 của E1) | A | CHAR | 1 (cộng bình phương) |
| T_r | đo đầu phiên (`--measure-tr 1800`) | A | phiên E1b | đã có trong V_M2 từng run |
| L (trễ CNVR) | 743 µs | tham số phiền | không cần cho SD_pred (θ đều); chỉ cho chẩn đoán từng run | — |

**Không** lấy a, τ, u_norm từ SD_obs hay α của các ô kiểm E1b. Không khớp lại trên E1b.

## 3. Phép đo đặc trưng độc lập (CHAR, chạy ngay sau measure-tr, trước ô E1b đầu tiên)
Chạy bằng chính `e1_campaign`, với lưới CHAR riêng. Không cần đổi firmware.
| Ô CHAR | w | P | n | run | Mục đích |
|---|---|---|---|---|---|
| char_x6_inc | 3·T_r (399,9 ms) | 12,37·T_r (P/T_r không hữu tỉ bậc thấp ⇒ sườn rơi đều trên mọi pha cửa sổ) | round(60 s/P) ≈ 36 | 20 | a, τ (cấp cửa sổ, khoảng 720 sườn lên/ô); u_norm = SD_i(J_i) (khoảng 3 cửa sổ trọn trong xung/xung) |
| char_x1.3_inc | 0,65·T_r | 2,613·T_r | ≈ 172 | 10 | kiểm chéo a, τ, κ (sườn lên và xuống trong cùng cửa sổ) |
- **Lệnh host** (sau khi có e1b_campaign, §Việc 3.4): `python code/e1b_campaign.py --port COM10 --phase char --grid P2/E1B_CHAR_GRID.csv --out P2/e1b --seed 23`, rồi tự gọi `code/e1b/char_fit.py`.
- **Thời lượng:** 30 run × 83 s ≈ 42 phút.
- **Số mẫu:** khoảng 13 800 cửa sổ, trong đó khoảng 1 400 cắt sườn lên.
- **Khớp:** lưới (L, κ, a, τ) như P2C E-b (mịn hơn: a bước 0,0025, τ bước 0,25 ms), bootstrap 200 lượt theo run.
- **Đầu ra:** `P2/e1b/floor_params.json` (a, τ, κ, u_norm kèm khoảng 95 %) và sha256. Script lưới E1b từ chối chạy khi file này chưa có hoặc hash không khớp.
- **Tiêu chí hợp lệ của CHAR** (định trước):
  - κ̂ ∈ [0,49925; 0,50075];
  - a, τ không nằm ở biên lưới;
  - hai ô CHAR cho a·τ khớp nhau trong 2 u.

  Không đạt → dừng E1b, báo anh.
- **Tuỳ chọn** (không bắt buộc, cần thêm host mode): lấy mẫu thời gian tương đương bằng INACFG 0x399D (chỉ shunt, 12 bit, 532 µs), 5 phút xung w = 50 ms. Cho dạng I(t) trực tiếp quanh sườn với phân giải khoảng 0,5 ms, dùng để kiểm độc lập dạng mũ.

## 4. Giới hạn đã biết
- Dạng mũ một hằng số là xấp xỉ: rms phần dư cấp cửa sổ 0,10 mA (chữ nhật: 0,32 mA), vẫn gấp 3,5 lần mức lượng tử 0,029 mA. Ở P2C, phần dư theo sườn xuống và sườn lên chưa hết.
- u_norm đo được ở ô x ≥ 2 lẫn lượng tử không dither của mã bật (1 LSB = 7,8e-4). Ở ô x < 2 chỉ là **giả định** dùng chung một giá trị.
- E1 vẫn còn hai ô chưa giải thích được: null_x0.35_D05 (tỉ số 1,60 với M_alt) và null_x0.70_D10_pair_n127 (1,38). E1b lặp lại cả hai.
