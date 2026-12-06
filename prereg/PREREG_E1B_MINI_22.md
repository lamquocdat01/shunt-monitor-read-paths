# PREREG_E1B_MINI_22 — Đăng ký trước mini-E1b (Đề tài 22, P2D) · 06-12-2026

Căn cứ: `CP2C2_DECISION_22_20261206.md` (QĐ 1–6), `CP2C_DECISION_22_20261206.md`, `P2/FLOOR_TERM_22.md`.
Băm hai lần:
- **`prereg-e1b-mini-v1`** (trước CHAR) khoá công thức, luật, script và hình học thiết kế. Danh sách hash: `prereg/E1B_MINI_CODE.sha256`; job từ chối chạy khi lệch hash.
- **`prereg-e1b-mini-v1-params`** (sau CHAR, trước ô kiểm đầu tiên) khoá `P2/e1b/floor_params.json`, lưới cuối `P2/E1B_MINI_GRID.csv`, khoảng MC và k (`P2/e1b/mini_bands.json`), T_r phiên. Job tự ghi `P2/e1b/params_lock.json` + `prereg/E1B_MINI_PARAMS.sha256` và tự gắn tag local.

## 1. Câu hỏi
Nền E1 có phải là số hạng aliasing của dạng xung không chữ nhật không? Cụ thể, zero bền w = m·T_r có mất đi đúng như tiên đoán khi P/T_r nguyên, và còn lại khi P/T_r = 4,5 không?

Đây là phép thử xác nhận **rút gọn**: 8 ô, không thay E1b 29 ô, không phải "validation" của toàn mô hình.

## 2. Mô hình được thử (CP2c2 QĐ 2)
- α_i = r_n(θ_i; h) + δ_norm,i + ε_q,i, với h(t) = 1 + a·e^{−t/τ} trên [0, w). Mọi cửa sổ giao train đều được đếm; tham chiếu là Ī_plat.
- **SD_pred,c² = mean_i V_M2,h,i + SD_noise,c² + u_norm².**
  - V_M2,h,i = Var_θ r(θ) trên cửa sổ thật của run i: nhãn CNVR làm trơn, T_r của run, κ = 0,5.
  - Code: `code/e1b/model_shape.py`, gồm đường thời gian C(u) và đường Fourier.
- **Nguồn từng tham số:**
  - a, τ: CHAR (khớp cấp cửa sổ, ô char_x4.4);
  - u_norm: SD(J_i) ở ô CHAR chính;
  - κ: 0,5 ± 0,00075 (Type B chữ nhật; P2C E-c);
  - T_r: `--measure-tr 1800` đầu phiên, cộng u(T_r) = 10,94 µs (SD của T_r từng run trong E1, trôi trong phiên);
  - SD_noise: công thức E1.

  **Không** khớp lại trên ô kiểm.
- Đo trực tiếp I(t) (INACFG 0x399D): **không làm** (tuỳ chọn theo CP2c2 QĐ 4; cần thêm chế độ host chưa kiểm). Đây là giới hạn đã khai: dạng xung chỉ suy ra qua cửa sổ của chính monitor.

## 3. Lưới (CP2c2 QĐ 1; seed 23; 30 run/ô)
Thiết kế: `P2/E1B_MINI_GRID_DESIGN.csv`.
| Ô | x | P/T_r | n | vai trò |
|---|---|---|---|---|
| b_main_x2.000_D25 | 2 | 4 | 113 | T1 tử số (lặp E1) |
| b_x2.000_D22_P4.5 | 2 | 4,5 | 100 | T1 mẫu số |
| b_x2.000_D19_P5.25 | 2 | 5,25 | 86 | vùng nền mới |
| b_main_x2.000_D10 | 2 | 10 | 45 | lặp E1 |
| b_main_x1.000_D10, b_kband_x1.00_D25_K0.50 | 1 | 4,925; 2,002 | 91; 225 | đối chứng vùng đã khớp |
| b_null_x0.35_D05, b_null_x0.70_D10_pair_n127 | 0,35; 0,7 | 3,5 | 126; 127 | hai ô chưa giải thích, **không miễn** |

- **Hình học chốt theo T_r đo đầu phiên:** giữ w/T_r, P/T_r và n của thiết kế, w và gap làm tròn µs. n không đổi vì mọi tỉ số thiết kế (w/T_r, nP/T_r, K) được giữ nguyên.
- **CHAR** (FLOOR_TERM §3, sửa: w ≤ 300 ms là chốt firmware):
  - char_x4.4_inc: w = 2,2T_r, P = 9,13T_r, 20 run;
  - char_x1.3_inc: w = 0,65T_r, P = 2,613T_r, 10 run;
  - khoảng 42 phút.

## 4. Tiêu chí (nguyên văn CP2c2 QĐ 3)
- **T1 (chính):** R = SD_obs(x = 2, P = 4T_r) / SD_obs(x = 2, P = 4,5T_r).
  - Đạt khi R nằm trong khoảng MC của mô hình dạng xung **và** khoảng 95 % của R loại trừ 1.
  - Khoảng 95 % là bootstrap percentile: 2000 lượt, resample run độc lập trong từng ô, seed 23.
  - Cả hai ô phải đủ 30 run hợp lệ.
- **T2:** từng ô, SD_obs/SD_pred nằm trong khoảng MC. Toàn lưới: số ô trượt ≤ k, với k là số nhỏ nhất cho P(trượt oan) ≤ 0,05 (MC đồng thời 8 ô). Ô thiếu 30 run hợp lệ sau run bù **tính là trượt** (chặt hơn PREREG E1 §10, vì không ô nào được miễn).
- **Kết cục:** mini-E1b **ĐẠT** khi T1 và T2 cùng đạt; ngược lại **KHÔNG ĐẠT**. Báo nguyên văn.

## 5. Khoảng MC, k và công suất (`code/e1b/mini_grid.py`)
- **MC:** mỗi bản sao lưới rút các tham số dùng chung: (a, τ) từ bootstrap CHAR ± ½ bước lưới, κ đều trong 0,5 ± 0,00075, u_norm·√(χ²_df/df).
- **Mỗi run:** δT_r ~ N(0; 10,94 µs) (5 mức), θ đều; α = r(θ; h) + N(0; SD_noise² + u_norm²).
- **Tỉ số được mô phỏng** là SD_obs/SD_pred, với SD_pred tính như phân tích (tham số trung tâm, T_r từng run).
- **Kích thước:** 2000 bản sao cho khoảng, 2000 bản sao độc lập cho k và công suất.
- **Công suất** của ba mô hình:
  - dạng xung;
  - nền hằng số c = 0,00123 (P2C);
  - chữ nhật.
- **Luật dừng:** P(đạt | nền hằng số) > 0,10 thì DỪNG và báo anh. Job kiểm lại điều này sau CHAR.
- **Bản trước CHAR** (tham số nháp P2C: a 0,08, τ 4,5 ms; `P2/e1b/power_draft_prechar.json`):
  - k = 2, P(trượt oan toàn lưới) = 0,011; p trượt oan từng ô 0,04–0,064;
  - khoảng T1 [2,05; 4,88], R dự đoán: dạng xung 3,11, nền hằng số 1,00, chữ nhật 0,87;
  - **P(đạt | dạng xung) = 0,935; P(đạt | nền hằng số) = 0,000; P(đạt | chữ nhật) = 0,000.**
  - Bản cuối tính lại với tham số CHAR và băm ở `v1-params`.

## 6. Tiêu chí hợp lệ CHAR và luật dừng (`code/e1b/char_fit.py`)
- **Phép khớp:** lưới thô rồi lưới mịn (a bước 0,0025; τ 250 µs; κ 0,00025; L 10 µs), bootstrap 200 lượt theo run.
- **Hợp lệ khi đạt cả ba:**
  - κ̂ ∈ [0,49925; 0,50075];
  - a, τ không ở biên lưới toàn cục (a ∈ (0; 0,2), τ ∈ (1; 13) ms);
  - a·τ của hai ô CHAR khớp trong 2u.

  Không đạt thì **DỪNG, không chạy lưới** (CP2c2 QĐ 5).
- **Mỗi lần job khởi động:** kiểm hash code. Trước lưới: kiểm hash params.

## 7. Thứ tự, luật loại, run bù (PREREG E1 §9–§10)
- Thứ tự ô: `random.Random(23).shuffle` của host, một hoán vị.
- Luật loại §10 giữ nguyên: POR/ina; CNVR; nhiệt; I_plat lệch > 5 %; ERR/watchdog.
- Run bù ≤ 3/ô, xếp cuối hàng đợi. Mỗi ô dùng 30 run hợp lệ đầu tiên.
- Dừng an toàn (tải OFF) khi ERR/watchdog/timeout, INA mất, nhiệt > 45 °C, 3 lỗi mềm liên tiếp. Chạy tiếp từ runs.csv.

## 8. Tự kiểm trước khi băm (`P2/e1b/selfcheck.json`, ĐẠT)
- **C1:** a → 0 trùng oracle `common.py` (Fourier và miền thời gian), ≤ 1e-9; ô zero so tuyệt đối trên SD.
- **C2:** mô phỏng miền thời gian trực tiếp (dt = 5 µs, 3 × 10⁵ pha) trùng công thức: lệch ≤ 0,1 % SD_pred trên cả 8 ô.
- **C3:** tái lập SD_pred ô x = 2 của nháp: lệch ≤ 0,01 %.
- **Toàn chuỗi trên bộ giả lập:** MDUMP có plateau; α tính bằng `e1_host.alpha_I_m3`; CHAR khôi phục a = 0,080, τ = 4,5 ms.

## 9. Lệch đã khai
1. **Không có kiểm độc lập trước khi chạy** (S3b-E1b bỏ theo CP2c2). Bù bằng §8, bằng việc băm trước run đầu, và bằng S6 trước nộp.
2. **Mô hình là hậu nghiệm hai lần** (P2C, M_alt). mini-E1b chỉ thử tiên đoán của nó trên ô mới và ô lặp; không tính lại E1.
3. **Hai ô null chưa giải thích được không được miễn.** Nếu cả hai trượt thì đã dùng hết k = 2.
4. **Đo trực tiếp I(t) không làm** (§2).
5. **CHAR đổi so với FLOOR_TERM §3:** w = 3T_r vượt chốt firmware 300 ms, nên dùng w = 2,2T_r.
6. **u_norm ở ô x < 2 là giả định dùng chung** (CP2c QĐ 4).
7. **u(T_r) lấy từ độ trôi T_r từng run của E1** (dữ liệu E1, không phải ô kiểm E1b). Ở ô zero mong manh, số hạng này góp phần chính vào SD_M2,h dự đoán.
