# PREREG_E1_22 — Đăng ký trước chiến dịch E1 (Đề tài 22, P2A)

**Trạng thái:** BẢN CHỐT CHỜ DUYỆT CP2a. Sau tag `prereg-e1-v1`, file này không được sửa. Muốn đổi thì làm amendment có hash ở §Lịch sử.
**Ngày:** 04-12-2026. **Rig:** ESP32-S3 DevKit + `pulse_fw-1.2` (GPIO6) + INA219 (0x40, shunt R100), tải R_ref 1 Ω (2 W, dung sai không ghi) nối tiếp 3 × 10 Ω (5 W), IRLZ44N, nguồn là củ sạc USB 5 V. Mọi số đo của rig ở `P2/rig_char_22.json`.

## 1. Câu hỏi đo
Mô hình bất định Model 2 (`THEORY_22_v3.md` §2.3) có dự đoán được độ lệch chuẩn giữa các run của α_I, theo số phách K đo được, trên tải chuẩn không? (Giữ nguyên `P1/E1_PLAN_v3.md` §1.)

## 2. Measurand
- **α (mọi ô):** 1 + α_I = T_r Σ_{k∈W} (Î_k − Ī_off) / [(Ī_plat − Ī_off)·Σ t_on] = (1 + δ_alias)(1 + δ_sw)(1 + δ_T)(1 + δ_dc)(1 + δ_q). Tính từ DÒNG, đếm mọi cửa sổ (`e1_host.alpha_I_m3`, MDUMP).
- **E_m (chỉ ô không khoá):** năng lượng cấp vào nhánh tải. ΔE_sw bỏ khỏi E_m (CP1d QĐ 4); δ_sw giữ trong α.
- Phương trình đo đầy đủ: `P1/MEASUREMENT_MODEL_22_v3.md` (hash ở `PREREG_E1_22.sha256`).

## 3. Số đo rig thay giả định P1 (Việc 4)
| Đại lượng | Giả định P1 | Đo P2A (04-12) | Nguồn |
|---|---|---|---|
| T_r (chu kỳ CNVR) | 136,20 ms | **133,28733 ms** (se 0,003 µs; 2,0 h; 53 369 nhãn) ⇒ T_c = T_r/2 = 66,644 ms | `rig_char_20261204/tr_allan.json` |
| Jitter nhãn CNVR | 715 µs | **320 µs** (cc 453 µs/√2; p99 cc 713 µs) | như trên, `tr_partial.json` |
| Trôi T_r | — | phần dư quanh đường thẳng 2 h: rms 9,2 ms, max 19,4 ms; ADEV 8,8e-6 @ 60 s | như trên |
| σ_conv / cửa sổ | 10 µV (1 LSB) | sd đo 0,5 µV (< 1 LSB, bị lượng tử che) ⇒ **dùng u lượng tử 10/√12 = 2,89 µV** (bảo thủ) | `por30_meter.log` |
| I_on | 0,498 A | **0,141 A** | `stage1b`, plateau 04-12 |
| δ_clk | ±50 ppm (UNVERIFIED) | **+4,34 ppm** so đồng hồ PC (triệt trong α, chỉ vào E_m) | `clk_ppm.json` |
| R_src | — | **4,62–4,73 Ω** ⇒ cận \|δ_dc\| ≤ 9,8–12,8 % theo D | `dcdc_check.json` |
| δ_sw | đo bằng TWOWIDTH | **không đo được** (độ phủ 0,265 < 0,90 ở fw 1.2) ⇒ **Type B: δ_sw = 0 ± 1 µs** (anh Đạt chọn 04-12); w nhỏ nhất 13,33 ms ⇒ ≤ 7,5e-5 | `fswitch.json` |
| R_shunt | đo tỉ số với R_ref ±0,1 % | **không đo** (anh Đạt chọn 04-12, que tay tản 5–8 %) ⇒ danh định 0,100 Ω, Type B theo dung sai NSX. Triệt trong α; chỉ vào E_m | sổ B1 04-12 |

## 4. Lưới cuối (n KHOÁ)
- File: `P2/E1_GRID_SHORT10.csv` (sinh bởi `code/make_e1_grid_final.py --seed 22 --n-seeds 3 --tr-ms 133.28733 --i-on-a 0.1410 --sigma-conv-uv 2.89 --jitter-us 320 --off-s 10 --plat-s 10 --tag SHORT10`).
- Hình học ô v2 co theo T_r đo/136,20 = 0,978615 (giữ x = w/T_c và ρ = T_r/P); gap nguyên µs, gap ≥ 3w + 1 µs (duty ≤ 25 % của firmware).
- **n khoá theo cột `n_pulses`**; host đọc cột này (`LOCKED_N`, `b2_ratio_protocol.py`), không tính lại từ 60 s/P.
- **39 ô = 37 ô v3 + 2 ô cặp n lẻ.** Ô a chẵn khoá n₀ = round(441·T_r/P) = 126 (train = 441·T_r); cặp n₀ + 1 = 127.
- Pha mỗi run: off 10 s + plateau 10 s + train ~60 s (**SHORT10**, phương án rút ngắn #2; xem §11). 30 run/ô.
- Kết quả lưới: 39/39 ô hợp lệ (0 ô dừng; MC lệch dạng đóng tối đa 0.15 %), **31/39 ô phân biệt được** (iid 39, chữ nhật 31; ngưỡng CP1c 24); khoảng chấp nhận trong [0.644; 1.308].

## 5. Tiêu chí chính (định trước)
1. **Theo ô:** SD_obs/SD_pred ∈ [lo_accept; hi_accept] của ô trong CSV. SD_pred² = trung bình V_pred,i + SD_noise², V_pred,i = `sd_pred_m2_run`² (Model 2 tại thời điểm cửa sổ thực đo của run, `fitted_window_starts_us`, T_c = T̂_r/2). Không dùng K mục tiêu, T_c danh định, hay hàm Model 1.
2. **Toàn lưới:** PASS nếu số ô ngoài khoảng ≤ **k_allowed = 5** (FAIL oan 0.0120 trên MC độc lập 2000 lưới).
3. **Đường SD(K):** hồi quy α_i² theo V_pred,i trên mọi run nhóm kband/locked/multibeat; khoảng 95 % của hệ số góc phải chứa 1.
4. **Trung bình:** \|mean α_I\| ≤ 2·SE + cận (δ_sw + δ_T + δ_dc) của ô. **Ghi trước:** với R_src đo được, cận δ_dc lớn (≈ 10–13 %), nên tiêu chí 4 gần như không ràng buộc; báo kèm, không dùng làm bằng chứng cho Model 2.
5. Không dùng F-test (α_I không Gauss).

## 6. Phép thử phân biệt n chẵn/lẻ (CP1d QĐ 3)
| Ô | n | Model 1 dự đoán SD | Model 2 dự đoán SD |
|---|---|---|---|
| null_x0.35_D05 | 126 | ≈ 0 | 1,66e-5 (≈ 0, train = 441·T_r) |
| null_x0.35_D05_pair_n127 | 127 | ≈ 0 | 0,00689 |
| null_x0.70_D10 | 126 | ≈ 0 | 6,19e-6 (≈ 0) |
| null_x0.70_D10_pair_n127 | 127 | ≈ 0 | 0,00575 |
Model 1 đúng nếu cả hai ô cặp ở trong khoảng nhiễu; Model 2 đúng nếu ô n = 127 nằm trong khoảng Model 2 của nó (≠ nhiễu) còn ô n = 126 nằm trong khoảng nhiễu. Ghi kết quả cả hai chiều.

## 7. Luật chọn (F)/(U) cho δ_alias
Từng run: nếu hồi quy nhãn CNVR trong run hợp lệ (≥ 50 nhãn, phần dư rms ≤ 3 × 320 µs, không khe hụt > 2 T_r) thì u(φ̂) ≈ jitter/√n_lab ≪ T_c ⇒ dùng **(F)** (pha cố định đã đo; luật 1 THEORY_v3 §4.3). Ngược lại dùng **(U)** (pha đều) cho run đó và ghi cờ. Không dùng luật 0.

## 8. Kiểm hợp lệ JCGM 101 §8 từng ô
Mỗi ô: GUF y ± k·u_c so với khoảng đối xứng 95 % của MCM (7.9.2, n_dig = 2). GUF hợp lệ khi d_low, d_high ≤ δ; không hợp lệ thì báo khoảng MCM. Không dùng k = 2 khi §8 không đạt.

## 9. Thứ tự ô
Ngẫu nhiên hoá bằng `rng.shuffle` của host, **seed = 22** (`--seed 22`), một hoán vị cho cả chiến dịch; ô nào chưa xong khi dừng thì chạy tiếp theo đúng hoán vị đó.

## 10. Luật loại run (định trước)
Loại một run (ghi lý do, không chạy bù quá 3 run/ô) khi:
- INA219 POR (cfg đọc lại ≠ 0x3FFF) hoặc `ina_ok` = 0;
- mất CNVR: khe hụt > 2 T_r trong train, hoặc < 90 % số nhãn kỳ vọng;
- n_sat > 0 hoặc ovf > 0;
- nhiệt DS18B20 trên trở tải thay đổi > 2 °C giữa plateau và train, hoặc > 45 °C;
- I_plat lệch > 5 % so với trung vị của ô (dấu hiệu tiếp xúc breadboard hở/chập chờn — đã thấy 4 lần ngày 04-12);
- watchdog/ERR từ firmware.
Ô có > 3 run loại thì báo "không đủ dữ liệu", không tính vào luật toàn lưới.

## 11. Lịch chạy và rút ngắn
- Mỗi phiên: `--measure-tr 1800` trước lưới; T̂_r của phiên dùng cho dự đoán của phiên đó.
- Giờ máy: 29.9 h (SHORT10, 92 s/run gồm hệ số 1,15). **Chạy liên tục** thay vì đêm 8 h (phương án #1), khi không ai chạm mạch.
- Phương án #2 (off/plateau 10 s thay 30 s) giữ nguyên số ô phân biệt được và luật toàn lưới (so `E1_GRID_FINAL.csv`: 30/30 s: 31/39 ô phân biệt được, k_allowed 5, FAIL oan 0.0115, 44.9 h).

## 12. Đối chiếu oracle (Việc 5.5, Amendment 01-P1c)
`P2/oracle_check/check_A6_final.py` (bản sao của `P1/s3br_check/check_A6_model2_mc.py`, cùng n, P, T_r đo): **10/10 ô PASS**, \|tỉ số − 1\| tối đa 0.34 % (`P2/oracle_check/out_A6_E1_GRID_SHORT10.txt`). Ngưỡng ≤ 2 %.

## 13. Lệch so với kế hoạch P2A (khai trong bài)
1. R_shunt không đo bằng phương pháp tỉ số (que tay không đạt Kelvin; anh Đạt chọn B). E_m mang u(R_sh) Type B theo dung sai NSX; α không bị ảnh hưởng.
2. R_ref là trở 2 W 1 Ω không ghi dung sai — chỉ còn vai trò một phần của tải.
3. δ_sw Type B 0 ± 1 µs thay TWOWIDTH (fw 1.2 hỏi INA mỗi ~2 ms).
4. Nguồn là củ sạc USB qua cáp cắt; R_src ≈ 4,7 Ω.
5. DS18B20 chỉ trên một trở tải (không trên R_ref).
6. σ_conv dùng u lượng tử 2,89 µV thay sd đo 0,5 µV (bảo thủ).

## §Lịch sử
**Amendment 01-P1c (nguyên văn quyết định CP1d QĐ 5):** phép chấp nhận R-M2 của prompt P1c ("trùng oracle S3b-R ≤ 2 %") sai về thiết kế, vì oracle dùng n, P khác host. Đối chiếu đúng là ở cùng n, P: lệch ≤ 0,27 % trên 8/8 ô, nên chấp nhận. Bảng nguyên văn: `P1/E1_PLAN_v3.md` §6 (theo đúng chữ: 0/8 ô đạt; ở cùng n, P: 8/8 đạt, lệch tối đa 0,27 %).
