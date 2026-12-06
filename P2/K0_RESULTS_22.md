# K0_RESULTS_22 — logger hỏi vòng giả lập, kết quả theo PREREG · 06-12-2026

- **Căn cứ:** `prereg/PREREG_K0_22.md`, tag `prereg-k0-v1` (repo a394fb9). Đây là đăng ký trước **hồi cứu**.
- **Băm:** `prereg/K0_CODE.sha256`, 14 file, kiểm lại trước khi chạy: 0 lệch.
- **Phân tích:** `python code/analyze_k0.py`.
- **Số liệu:** `P2/numbers_k0.json`; từng run: `P2/k0/alpha_poll_runs.csv`.
- **Hình:** `P2/fig_k0_sd.png`.

## Kết cục (nguyên văn): **ĐẠT**

| Tiêu chí | Ngưỡng | Kết quả | |
|---|---|---|---|
| (a) Tổ hợp trong khoảng MC | ≥ 0,90 (≥ 126/140) | **130/140 = 0,929** | đạt |
| (b) Độ dốc ln SD_obs theo ln SD_pred | ∈ [0,9; 1,1] | **0,9996** (bootstrap 95 % [0,986; 1,014]) | đạt |

## Theo T_poll

| T_poll | κ_eff | Tổ hợp | Trong khoảng | Độ dốc | Trung vị SD_obs/SD_pred |
|---|---|---|---|---|---|
| 155 ms | ≈ 0,43 | 46 | 42 | 1,004 | 1,042 |
| 500 ms | ≈ 0,13 | 47 | 45 | 1,001 | 1,001 |
| 1000 ms | ≈ 0,067 | 47 | 43 | 0,998 | 0,996 |

- SD_pred trải từ 0,0035 đến 2,09, gần 3 bậc. Trung vị tỉ số 1,008 (IQR 0,944–1,077).
- Thưa hoá làm SD dự đoán tăng khoảng 2,7 lần (trung vị SD_full/SD_pred 0,37). Giả thuyết "thưa hoá không đổi SD" có P(ĐẠT) = 0 theo thiết kế.
- Các ô mini-E1b có 23/24 tổ hợp trong khoảng.

## 10 tổ hợp ngoài khoảng (báo nguyên văn)

| Ô | T_poll | Tỉ số | Khoảng | SD_pred |
|---|---|---|---|---|
| locked_x0.20_D10 | 155 | 0,894 | [0,907; 1,070] | 0,906 |
| locked_x0.20_D10 | 500 | 0,893 | [0,900; 1,071] | 0,906 |
| locked_x0.20_D10 | 1000 | 0,894 | [0,909; 1,071] | 0,906 |
| null_x0.70_D10_pair_n127 | 155 | 1,382 | [0,683; 1,268] | 0,040 |
| main_x0.500_D10 | 155 | 0,734 | [0,747; 1,261] | 0,011 |
| main_x3.000_D25 | 155 | 0,725 | [0,755; 1,217] | 0,011 |
| main_x1.000_D05 | 500 | 1,272 | [0,748; 1,235] | 0,101 |
| main_x0.200_D10 | 1000 | 1,162 | [0,847; 1,135] | 0,034 |
| null_x0.35_D05 | 1000 | 0,663 | [0,664; 1,242] | 0,084 |
| b_main_x1.000_D10 | 1000 | 1,239 | [0,705; 1,207] | 0,131 |

- **locked_x0.20_D10** trượt ở cả 3 T_poll, cùng tỉ số khoảng 0,89. Trong ô khoá, SD bị chi phối bởi pha θ giữa tải và INA219. Pha này không đều giữa các run (giới hạn #4 đã khai trước) và chung cho cả 3 T_poll, nên ba lần trượt này không độc lập.
- 7 tổ hợp còn lại trượt sát mép khoảng, ở cả hai phía.

## Ý nghĩa và giới hạn
- **Kết luận:** ở vùng SD ≥ 0,0025, Model 2 thưa hoá dự đoán đúng SD của sai số năng lượng khi phần thời gian quan sát giảm từ 0,5 xuống khoảng 0,07, trên dòng đo thật của 1410 run.
- **Giới hạn** (PREREG §9):
  - hồi cứu, cùng một chip, cùng dữ liệu đã dùng;
  - logger theo đồng hồ của MCU, không có jitter của host thật;
  - không có kiểm độc lập trước khi chạy.
- K0 kiểm mô hình cửa sổ khi κ_eff nhỏ. K0 **không** kiểm κ > 0,5; phần đó thuộc K1.
- **Kế tiếp:** theo CP2d QĐ 4, K0 ĐẠT thì chuẩn bị K1 và hỏi anh trước khi chạy.
