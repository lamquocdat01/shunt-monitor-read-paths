# PREREG_K0_22 — Pilot K0: logger hỏi vòng giả lập trên dump sẵn có · 06-12-2026 (tag `prereg-k0-v1`)

**Loại: đăng ký trước HỒI CỨU.**
- Dữ liệu đã có: 1410 run, gồm E1 1170 và mini-E1b 240. Dữ liệu này đã dùng cho E1, P2C và mini-E1b.
- Thống kê thưa hoá dưới đây **chưa từng được tính** trên dòng đo trước khi băm.
- Trước khi băm chỉ dùng hình học: nhãn CNVR, t0, t1, n, P, D_meas. Kiểm script bằng dòng **tổng hợp** (`P2/k0/synthetic/`).
- Căn cứ: CP2d QĐ 3.

## 1. Câu hỏi
Khi phần thời gian quan sát giảm từ κ = 0,5 xuống κ_eff = T_c/T_poll ≈ 0,44 / 0,13 / 0,07, SD của sai số năng lượng có theo Model 2 thưa hoá không?

## 2. Logger giả lập (`code/k0/k0_lib.py`)
- T_poll ∈ {155, 500, 1000} ms. Lần hỏi j ở p_j = r_0 + ψ + j·T_poll, với r_k là nhãn CNVR làm trơn.
- Mỗi lần hỏi giữ **chuyển đổi mới nhất** đã sẵn sàng.
- Q = T_poll·Σ(I − I_off) trên các lần hỏi có cửa sổ chồng [t0 − T_r, t1 + T_r]. α = Q / ((I_on − I_off)·Σw) − 1.
- **ψ của từng run (luật ghi trước):** `default_rng(25)` duyệt theo thứ tự (dataset, point_id, run, T_poll), ψ ~ U[0, T_poll). Giá trị đã ghi sẵn trong `P2/k0/pred_runs.csv`.

## 3. Dự đoán (không có số hạng dạng xung, nền hằng số hay u_norm)
- α(θ, ψ) = (T_poll/T_c)·Σ_j O_c(j)(θ)/(n·w) − 1, với θ ~ U[0, T_r) và ψ ~ U[0, T_poll) độc lập.
- V_i = Var_{θ,ψ} α trên cửa sổ thật của run i (lưới 256 × 512, κ = 0,5, T_r của run).
- SD_pred² = trung bình_i V_i + SD_noise,poll². SD_noise,poll là công thức nhiễu của E1 với trọng số T_poll.
- **Tự kiểm** (`P2/k0/selfcheck.json`), đạt cả 4:
  - C1: T_poll = T_r trùng Model 2, lệch tương đối 1,1e-9;
  - C2: mô phỏng miền thời gian trực tiếp, |ΔSD|/SD ≤ 0,57 % (ngưỡng 1 %);
  - C3: T_poll = m·T_r trùng Fourier của oracle S3b, lệch 8e-5;
  - C4: độ phân giải lưới, lệch 0,27 %.

## 4. Tập kiểm
- Mọi ô E1 (39) và mini-E1b (8), 30 run hợp lệ mỗi ô (luật §10 PREREG E1, 0 run loại), × 3 T_poll = 141 tổ hợp.
- **Tổ hợp vào phép thử: SD_pred ≥ 0,0025** (sàn hiệu lực). Kết quả: **140**. Riêng `main_x0.200_D25` ở 155 ms bị loại (SD_pred 0,0019).
- Danh sách, SD_pred và khoảng nằm trong `P2/K0_CELLS.csv`.

## 5. Khoảng MC (`code/k0/k0_design.py`)
- Dùng hình học thật của 30 run trong ô. T_r của từng run lấy từ chính run (se ≈ 0,1 µs).
- κ dùng chung trong một lượt, 7 mức đều trên 0,5 ± 0,00075.
- Mỗi run một (θ, ψ) đều trên bảng 128 × 256, cộng nhiễu Gauss SD_noise,poll.
- Khoảng = phân vị 2,5–97,5 % của SD_sim/SD_pred,sim, 2000 lượt (seed 2501).

## 6. Tiêu chí (ghi trước, `code/analyze_k0.py`)
- **(a)** Tỉ lệ tổ hợp có SD_obs/SD_pred trong khoảng **≥ 0,90**, tức ≥ 126/140.
- **(b)** Độ dốc OLS của ln SD_obs theo ln SD_pred trên 140 tổ hợp **∈ [0,9; 1,1]**.
- **K0 ĐẠT ⇔ (a) và (b).** Ngược lại KHÔNG ĐẠT.
- Báo kèm nhưng không thuộc tiêu chí: bootstrap của độ dốc, tách theo T_poll, trung bình α_poll.

## 7. Công suất (2000 lượt độc lập, seed 2502)

| Giả thuyết | P(ĐẠT) | Ghi chú |
|---|---|---|
| Model 2 thưa hoá đúng | **0,9965** | trung bình 95,0 % tổ hợp trong khoảng; độ dốc 95 %: [0,986; 1,017] |
| H_full: thưa hoá không đổi SD (SD = Model 2 đủ nhịp) | **0** | trung bình 39 % tổ hợp trong khoảng |

- Trung vị SD_full/SD_pred là 0,37, tức thưa hoá làm SD dự đoán tăng khoảng 2,7 lần.
- Kiểm script trên dòng tổng hợp: 130/140 trong khoảng, độ dốc 0,999, ĐẠT. Độ phủ khoảng ở 4 ô kiểm riêng là 0,94–0,98.

## 8. Luật dừng
**K0 KHÔNG ĐẠT** thì không làm K1 (CP2d QĐ 4). Viết `P2/P2E_REPORT_22.md` rồi STOP.

## 9. Lệch và giới hạn đã khai
1. Hồi cứu trên dữ liệu đã dùng. Đây là phép thử thứ ba sau dữ liệu (CP2d QĐ 5).
2. Cùng một chip, cùng dòng đo. K0 kiểm mô hình cửa sổ ở κ_eff nhỏ, không phải instrument độc lập.
3. Logger hỏi theo đồng hồ của MCU (nhãn CNVR), không có jitter của host thật.
4. Ô khoá ở E1 có pha θ không đều giữa các run (ví dụ `locked_x0.20_D10`, trung bình α −0,46), trái giả định θ đều của mô hình. Không loại trước.
5. Phần nền chưa mô hình hoá (≈ 0,1–0,3 % ở E1) không có trong dự đoán. Ngưỡng 0,0025 hạn chế ảnh hưởng của nó.
6. Không có kiểm độc lập (Fable) trước khi chạy.
