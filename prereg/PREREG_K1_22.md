# PREREG_K1_22 — Pilot K1: luật SD(K, κ) khi đổi phần thời gian quan sát κ · 06-12-2026 (tag `prereg-k1-v1`)

- **Căn cứ:** CP2d QĐ 3, `prompts/PROMPT_22_P2E_K0_K1_20261206.md` Việc 2. K0 ĐẠT (`P2/K0_RESULTS_22.md`).
- **Không nạp firmware; không chạm mạch.** κ đổi bằng lệnh `INACFG` có sẵn của pulse_fw-1.2.
- **Băm hai lần:**
  - `prereg-k1-v1` (file này + code), trước khi job chạm rig;
  - `prereg-k1-v1-params` (T_r đo, lưới cuối, công suất), do job tự tạo trước run lưới đầu.

## 1. Câu hỏi và dự đoán
SD của sai số năng lượng α (Model 2, mọi cửa sổ, trọng số T_r) có theo luật Fourier Var = 2Σ sinc²(qκ)·sinc²(qw/T_r)·Δ_n²(qP/T_r) khi κ = T_c/T_r ∈ {≈ 0,2; 0,5; ≈ 1} không?
- **Dự đoán sắc:** ở κ → 1, sinc(qκ) ≈ ±(1 − κ) với mọi q ⇒ aliasing gần như mất ở **mọi** K (quy tắc "phủ liền").
- Ở ô khoá, SD dự đoán giảm khoảng 400 lần từ κ = 0,5 xuống κ ≈ 1.

## 2. Cấu hình (đối chiếu datasheet INA219, thanh ghi 0x00; bảng bit trong `code/k1/k1_lib.py`)

| Mã | BADC (bus) | SADC (shunt) | κ danh định |
|---|---|---|---|
| 0x3FEF | 1111: 128 mẫu, 68,10 ms | 1101: 32 mẫu, 17,02 ms | 0,19995 |
| 0x3FFF | 1111: 128 mẫu | 1111: 128 mẫu | 0,5 (chuẩn của mọi pha trước) |
| 0x387F | 0000: 9 bit, 84 µs | 1111: 128 mẫu | 0,99877 |

- Ba mã khớp datasheet; không sửa.
- **κ thật lấy từ số đo:**
  - mỗi cấu hình đo T_r 900 s trước lưới;
  - t128 = κ₀·T_r(0x3FFF), với κ₀ = 0,5 ± 0,00075 (P2C; CHAR mini-E1b κ̂ = 0,50025);
  - κ(0x3FEF) = 1 − t128/T_r(0x3FEF);
  - κ(0x387F) = t128/T_r(0x387F).

## 3. Lưới (`code/k1/k1_grid.py`; bản cuối `P2/K1_GRID.csv` theo T_r đo; nháp `P2/K1_GRID_DESIGN.csv`)
- **3 κ × 3 K, 30 run/ô, seed 24.** Hình học theo T_r của từng cấu hình; n khoá khi chốt lưới.

| Mức | w | P | Ghi chú |
|---|---|---|---|
| L (khoá, K ≈ 0) | 0,7 T_r | 4 T_r | |
| M (K ≈ 0,5) | 0,7 T_r | 4 T_r/(1 + 0,5/N) | N = số cửa sổ trong train |
| U (không khoá, K ≥ 7) | 0,3 T_r | 7,85 T_r | K = 13,7 / 8,4 ở κ 0,2 / 0,5 |

- n = round(60 s/P).
- **Thứ tự:** khối 0x3FEF → 0x3FFF → 0x387F. Thứ tự ô ngẫu nhiên trong từng khối (seed 24). Kết thúc job: đặt lại **0x3FFF** và đọc lại.
- **SD_pred nháp:**

| Mức | κ ≈ 0,2 | κ = 0,5 | κ ≈ 1 |
|---|---|---|---|
| L | 0,54 | 0,33 | 0,00081 |
| M | 0,31 | 0,21 | 0,00042 |
| U | 0,018 | 0,030 | 0,00051 |

## 4. Đo, loại run, dự đoán (`code/k1_campaign.py`, `code/analyze_k1.py`)
- **Mỗi run:** off 10 s, plateau 10 s, train khoảng 60 s. α = `alpha_I_m3` của host. MDUMP lưu thô.
- **Luật loại:**
  - §10 PREREG E1;
  - POR là **cfg đọc lại ≠ cfg đã đặt** (CONFIG sau mỗi run; lệch thì dừng an toàn);
  - **I_plat lệch > 3 % so với trung vị của ô** (để bắt cụm sụt dòng đã thấy ở mini-E1b);
  - bù ≤ 3 run/ô.
- **SD_pred²** = trung bình_i Var_θ α(θ) + SD_noise² + trung bình_i u_norm,i².
  - Var_θ α(θ) tính trên cửa sổ thật của run i: nhãn CNVR làm trơn, T_r của run, T_c = κ̂·T_r, xung chữ nhật.
  - **u_norm,i lấy từ chính plateau của run**, không dùng tham số pha khác (bài học u_norm của mini-E1b).
  - **Không** dùng giả thuyết dạng xung, nền hằng số hay u_norm của CHAR.

## 5. Tiêu chí

| Phép | Định nghĩa | Đạt khi |
|---|---|---|
| **T1** (phủ liền) | R = SD_obs(L, κ = 0,5) / SD_obs(L, κ ≈ 1) | cận dưới khoảng bootstrap percentile 95 % (2000 lượt) **> 10** và cả hai ô đủ 30 run |
| **T2** (luật) | SD_obs/SD_pred trong khoảng MC, trên **6 ô có SD_pred ≥ 0,0025** (κ ≈ 0,2 và 0,5 × L, M, U); ô thiếu 30 run tính là trượt | **≤ 1 ô trượt** (≥ 5/6) |

- **Khoảng MC của T2** dùng thủ tục ghi trước, **không dùng α**:
  - trên hình học thật của 30 run (theo bài học K0: trôi T_r trong ô);
  - κ đều trên κ̂ ± √3·u_κ, chung trong mỗi lượt;
  - θ đều; nhiễu Gauss; 2000 lượt; phân vị 2,5–97,5 %.
- **Kết cục: ĐẠT ⇔ T1 và T2.**
- **Phụ** (báo nguyên văn, không thuộc kết cục): ô κ ≈ 1 M và U, dự đoán SD_obs < 0,0025; tỉ số SD(κ = 0,5)/SD(κ ≈ 1) cùng K.

## 6. Công suất (trước khi băm; T_r danh định; `P2/k1/power_design.json`; bản cuối do job tính lại theo T_r đo)

| Giả thuyết | P(T1) | P(T2) | **P(ĐẠT)** |
|---|---|---|---|
| Luật Model 2 đúng | 1,000 | 0,973 | **0,973** (yêu cầu ≥ 0,85) |
| Luật + nền Gauss 0,0015 mỗi run (kiểm độ bền) | 1,000 | 0,971 | 0,971 |
| H_indep: cửa sổ độc lập, SD = SD₁/√N | 0 | 0 | **0** (yêu cầu ≤ 0,05) |
| H_flat: SD không phụ thuộc κ | 0 | 0 | **0** (yêu cầu ≤ 0,05) |

- R dự đoán khoảng 450; dưới nền 0,0015 còn khoảng 195.
- **Luật dừng của job:** sau khi đo T_r, nếu công suất không đạt các ngưỡng trên thì DỪNG (exit 6), trả 0x3FFF và báo anh.
- **Kiểm script:** toàn bộ job và phân tích đã chạy trên bộ giả lập nhận κ (`P2/k1_sim/`). Kết quả: ĐẠT, R = 458, T2 0/6 trượt. Chạy tiếp sau ngắt: đúng. Thiếu file băm code: từ chối chạy.

## 7. Lệch đã khai
1. **Phép thử thứ ba sau dữ liệu** (sau E1, mini-E1b; K0 hồi cứu). Một chip INA219, breadboard, một nguồn. Không có kiểm độc lập (Fable) trước khi chạy.
2. **Phạm vi T2 khác bản prompt.** Prompt ghi "≥ 8/9 ô, trừ ô khoá κ ≈ 1". Tính trước cho thấy ở κ ≈ 1 **cả ba** ô có SD_pred < 0,0025, vì sinc(qκ) ≈ 1 − κ với mọi q. Vì vậy T2 chỉ áp trên 6 ô κ ≈ 0,2 / 0,5 (≤ 1 trượt), ô khoá κ ≈ 1 vào T1, hai ô κ ≈ 1 còn lại là phụ.
3. **Khoảng T2 tính sau khi chạy** bằng thủ tục đã băm trên hình học thật, không dùng α. Khoảng trong `K1_GRID.csv` chỉ dùng cho công suất.
4. **Đo T_r bằng vòng riêng** (MDUMP 100 s), vì `b2_ratio_protocol --measure-tr` hỏi theo khúc 240 s, dài hơn ring 2048 × 66,7 ms ở 0x387F.
5. **κ suy từ T_r** dựa trên κ(0x3FFF) = 0,5 ± 0,00075. Nhiễu shunt 32 mẫu giả định gấp 2 lần 128 mẫu (chỉ ảnh hưởng SD_noise, nhỏ).
6. K của ô ở κ ≈ 1 tính theo `beats_v3` không có nghĩa vật lý (T_c ≈ T_r). Nhãn L/M/U theo P/T_r.
