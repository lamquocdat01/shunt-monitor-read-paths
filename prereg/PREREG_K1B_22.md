# PREREG_K1B_22 — Pilot K1b: điện tích thừa cố định mỗi xung ở κ ≈ 1 · 09-12-2026 (tag `prereg-k1b-v1`)

- **Căn cứ:** CP3 QĐ 3; `prompts/PROMPT_22_P3_REVISE_K1B_20261207.md` Việc 1; HN `P3/HN_BIAS_KAPPA1.md` (mean α 387F đã biết: +0,01182 / +0,01161 / +0,02968).
- **Không nạp firmware, không chạm mạch;** chỉ `INACFG`. Code: `code/k1b_campaign.py` (dùng lại `k1_campaign.run_block`), `code/k1b/k1b_lib.py`, `code/k1b/k1b_grid.py`, `code/analyze_k1b.py`. Băm `prereg/K1B_CODE.sha256`; job từ chối chạy nếu lệch.
- **Câu hỏi:** ở 0x387F (κ̂ = 0,998713), mean α_j = q₀/w_j + c? (q₀: điện tích thừa mỗi xung, đơn vị ms × ΔI, so với chuẩn ΔI·Σt_on.)

## 1. Lưới (`P3/k1b/K1B_GRID.csv`; 8 ô × 15 run, seed 25, thứ tự ô ngẫu nhiên; run: off 10 s, plateau 10 s, train ≈ 60 s)
| Ô | vai | w (ms) | khoảng nghỉ (ms) | n | duty | nghỉ/τ |
|---|---|---|---|---|---|---|
| W08, W13, W22, W36, W60 | độ rộng (tiêu chí) | 8 / 13 / 22 / 36 / 60 | 37,7 / 61,3 / 103,7 / 169,7 / 282,9 | 1312 / 808 / 477 / 292 / 175 | 17,5 % | 13,7–103 |
| G13S / G13L | khoảng nghỉ (S1) | 13 | 40 / 300 | 1132 / 192 | 24,5 % / 4,2 % | 14,6 / 109 |
| R387FU | lặp ô 387F_U của K1 (S2) | 20,019 | 503,8 | 115 | 3,8 % | 183 |
- w trải 7,5 lần; τ = 2,75 ms (vọt dòng CHAR); mọi khoảng nghỉ ≥ 13 τ; duty ≤ 25 % (giới hạn firmware).

## 2. Tiêu chí (chỉ 5 ô độ rộng; 15 run hợp lệ đầu tiên mỗi ô; WLS trên mean ô, trọng số 1/se², se = SD/√15)
| Phép | Định nghĩa | Đạt khi |
|---|---|---|
| **T1** | A: m = q₀/w + c; B: m = c. ΔBIC = χ²_B − χ²_A − ln 5; R²_w = 1 − χ²_A/χ²_B | ΔBIC ≥ 10 **và** R²_w ≥ 0,90 |
| **T2** | q₀ (ước lượng điểm) | 0,45 ≤ q₀ ≤ 0,70 ms |
| **T3** | c (ước lượng điểm) | \|c\| ≤ 0,003 |
- **Kết cục: ĐẠT ⇔ T1 ∧ T2 ∧ T3.** Ô độ rộng thiếu 15 run hợp lệ (sau ≤ 3 run bù) ⇒ KHÔNG ĐẠT.
- **Luật loại run:** như PREREG K1 (`k1_lib.classify_cell_k1`: §10 E1; POR = cfg đọc lại ≠ 0x387F; I_plat lệch > 3 % trung vị ô); bù ≤ 3 run/ô.
- **Báo kèm, không thuộc kết cục:** bootstrap 95 % q₀, c (2000, seed 25); S1: |m_G13S − m_G13L| > 3·SE ⇒ "q₀ phụ thuộc khoảng nghỉ"; S2: m(R387FU) − 0,029680 (K1); S3: m·w từng ô; S4 I(t).

## 3. Công suất (tính trước khi băm, `P3/k1b/power_k1b.json`, 2000 lượt; SD run = max(1,5·SD_pred; 0,0009))
| Giả thuyết | P(T1) | P(T2) | P(T3) | **P(ĐẠT)** |
|---|---|---|---|---|
| H1: q₀ = 0,565 ms, c = 0, lệch mô hình từng ô 4 % | 1,000 | 1,000 | 0,996 | **0,996** (≥ 0,85) |
| H1b: q₀ = 0,629, c = −0,0018 (khớp thẳng 3 ô K1), lệch 4 % | 1,000 | 0,995 | 0,873 | 0,872 |
| H0: lệch hằng 0,0175 ± 0,002 từng ô | 0,013 | 0 | 0 | **0** (≤ 0,05) |
| H0w: lệch hằng 0,0175 ± 0,005 từng ô | 0,021 | 0 | 0 | 0 |
- Kiểm script trên bộ giả lập (`P3/k1b_sim`, q₀ = 0,60): ĐẠT, q₀ = 0,6001; null q₀ = 0 (`P3/k1b_sim0`): KHÔNG ĐẠT (ΔBIC −1,1).

## 4. Đo trực tiếp I(t) (pha `itrace`, ≤ 10 phút, cuối job; chỉ mô tả)
- Firmware hỏi INA219 theo CNVR mỗi ≈ 1 tick + 3 lần đọc I²C 100 kHz (≈ 2–3 ms); ring 2048 nhãn. **Không đổi firmware:** đặt `INACFG 3805` (shunt-only, 9 bit, 84 µs); nếu < 150 nhãn/s thì `3807` (shunt + bus 9 bit). Mỗi mẫu là trung bình 84 µs, pha ngẫu nhiên so với xung ⇒ lấy mẫu thời gian tương đương.
- PLATEAU 3 s (I_off, I_plat), rồi các TRAIN ngắn (w 13 ms × 25 xung; w 60 ms × 6 xung), MDUMP sau mỗi train; gom theo pha, bin 0,1 / 0,25 ms.
- Ra: q_total = q_pre (5 ms trước sườn lên) + q_rise (trong xung, so với I_plat) + q_fall (30 ms sau sườn xuống), độ trễ tắt 50 %, so với q₀ fit. Mốc thời gian mẫu lệch cỡ ±0,5 ms (độ trễ I²C): chia q₀ giữa sườn lên và sườn xuống chỉ là mô tả.

## 5. Diễn giải viết sẵn (CP3 QĐ 3)
- **ĐẠT:** "Each pulse carries a fixed excess charge q₀ ≈ ⟨q₀⟩·ΔI relative to the rectangular reference ΔI·Σt_on. The bias at κ ≈ 1 therefore belongs to the rectangular reference, not to the monitor: continuous coverage reports this charge, partial coverage aliases it."
- **KHÔNG ĐẠT:** "The bias of +1.2 % to +3.0 % at κ ≈ 1 remains unexplained. We make no claim of trueness at κ ≈ 1; continuous coverage removes the aliasing variance, not this bias."

## 6. Lệch đã khai
1. Phép thử thứ năm sau dữ liệu; mean α 387F của K1 đã biết và dải T2 suy từ chúng. Một chip INA219, một nguồn, breadboard.
2. Không đo lại T_r 900 s: lưới tính theo ms, không theo T_r; T_r từng run vẫn ghi (cột Tr_us). Thử khô đo T_r 40 s.
3. T3 có công suất 0,87 nếu c thật = −0,0018 (khớp thẳng K1): kết cục KHÔNG ĐẠT vì T3 vẫn được báo nguyên văn.
4. Hậu nghiệm (HN, ghi nhãn, ngoài kết cục): với q₀ đo, mean α của ô E1/K1 ở κ = 0,5 và 0,2 có khớp q₀/w không (|m − q₀/w| ≤ 2·SE).
