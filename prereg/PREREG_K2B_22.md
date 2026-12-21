# PREREG_K2B_22 — Pilot K2b: công thức tản mạn pha trên log sysfs thật của Orin · v1 (21-12-2026)

> Băm và tag `prereg-k2b-v1` **trước CHAR**; tham số **[CHAR]** băm lần hai `prereg-k2b-v1-params` trước run lưới đầu. Nguồn: CP-K2 QĐ 2, R2 vòng hai N1, N3, N4, N8. Thiết kế dựa trên K3 (hồi cứu, `P2/k2b/k3_*.json`), **không phải bằng chứng**.

## 1. Câu hỏi
Công thức phương sai pha với hàm truyền đo được, Var(α) = 2 Σ_q |H(q/T)|² sinc²(qw/T) Δ_n²(qP/T), có dự đoán đúng (i) độ lệch chuẩn của α_path trên **log 1 Hz của một logger sysfs thật, tiến trình rời**, ở các ô **trên sàn**, và (ii) sai số từng run ở ô khoá không?

## 2. Đường đọc, chuẩn, bẫy con trỏ I2C
- **Logger** `code/k2b/k2b_logger.py`: unit systemd riêng, chạy tự do suốt job, đọc `curr2_input` qua driver nhân, nhịp `sleep(1 − elapsed)` như `t05_logger.py`. Không biết gì về tải. T_log **[CHAR]**.
- **Chuẩn nội bộ:** bản ghi thô ~820 Hz cùng thanh ghi (0x03), Q_full = tích phân hình thang. Chỉ là cùng cảm biến đọc đủ nhịp; không nói gì về điện tích thật.
- **α_path** = T̄·Σ(I_log − I_b)/Q_full − 1; T̄ = nhịp trung bình của các dòng log trong khoảng [t_on,1 − 3 s; t_off,n + 3 s]; I_b từ bản ghi thô như K2.
- **Bẫy đua con trỏ:** đọc thô dùng `I2C_RDWR` (ghi con trỏ và đọc trong một giao dịch, nhân giữ khoá bus); driver cũng dùng giao dịch ghép. Kiểm ở **mọi run**: mỗi dòng log phải cách mẫu thô gần nhất trong ±3 ms không quá 3 LSB (24 mA); vi phạm thì loại run (§7, `race`).
- **Pha:** tải bắt đầu ở thời điểm ngẫu nhiên đều U(0, T_log), không đọc tick của logger. Khoá là tự nhiên: tải chu kỳ 1,000 s hoặc 2,000 s trên đồng hồ host, logger trôi ~1 ms mỗi giây.

## 3. Mô hình (khoá, không khớp lại)
Nhân H là bộ lọc mũ τ = 0,4447 s, trễ 12,2 ms, **lấy nguyên từ CHAR của K2** (tag `prereg-k2-v1-params`). SD_pred² = SD_law² + σ_floor². SD_law bằng 1000 pha đều phân tầng.

## 4. CHAR (≤ 35 phút) và sàn độc lập
1. Bậc tải (P 12 s, w 6 s, n 4): chỉ để **kiểm** τ và lấy ΔI. Cổng: cấu hình 0x7C07, nhân mũ thắng hộp, |τ/0,4447 − 1| ≤ 5 %, SD nhịp log < 2 ms, bậc tự do của sàn ≥ 12. Trượt cổng → không chạy lưới.
2. **Sàn:** 4 nhóm × 5 run **lặp cùng pha**. Bộ tải đọc tick thật của logger và đặt xung đầu ở pha cố định θ (0,2 hoặc 0,7). ν = phương sai **trong nhóm** của α_path·Q_full, gộp, chia L_int. σ_floor(ô) = √(ν·L_int)/(ΔI·n·w).
   - **Vì sao không vòng tròn:** cùng pha thì số hạng aliasing là hằng số trong nhóm và tự triệt; công thức không được dùng ở bước nào. Sai khác dạng xung và sai số nhân **không** nằm trong sàn: nếu có, chúng làm phép thử trượt.

## 5. Lưới: 10 ô × 30 run, train 48 s (`k2b_design.py`)
- **3 ô khoá:** (P; w/P) = (1,000 s; 0,25), (1,000 s; 0,50), (2,000 s; 0,35), tức w/T ≈ 0,25; 0,50; 0,70.
- **3 ô không khoá** cùng w/P, K ≥ 2: ô có SD_law nhỏ nhất qua luật dưới (mẫu số của T1).
- **4 ô vùng giữa** K ∈ [0,25; 1,8], w/P 0,30; 0,20; 0,60; 0,15; đích SD 2; 4; 7; 10 %.
- **Luật chọn ô không khoá/giữa:** SD_law ≥ max(3σ_floor; 1,0 %) (K3: từ mức này công thức khớp từng pha, r ≥ 0,97, còn dưới 0,3 % dạng xung thật chi phối); |K − số nguyên| ≥ 0,2; tỉ số đường bao ≤ 1,5 (tránh khoá bị che kiểu 4:5); SD đổi ≤ 15 % khi T ± 0,03 %, w + 20 ms, τ + 5 %.
- Cả 10 ô, kể cả ô khoá, phải có SD_law ≥ 3σ_floor. Xen kẽ vòng tròn.
- Khoảng chấp nhận 95 % của SD_obs/SD_pred: MC 20 000 lượt (30 run từ phân bố pha + sàn, σ_floor theo χ²).

## 6. Tiêu chí. K2b ĐẠT ⇔ T1, T2 và T3 cùng đạt
- **T1:** cận dưới 95 % (bootstrap 20 000) của SD(khoá)/SD(không khoá) ≥ 10 ở **cả ba** cặp cùng w/P.
- **T2:** ≥ 90 % số ô, tức **≥ 9/10**, trong khoảng §5. Ô thiếu 30 run hợp lệ tính là trượt.
- **T3:** ở **mỗi** ô khoá, giữa α công thức (tính tại tick và sườn thật của run) và α đo: r ≥ 0,95 và độ dốc ∈ [0,90; 1,10].
- **Công suất (trước băm lần hai):** P(đạt | công thức) ≥ 0,85; P(đạt | chỉ sàn), P(đạt | cửa sổ độc lập), P(đạt | log = trung bình giây) ≤ 0,05; lưới ≤ 6,5 h. Không thoả với 48 s thì thử 54 s; vẫn không → **KHÔNG chạy**, ghi "K2b không khả thi".
- Báo thêm P(đạt | công thức có sai lệch mô hình 5 % mỗi ô); không dùng làm cổng.
- **Phụ (mô tả):** r và độ dốc ở 7 ô còn lại; trung bình α; phần dư; SD_obs/Model 1; kết cục nếu σ_floor = 0.

## 7. Loại run, bù, dừng
Như PREREG K2 §8: `ssh`, `maint`, `temp` (> 85 °C), `gap` (thô > 0,1 s), `config`, `load`. Bỏ điều kiện khoảng CVRF (không dùng đường CVRF). Thêm: `logger` (hai tick cách > 1,2 s), `race` (§2). Bù ≤ 3 run/ô, nhãn `_xNN`, chạy sau lưới; lấy 30 run hợp lệ đầu. Job tự dừng sau 7,5 h.

## 8. Băm
- v1: file này; `code/k2b/{k2b_logger,k2b_orin,k2b_lib,k2b_char,k2b_design,k2b_analyze}.py`, `plan_char.json`; phụ thuộc K2 đã tag (`k2_lib.py`, `k2_orin.py`, `gemm_load.cu`, `ina3221_read.py`, `char_k2.json`). Danh sách `prereg/K2B_CODE.sha256`.
- params: `P2/k2b/{char_k2b.json,power_k2b.json,K2B_GRID.csv,plan_grid.json}`; `prereg/K2B_PARAMS.sha256`.

## 9. Giới hạn biết trước
Chuẩn là chính cảm biến; không thử κ của INA219, không thử lệch trung bình ở κ ≈ 1. Tick khoá vẫn do người chọn chu kỳ tải là số tròn, nhưng không ai đặt pha. Một bo mạch, một rail, một loại tải GPU.
