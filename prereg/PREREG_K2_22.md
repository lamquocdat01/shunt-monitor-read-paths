# PREREG_K2_22 — Pilot K2: luật tản mạn pha trên instrument thứ hai (INA3221, Jetson Orin Nano) · v1

> **Trạng thái:** băm và tag `prereg-k2-v1` **trước CHAR** (20-12-2026). Tham số đánh dấu **[CHAR]** được điền bằng script đã băm ở đây (`code/k2/k2_char.py`, `code/k2/k2_design.py`), rồi băm lần hai `prereg-k2-v1-params` trước run lưới đầu.
> Nguồn: `prereg/PREREG_K2_22_DRAFT.md`, `P2/K2_PLAN_DRAFT.md`, CP2d QĐ 3, CP3b QĐ 3–4, R2 câu 2, 4, 6. Mục "Khác bản nháp" ở cuối liệt kê thay đổi so với nháp và lý do.

## 1. Câu hỏi
Chuỗi INA3221 → thanh ghi shunt → log 1 Hz của Orin là một monitor lọc rồi lấy mẫu. Eq. 2 của bài, với hàm truyền cửa sổ đo được ở CHAR, có dự đoán đúng độ lệch chuẩn theo pha của sai số điện tích chỉ thị α của tải bật/tắt tuần hoàn trên hai đường đọc (log 1 Hz; đọc đồng bộ CVRF) không? Và ô khoá có tản mạn lớn hơn ô không khoá ít nhất 10 lần trên đường log không?

## 2. Đại lượng và chuẩn
- Đại lượng: **điện tích chỉ thị** của rail `VDD_CPU_GPU_CV` (kênh 2, thanh ghi shunt 0x03, LSB 8 mA). Đây là cùng đại lượng của bài ("indicated charge"). Không có thiết bị ngoài.
- **Chuẩn nội bộ:** Q_full = tích phân hình thang của (y − I_b) trên mọi mẫu thô (~818 Hz) trong khoảng tích phân. Đây là chính cảm biến đọc đủ nhịp. Bộ lọc của chip có diện tích 1, nên Q_full bằng điện tích thật của rail trong khoảng, cộng nhiễu và lượng tử hoá.
- α_path = Q_path / Q_full − 1. α đo tản mạn của đường đọc so với cùng cảm biến đọc đủ nhịp. Độ đúng tuyệt đối nằm ngoài phạm vi.

## 3. Mô hình đo và công thức (khoá)
### 3.1 Một đường đọc duy nhất
Một tiến trình (`code/k2/k2_orin.py`, hàm `poll`) hỏi vòng bằng `ina3221_read.INA3221.read_reg` (I2C_RDWR, giao dịch ghép). Mỗi vòng đọc 0x0F (bit 0 = CVRF; đọc thì xoá cờ) rồi 0x03; cứ 64 vòng đọc thêm 0x04 (bus, chỉ ghi sổ). Thời điểm lấy theo `time.monotonic()`. Đây cũng là đồng hồ của bộ tải `gemm_load` và của lưới tick log. Không đọc sysfs song song, trừ một lần đối chiếu ở CHAR.

### 3.2 Hai đường đọc, tái tạo từ cùng chuỗi mẫu
- **Log 1 Hz:** lưới tick t_j = φ0 + j·T_log trên đồng hồ host (φ0 = 0). Giá trị log = mẫu thô mới nhất trước t_j (lag = 0). Trọng số là T_log **[CHAR]**. Q_log = T_log Σ_j (y(t_j) − I_b), lấy trên các tick trong khoảng tích phân.
- **Đồng bộ CVRF:** các mẫu shunt đọc ngay sau một lần thấy cờ CVRF. Trọng số là T_avg **[CHAR]**: Q_cvrf = T_avg Σ (y − I_b).
- Khoảng tích phân [t_on,1 − 3 s, t_off,n + 3 s]. I_b là trung bình mẫu thô trong [t_on,1 − 8,5; t_on,1 − 3,5] ∪ [t_off,n + 3,5; t_off,n + 6,5] s. Sườn lấy từ file `_edges.csv` của `gemm_load`.

### 3.3 Công thức dự đoán
Với y = h * i (bộ lọc tuyến tính, diện tích 1) và lấy mẫu chu kỳ T, công thức Poisson cho:

  Var_θ(α) = 2 Σ_{q≥1} |H(q/T)|² sinc²(q w/T) Δ_n²(q P/T),  Δ_n(y) = sin(πny) / (n sin(πy)).

Với cửa sổ hộp tỉ lệ κ, |H(q/T)| = |sinc(qκ)| và công thức trùng **Eq. 2 của bài**. Ở K2, H là hàm truyền đo ở CHAR, theo quy tắc chọn §4.2: bộ lọc mũ (|H|² = 1/(1 + (2πqτ/T)²)) hoặc hộp độ dài L. Δ_n tính qua y mod 1 (R2 #20).
- Đánh giá V: Monte Carlo 4000 pha đều với xung chữ nhật lý tưởng (`k2_lib.sd_pred_mc`). Dạng đóng (`k2_lib.var_closed`) dùng để kiểm chéo.
- **SD_pred² = V + σ_floor²** (CP3b QĐ 3), với σ_floor ở §4.4.
- Pha: ở mỗi run, job chọn thời điểm xung đầu bằng φ0 + j·T_log + U(0, T_log), nên θ đều so với lưới tick. Pha so với CVRF đều vì đồng hồ chip độc lập với host.

### 3.4 Đếm phách
K = n · min_a |a·P/T − round(a·P/T)|, lấy trên các hài lấy mẫu a có |H(a/T)|² ≥ 0,1·|H(1/T)|². Cách tính này tương đương N|bρ − a| của bài (`k2_lib.beat_K`). K chỉ dùng để mô tả và chọn ô; tiêu chí dựa trên SD.

## 4. CHAR (≤ 30 phút, job tách rời, dữ liệu `~/topic22_k2/data/char_*`)
Kế hoạch `code/k2/plan_char.json`; phân tích bằng `code/k2/k2_char.py`.
1. **Nghỉ 90 s:** T_avg = độ dốc hồi quy thời điểm CVRF theo chỉ số; nhiễu nền.
2. **Bậc tải** (P = 12 s, w = 6 s, n = 4): khớp hai cửa sổ trên 8 sườn, gồm bộ lọc mũ (τ, trễ) và hộp (L, trễ). **Quy tắc chọn: RMS phần dư nhỏ hơn.** Ra ΔI (trung vị mức bật − mức tắt). Hệ số lược κ_comb lấy từ thanh ghi cấu hình (1/(2·số kênh) khi mode = 7). Ở nhịp hỏi ~818 Hz không phân giải được lược 136 µs/818 µs; với sườn cách nhau ≥ 0,4 s, ảnh hưởng của lược lên α là bậc 10⁻⁴ và nằm trong σ_floor.
3. **Đối chiếu log sysfs thật (300 s, một lần):** một luồng đọc `curr2_input` 1 Hz, nhịp như `t05_logger` (sleep phần còn lại của giây), song song với đường đọc thô, trong khi tải bật/tắt P = 3,3 s, w = 1,1 s. Ra **T_log** = trung bình chu kỳ đọc; độ lệch sysfs − thô ở lag tốt nhất trong ±10 ms; tỉ lệ khớp đúng từng LSB. Đây là kiểm tra ngữ nghĩa "log = giá trị tức thời của thanh ghi". Không dùng sysfs trong lưới.
4. **σ_floor (15 run có tải xung, P = 1,37 s, w = 0,55 s, n = 44, pha đều):** ở mỗi run, phần dư r = α_obs − α_luật. α_luật tính tại **đúng** các tick và thời điểm CVRF của run, với sườn đo và nhân của bước 2. Sàn tuyệt đối ν_path = Var(r·Q_full) / L_int (A²·s² trên một giây). Cho một ô: σ_floor = √(ν·L_int) / (ΔI·n·w). Sàn gồm lượng tử hoá, nhiễu, sai khác dạng xung so với chữ nhật và sai số nhân; tất cả đo trên chính INA3221 với chuẩn đọc đủ nhịp. Bất định của ước lượng 15 run được đưa vào khoảng MC (χ², 14 bậc tự do).
5. Run CHAR áp cùng luật loại §8; run bị loại không thay thế; sàn tính trên các run còn lại nếu ≥ 12.

## 5. Thiết kế lưới (`code/k2/k2_design.py`, chạy trên số CHAR)
1. **8 ô** = 2 đường (log; CVRF) × {khoá; không khoá} × 2 mức D = w/P (0,25; 0,5). Có 4 cấu hình tải; mỗi run cho cả hai đường.
   - Khoá: P = m·T_log, w = 0,5·T_log, với m = 2 (D = 0,25) và m = 1 (D = 0,5). K_log = 0 trên cùng đồng hồ.
   - Không khoá: quét P ∈ [0,8; 1,25]·P_khoá, bước 1 ms, w = D·P, n = round(L/P), ràng buộc K_log ≥ 7. Chọn P mà SD_log lớn nhất (Eq. 2, với T_log·{0,999; 1; 1,001}) là nhỏ nhất.
   - Độ dài train L = 60 s. Chỉ được tăng lên 90 hoặc 120 s nếu công suất §7 không đạt (trong ngân sách giờ).
2. 30 run/cấu hình, xen kẽ vòng tròn theo cấu hình. Mỗi run gồm 9 s nghỉ trước, train, 7 s nghỉ sau, rồi 3 s chờ.
3. Khoảng chấp nhận của SD_obs/SD_pred (`k2_lib.band_mc`, B = 20 000): 30 run lấy lại từ phân bố α của luật (MC theo pha), cộng sàn Gauss với σ_floor rút theo χ²₁₄; lấy lượng tử 2,5 % và 97,5 %.

## 6. Tiêu chí (CP2d QĐ 3; CP3b)
- **T1 (đường log):** với mỗi D, R_D = SD(log, khoá, D) / SD(log, không khoá, D). Cận dưới 95 % (bootstrap phân vị, 20 000 lượt, lấy lại độc lập trong từng ô) của **cả hai** R_D phải ≥ 10.
- **T2:** ≥ 7/8 ô có SD_obs/SD_pred trong khoảng §5.3. Cả 8 ô đều được tính: số hạng sàn đo riêng thay cho ngưỡng hiệu lực 0,25 % đặt sau E1 (R2 câu 2). Ô không đủ 30 run hợp lệ tính là trượt.
- **Kết cục: K2 ĐẠT ⇔ T1 và T2 cùng đạt.** Ghi nguyên văn ĐẠT / KHÔNG ĐẠT.
- **Phụ (mô tả, không vào kết cục):** SD_obs so với Model 1 (`sd_indep`); trung bình α theo ô; tương quan α_obs với α_luật tính tại thời điểm thật của từng run (R2 #12); SD(log)/SD(CVRF).

## 7. Công suất (trước băm lần hai) và luật dừng
- Tính bằng `k2_design.py` với số CHAR: P(đạt | luật) ≥ 0,85; P(đạt | cửa sổ độc lập, Model 1) ≤ 0,05; P(đạt | log là trung bình của giây trước, hộp κ = 1) ≤ 0,05.
- Không đạt với L = 60 s thì thử L = 90 s, rồi 120 s, nếu ước lượng giờ lưới ≤ 6 h. Vẫn không đạt thì **KHÔNG chạy lưới**: báo cáo "K2 không khả thi", nêu thiết kế cần gì, STOP.

## 8. Luật loại run (trên Orin ghi sổ; áp bằng `k2_analyze.py`)
Loại run nếu có một trong các điều kiện sau:
- (a) có phiên ssh của `dat` lúc đầu, giữa hoặc cuối run;
- (b) có đơn vị bảo trì (13 loại + anacron, danh sách `MAINT_UNITS`) đang chạy lúc đầu/cuối, hoặc journal ghi đơn vị đó khởi động/kết thúc trong cửa sổ run;
- (c) tj > 85 °C ở giữa hoặc cuối run;
- (d) khoảng trống mẫu thô > 0,1 s, hoặc khoảng giữa hai CVRF > 1,5·T_avg;
- (e) thanh ghi cấu hình đầu hoặc cuối run khác giá trị lúc CHAR;
- (f) `gemm_load` trả mã ≠ 0 hoặc số xung ≠ n.

Bù tối đa 3 run/cấu hình, chạy sau lưới chính, cùng tham số, nhãn `_xNN`. Ô lấy 30 run hợp lệ đầu tiên theo thứ tự (chính rồi bù). Job tự hoãn quanh timer bảo trì sắp chạy và khi tj > 85 °C (chạy lại khi < 72 °C). Việc hoãn không phải là loại run.

## 9. Băm
- `prereg-k2-v1` (trước CHAR): file này, `code/k2/{k2_lib,k2_orin,k2_char,k2_design,k2_analyze}.py`, `gemm_load.cu`, `plan_char.json`, `code/ina3221_read.py`. Danh sách băm: `prereg/K2_CODE.sha256`.
- `prereg-k2-v1-params` (sau CHAR, trước run lưới đầu): `P2/k2/char_k2.json`, `P2/k2/K2_GRID.csv`, `P2/k2/power_k2.json`, `P2/k2/plan_grid.json`. Danh sách băm: `prereg/K2_PARAMS.sha256`.
- Sau tag: không sửa logic. Lệch kỹ thuật ghi `P2/K2_DEVIATIONS.md`.

## 10. An toàn Orin
- Chỉ chạy khi không còn container hoặc job AAP; không chạm thư mục AAP; dữ liệu ở `~/topic22_k2/`.
- Chạy qua `systemd-run --user`, không giữ phiên ssh. Dừng an toàn bằng file `~/topic22_k2/STOP`.
- Trạng thái đầu (20-12 21:47): nvpmodel 15W (mode 0), `nvfancontrol` active, profile quiet. K2 không đổi nvpmodel, quạt hay clock. Kết thúc pha phải không còn tiến trình K2.

## 11. Liên hệ với bài
- ĐẠT: bật `\Ktwotrue`, đuôi tựa "…on Two Instruments", thêm mục K2; ở Limitations nói chuẩn ở Orin là chính cảm biến đọc đủ nhịp.
- KHÔNG ĐẠT hoặc không khả thi: giữ tựa "…on One INA219"; thêm mục K2 ngắn với kết cục nguyên văn; không rút kết luận cho cả lớp monitor.

## Khác bản nháp (07-12) và lý do (trước mọi dữ liệu K2)
1. **Cửa sổ:** nháp giả định "kết quả khối 419 ms, log lấy khối xong gần nhất". Vết bậc thang cũ (`results_22/t02_orin/trace_step.csv`, 21-09) cho đáp ứng dạng mũ, tăng dần qua khoảng 2 s và không reset ở biên CVRF. Vì vậy công thức được viết cho hàm truyền tổng quát H, và CHAR chọn H theo §4.2.
2. **Chuẩn:** α so với chính cảm biến đọc đủ nhịp (Q_full), không so với ΔI·n·w danh định. Lý do: công suất GPU dao động theo nhiệt và DVFS, nên chuẩn danh định sẽ gộp dao động tải vào α.
3. **σ_floor:** CP3b yêu cầu "đọc phủ liền, 15 run". Bản v1 định nghĩa sàn là phần dư so với luật tại thời điểm thật, trên 15 run có tải xung. Lý do: kiểm thử tổng hợp cho thấy sàn đo ở trạng thái ổn định bỏ sót lượng tử hoá khi tín hiệu quét qua các mức (8 mA LSB), làm T2 trượt giả ở các ô có V nhỏ.
4. **T2:** nháp chỉ tính các ô có SD_pred ≥ 0,25 %. Bản v1 tính cả 8 ô (≥ 7/8), vì σ_floor đã nằm trong SD_pred (R2 câu 2).
5. **T1:** lấy cận dưới của cả hai cặp D (nháp: cặp có R nhỏ nhất). Hai cách này tương đương.
6. **Tải:** không có PyTorch trên Orin, nên tải là kernel FMA CUDA (`gemm_load.cu`) bật/tắt theo CLOCK_MONOTONIC.
