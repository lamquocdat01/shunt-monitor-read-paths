# HN_BIAS_KAPPA1 — Kiểm hậu nghiệm lệch trung bình ở κ ≈ 1 (CP2e QĐ 5) · 07-12-2026

**Nhãn: HẬU NGHIỆM (HN).** Không đo mới, không đổi dữ liệu K1, không đổi kết cục K1.

## 0. Tiêu chí (ghi trước khi tính, theo PROMPT_22_P3 Việc 1)
- Giả thuyết (CP2e QĐ 5): khi phủ liền (κ ≈ 1), monitor tích phân cả điện tích vọt lúc bật, còn chuẩn tham chiếu
  Q_ref = (I_plat − I_off)·Σt_on coi xung là chữ nhật. Với dạng h(t) = 1 + a·e^{−t/τ}, điện tích thừa mỗi xung
  ≈ a·τ·(1 − e^{−w/τ}) ≈ a·τ (w ≫ τ), nên lệch tương đối ≈ a·τ / w và tích (mean α × w) ≈ a·τ.
- Đầu vào: `P2/k1/grid/runs.csv` (cột `alpha_I_m3`, đúng α của phân tích K1), ba ô 0x387F; w lấy từ `P2/K1_GRID.csv`.
  a·τ tham chiếu: CHAR `P2/e1b/floor_params.json` (a = 0,1225; τ = 2750 µs ⇒ 337 µs); P2C 360 µs (đối chiếu).
- Tính: (mean α × w) từng ô, khoảng bootstrap 95 % (10 000 lần lấy lại run, seed 22).
- **Khớp** nếu cả ba tích (ước lượng điểm) nằm trong ±30 % của a·τ CHAR, tức [236; 438] µs.
  Khớp → câu Discussion "giới hạn của chuẩn tham chiếu chữ nhật". Không khớp → "chưa giải thích". Cả hai trường hợp đều gắn nhãn HN.
- Minh bạch: trung bình α từng ô đã được báo trong `P2/K1_RESULTS_22.md` §3 trước phiên này; tiêu chí lấy nguyên văn từ prompt, không chỉnh theo số.

## 1. Kết quả (`code/hn_bias_kappa1.py`, số ở `P3/hn_bias_kappa1.json` và `P3/numbers_p3.json`)

| Ô | w (ms) | n | mean α | SE | mean α × w (µs) | bootstrap 95 % | / a·τ CHAR | trong [236; 438] |
|---|---|---|---|---|---|---|---|---|
| 387F_L | 46,711 | 30 | +0,01182 | 0,00014 | 552 | [540; 565] | 1,64 | không |
| 387F_M | 46,711 | 30 | +0,01161 | 0,00016 | 542 | [528; 557] | 1,61 | không |
| 387F_U | 20,019 | 30 | +0,02968 | 0,00008 | 594 | [591; 597] | 1,76 | không |

**Kết luận theo tiêu chí: KHÔNG KHỚP → "chưa giải thích".** Ba tích đều ngoài ±30 % của a·τ CHAR (337 µs) và cũng ngoài ±30 % của a·τ P2C (360 µs).

## 2. Mô tả thêm (HN, không đổi kết luận)
- Tích gần như hằng: 542–594 µs (chênh ≈ 10 %) trong khi w đổi 2,3 lần. Tức là lệch tỉ lệ nghịch với w, như một lượng điện tích thừa cố định mỗi xung (≈ 0,55–0,6 ms × I_plat).
- Nhưng độ lớn gấp 1,6–1,8 lần vọt dòng đo độc lập (CHAR). Giả thuyết "chỉ vọt mũ một hằng số" không đủ; các nguồn khác chưa tách: sườn tắt/bật của MOSFET, δ_sw, đuôi dài hơn của dạng xung (CHAR khớp mũ một hằng số, phần dư còn gấp 3,5 lần lượng tử — LIMITATIONS #7), I_plat của cấu hình 0x387F (32 mẫu) so với 0x3FFF.
- Ở κ 0,2 / 0,5 tích có khoảng bootstrap rộng hàng nghìn µs (aliasing che lệch); hai ô U có tích 388–415 µs nhưng khoảng [−61; 853] và [200; 613] không phân biệt được.

## 3. Câu đưa vào bài (Discussion, nhãn post hoc)
"At κ ≈ 1 the mean of α is +1.2 % to +3.0 %, far above its standard error. The product (mean α)·w is nearly constant (0.54–0.59 ms), which points to a fixed excess charge per pulse, but it is 1.6–1.8 times the turn-on transient a·τ characterised independently. We report this bias as unexplained. Continuous coverage removes the aliasing variance; it does not remove this bias."
