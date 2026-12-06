# E1B_RESULTS_22 — mini-E1b, kết quả theo PREREG · 06-12-2026

- **Căn cứ:** `prereg/PREREG_E1B_MINI_22.md` (tag `prereg-e1b-mini-v1`), tham số khoá `prereg-e1b-mini-v1-params` lúc 12:11, trước run lưới đầu (12:12:33).
- **Phân tích:** `code/analyze_e1b.py --out P2/e1b --grid P2/E1B_MINI_GRID.csv --seed 23`, chạy lúc 17:51.
  - Trước khi chạy đã kiểm lại 18 file code bằng `sha256sum -c`: tất cả khớp.
  - 6 file tham số cũng khớp. File `.sha256` ghi CRLF; xem D-3.
- **Số liệu:** `P2/numbers_e1b.json`.
- **Hình:** `P2/fig_e1b_sd.png`, `P2/fig_e1b_x2_PTr.png`.

## Kết cục (nguyên văn): **KHÔNG ĐẠT**

- **T1 trượt.**
- **T2 đạt**, ở đúng ngưỡng: 2 ô trượt, k = 2.

Luật PREREG §6: ĐẠT ⇔ T1 đạt **và** T2 đạt.

## 1. CHAR — tham số so với P2C (đo đặc trưng định trước, 30 run, 11:28–12:09)

| | mini-E1b CHAR (khoá) | CI95 bootstrap | ô kiểm chéo `char_x1.3_inc` | P2C (hậu nghiệm) |
|---|---|---|---|---|
| a | **0,1225** | [0,1075; 0,135] | 0,095 | 0,08 |
| τ | **2,75 ms** | [2,24; 3,50] ms | 4,0 ms | 4,5 ms |
| κ̂ | 0,50025 | [0,5000; 0,5005] | 0,50025 | 0,5 |
| L | 753 µs | [743; 763] | 753 | 743 |
| u_norm | **0,00211** (df 19) | — | — | 0,00084 |

- **CHAR HỢP LỆ, đạt cả 6 tiêu chí.**
  - a·τ của hai ô CHAR lệch −43, trong ngưỡng 2u = 86.
  - Sai lệch rms so với mô hình xung chữ nhật: ô 4.4 giảm từ 0,222 xuống 0,160 mA; ô 1.3 giảm từ 0,332 xuống 0,100 mA.
- **So với P2C:**
  - a cao hơn và τ ngắn hơn, nhưng tích a·τ (diện tích vọt) gần nhau: 337 µs so với 360 µs.
  - u_norm lớn gấp 2,5 lần P2C. Vì vậy công suất của phép thử giảm trước khi chạy lưới (bảng dưới; số khoá trong `P2/e1b/mini_bands.json`):

| | Nháp trước CHAR (PREREG §5) | Khoá sau CHAR |
|---|---|---|
| R dự đoán (dạng xung) | 3,11 | **1,51** |
| Khoảng T1 | [2,05; 4,88] | [1,04; 2,34] |
| P(ĐẠT \| dạng xung) | 0,935 | **0,66** |
| P(ĐẠT \| nền hằng số) | 0 | 0 |
| P(ĐẠT \| chữ nhật) | 0 | 0 |
| k | 2 | 2 (P(trượt nhầm), toàn lưới 0,019) |

## 2. T1 — tỉ số SD(P = 4T_r) / SD(P = 4,5T_r) ở x = 2

| Đại lượng | Giá trị |
|---|---|
| R quan sát | **0,968** |
| CI95 bootstrap (2000 lần) | [0,600; 3,276] |
| Khoảng MC | [1,037; 2,340] |
| Dự đoán: dạng xung / nền hằng số / chữ nhật | 1,51 / 1,00 / 0,87 |
| R trong khoảng? | **Không** |
| CI loại trừ 1? | **Không** |
| **T1** | **TRƯỢT** |

## 3. T2 — 8 ô × 30 run (mọi ô đủ 30 run hợp lệ, 0 run loại)

| Ô | P/T_r | SD_obs | SD_pred | SD_obs/SD_pred | Khoảng | T2 | SD_obs/SD_const | SD_obs/SD_rect |
|---|---|---|---|---|---|---|---|---|
| b_main_x2.000_D25 | 4 | 0,00415 | 0,00323 | 1,284 | [0,722; 1,294] | ĐẠT | 3,36 | 44,6 |
| b_x2.000_D22_P4.5 | 4,5 | 0,00429 | 0,00212 | 2,027 | [0,619; 1,392] | **TRƯỢT** | 3,47 | 40,2 |
| b_x2.000_D19_P5.25 | 5,25 | 0,00155 | 0,00212 | 0,730 | [0,624; 1,421] | ĐẠT | 1,25 | 12,2 |
| b_main_x2.000_D10 | 10 | 0,00298 | 0,00321 | 0,930 | [0,735; 1,280] | ĐẠT | 2,37 | 11,6 |
| b_main_x1.000_D10 (đối chứng) | 4,93 | 0,01471 | 0,01355 | 1,085 | [0,829; 1,153] | ĐẠT | 1,04 | 1,04 |
| b_kband_x1.00_D25_K0.50 (đối chứng) | 2,00 | 0,3498 | 0,3347 | 1,045 | [0,864; 1,113] | ĐẠT | 0,98 | 0,98 |
| b_null_x0.35_D05 | 3,5 | 0,00095 | 0,00227 | 0,419 | [0,728; 1,581] | **TRƯỢT** | 0,71 | 1,75 |
| b_null_x0.70_D10_pair_n127 | 3,5 | 0,00604 | 0,00616 | 0,982 | [0,823; 1,181] | ĐẠT | 1,03 | 1,05 |

**T2: 2 ô trượt ≤ k = 2 ⇒ ĐẠT.**

## 4. Hai ô null (CP2c2: không miễn)
- **null_x0.70_D10_pair_n127: ĐẠT** (0,98). Ở E1/P2C ô này chưa giải thích được.
  - Ở đây SD_pred gần như toàn là V_M2,h. Dạng xung, nền hằng số và chữ nhật cho tỉ số gần như nhau (1,03; 1,05), nên ô này không phân biệt được ba mô hình.
- **null_x0.35_D05: TRƯỢT về phía dưới** (0,42).
  - SD_obs = 0,00095 nhỏ hơn chính u_norm = 0,00211, đại lượng chiếm phần lớn SD_pred.
  - Trung bình α ở ô này là 0,0209, lớn. Thiên lệch không phải tiêu chí của mini-E1b, nên chỉ ghi lại.

## 5. Run loại
- Lưới: **0** (240/240 hợp lệ theo PREREG E1 §10, qua `e1_campaign.classify_cell`); 0 run bù.
- CHAR: 0 loại.

## 6. Quan sát HẬU NGHIỆM (ngoài PREREG; không đổi kết cục)
Nguồn: `code/e1b/posthoc_describe.py` → `P2/e1b/posthoc_e1b.json`.

1. **Ô P = 4,5T_r có hai run lệch liền nhau**, giữa các run chạy từ 13:36 đến 13:40:
   - r04: α = −0,0113;
   - r05: α = +0,0193.

   Có một lần sụt dòng plateau cùng lúc:
   - r05 có I_plat = 0,1195 A (z = −13,5 theo MAD toàn lưới);
   - r06 và r07 còn thấp (z −4,5 và −3,0).

   Ảnh hưởng lên ô này:
   - SD theo MAD của ô là 0,00125, so với SD thường 0,00429;
   - bỏ r04 và r05 thì SD còn 0,00149, và R = 2,78.

   R = 2,78 **vẫn nằm ngoài** khoảng T1 [1,04; 2,34]. Vậy ngay cả cách loại chọn sau khi thấy dữ liệu cũng không làm T1 đạt.

   Luật loại §10 không bắt được kiểu sự kiện này. Breadboard từng hở 4 lần ngày 04-12.
2. **Lỗi thấy được nằm ở u_norm.**
   - Có 3 ô x = 2 hoặc x < 2 với SD_obs **nhỏ hơn** u_norm của CHAR: P = 5,25 (0,00155), null_x0.35 (0,00095), và P = 4,5 sau khi bỏ hai run (0,00149).
   - Gợi ý: u_norm đo trên cửa sổ trong xung dài 293 ms (ô CHAR x = 4,4) không chuyển được sang ô lưới. Giới hạn #9 (`P3/LIMITATIONS_22.md`) đã nêu điều này cho x < 2. Kết quả này cho thấy nó đúng cả ở x = 2.
3. **Hai ô P/T_r nguyên đều ĐẠT:** P = 4 (1,28, sát cận trên) và P = 10 (0,93).
   - SD_obs ở đó lớn gấp 2,4–3,4 lần nền hằng số và gấp 12–45 lần dự đoán xung chữ nhật.
   - Cường độ của số hạng dạng xung ở P/T_r nguyên vì thế phù hợp với dự đoán.
   - Phép tương phản đăng ký trước (T1) thì không xác nhận được.
4. Nhịp T_r theo từng run dao động trong 133265–133289 µs, đúng cỡ u(T_r) = 10,9 µs dùng trong MC.

## 7. Hình
- `P2/fig_e1b_sd.png`: SD_obs theo SD_pred (8 ô, log–log, đỏ = trượt). Nhãn hai ô P = 4 và P = 4,5 chồng nhau, do script khoá vẽ; không sửa.
- `P2/fig_e1b_x2_PTr.png`: SD theo P/T_r ở x = 2, kèm ba đường: dạng xung CHAR + u_norm, nền hằng số P2C, xung chữ nhật E1.
