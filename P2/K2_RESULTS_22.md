# K2_RESULTS_22 — Pilot K2 trên INA3221 (Jetson Orin Nano) · 21-12-2026

PREREG `prereg/PREREG_K2_22.md` (tag `prereg-k2-v1`, `prereg-k2-v1-params`). Phân tích bằng `code/k2/k2_analyze.py` đã tag, không sửa. Số: `P2/numbers_k2.json`; từng run: `P2/k2_runs.csv`; hình đăng ký: `P2/fig_k2_sdK.png`.

## Kết cục (nguyên văn)
**K2 ĐẠT.** T1 đạt; T2 đạt **đúng ngưỡng** (7/8).

- **T1** (đường log, cận dưới 95 % phải ≥ 10 ở cả hai D):
  - D = 0,25: R = 112,5 [87,1; 150,2], dự đoán 112.
  - D = 0,50: R = 67,8 [46,7; 94,9], dự đoán 254. R thấp vì mẫu số là ô trượt.
- **T2:** 7/8 ô trong khoảng.
- 120/120 run hợp lệ, 0 loại, 30 run/ô. Luật bù không kích hoạt, nên không chạy lượt bù.

| Ô | SD_V (%) | σ_floor (%) | SD_pred (%) | SD_obs (%) | Tỉ số | Khoảng | |
|---|---|---|---|---|---|---|---|
| log, khoá, 0,25 | 30,643 | 0,240 | 30,644 | 34,248 | 1,118 | [0,830; 1,152] | trong |
| log, khoá, 0,50 | 30,799 | 0,121 | 30,799 | 27,669 | 0,898 | [0,833; 1,146] | trong |
| log, không khoá, 0,25 | 0,128 | 0,241 | 0,272 | 0,304 | 1,117 | [0,695; 1,550] | trong |
| **log, không khoá, 0,50** | 0,001 | 0,121 | 0,121 | 0,408 | **3,368** | [0,654; 1,648] | **ngoài** |
| CVRF, khoá, 0,25 | 0,147 | 0,147 | 0,208 | 0,169 | 0,815 | [0,740; 1,412] | trong |
| CVRF, khoá, 0,50 | 0,058 | 0,074 | 0,094 | 0,102 | 1,085 | [0,719; 1,476] | trong |
| CVRF, không khoá, 0,25 | 0,056 | 0,147 | 0,158 | 0,137 | 0,872 | [0,677; 1,596] | trong |
| CVRF, không khoá, 0,50 | 0,042 | 0,074 | 0,085 | 0,113 | 1,324 | [0,697; 1,550] | trong |

"Khoá / không khoá" tính theo tick của log 1 Hz.

## K2 thử cái gì, không thử cái gì
1. **Hàm truyền:** K2 thử công thức với hàm truyền **đo được** của INA3221 (bộ lọc mũ, τ = 0,445 s; RMS 4,3 mA so với hộp 26,0 mA). K2 không thử dạng sinc(qκ) và không thêm bằng chứng về κ.
2. **σ_floor** được ước lượng từ phần dư so với công thức trên 15 run riêng ở CHAR. Đây không phải số đo nhiễu độc lập.
3. **6/8 ô có σ_floor ≥ SD_V.** Ở các ô này, khớp về độ lớn chủ yếu là khớp với sàn. Chỉ 2 ô khoá trên đường log thử độ lớn của số hạng aliasing.
4. Log 1 Hz được tái tạo bằng phần mềm trên cùng đồng hồ với tải, nên khoá là do dựng. Trôi đồng hồ giữa logger rời và tải chưa được thử.
5. Chuẩn là chính cảm biến đọc đủ nhịp, không phải thiết bị ngoài.

## Phụ đã đăng ký (mô tả)
- **SD_obs / Model 1** trên log: khoá 1,46 và 2,02; không khoá 0,013 và 0,030. Trên CVRF: 0,009–0,013.
- **Tương quan α_obs với α_luật tại thời điểm thật:**
  - log khoá: 0,998 và 0,998;
  - log không khoá: 0,10 và **−0,64**;
  - CVRF: 0,09–0,55.
- **Trung bình α:**
  - log khoá D = 0,50 cho +12,7 %; công thức tại đúng pha của các run cho +13,1 %, nên đây là do mẫu pha rút được;
  - CVRF không khoá D = 0,25 cho −0,079 % (z = −3,2), chưa giải thích.
- Phần dư của hai ô log khoá là 2,3 % và 1,7 %, lớn hơn σ_floor nhiều. Sàn đo ở hình học không khoá không chuyển sang ô khoá, nhưng ở đây V áp đảo nên T2 không bị ảnh hưởng.

## Ô trượt — chẩn đoán hậu nghiệm (HN, không đổi kết cục)
`code/k2/hn_k2_posthoc.py` → `P2/k2/hn_k2_posthoc.json`.
- P/T = 0,8, nên hài q = 5 cộng hưởng (qP/T = 4). Công thức cho V ≈ 0 chỉ vì w/T = 0,4 làm sinc(qw/T) = sinc(2) = 0 với xung chữ nhật lý tưởng.
- Quy tắc tính K bỏ hài này (|H|² dưới 10 % của hài 1), nên trả về K = 15. Ô mang nhãn "không khoá" thật ra là một **khoá 4:5 bị che**.
- Hài q = 5 theo pha đo được giải thích 73 % phương sai của α (p = 3·10⁻⁸). Bảy hài còn lại ≤ 16 %.
- SD tính từ biên độ Fourier của dạng sóng thô, không khớp gì với α, là 0,35 % (đo 0,41 %).
- Phần dư sau khi khớp là 0,22 %, vẫn trên σ_floor 0,12 %, nên giải thích **chưa đủ**.
- **Lỗi thiết kế:** bước chọn P tối thiểu hoá SD của xung lý tưởng, nên rơi đúng vào điểm triệt tiêu.
