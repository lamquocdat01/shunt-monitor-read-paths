# K2B_RESULTS_22 — 22-12-2026
**Kết cục (nguyên văn từ `k2b_analyze.py`, tag `prereg-k2b-v1`): ĐẠT** — T1 True, T2 9/10 True (đúng ngưỡng), T3 True.

- **Đăng ký:** tag `prereg-k2b-v1` (c565cd1, trước CHAR), `prereg-k2b-v1-params` (fd616ff, sau CHAR, trước run lưới đầu). Script và tham số khớp băm lúc phân tích.
- **Lưới:** 300/300 run từ 16:43 đến 22:47 ngày 21-12. Không run nào lỗi, vướng SSH, vướng bảo trì hay bị loại, nên không cần đo bù. Nhiệt độ cao nhất 63,8 °C.
- **Dữ liệu:** `P2/k2b/grid_data/` (1 287 file, 73 MB, `sha_all.txt` khớp).
  - `logger.csv` được kéo lại sau khi dừng logger, vì bản kéo đầu đang được ghi dở.
  - Phân tích lại cho `numbers_k2b.json` giống hệt từng byte.
- **Logger:** chu kỳ 1,0010 s. 99,96 % giá trị log trùng bản ghi tốc độ cao; lệch lớn nhất 8 mA.

| Phép thử | Tiêu chí | Đo được | |
|---|---|---|---|
| T1 | cận dưới 95 % ≥ 10 cho L1/U1, L2/U2, L3/U3 | 40,3 [30,5; 51,7]; 30,8 [24,1; 39,4]; 19,0 [14,5; 25,4] (công thức 44,6; 30,2; 18,0) | đạt |
| T2 | ≥ 9/10 ô trong dải | 9/10; M4 ngoài dải: 1,21 so với [0,83; 1,14] | đạt, **đúng ngưỡng** |
| T3 | r ≥ 0,95, độ dốc ∈ [0,9; 1,1] ở mỗi ô khoá | r ≥ 0,999; độ dốc 1,065 / 0,993 / 1,033 | đạt |

**Ngoài tiêu chí, báo nguyên trạng (HN, hậu nghiệm)**
1. SD đo > công thức ở 9/10 ô (trung vị tỉ số 1,05; ô khoá 1,06–1,09).
2. Phần dư từng run ở ô khoá 1,1–3,8 % điện tích, gấp 7–17 lần sàn độc lập.
3. τ: đo lại 0,430 s, giá trị đóng băng 0,445 s; không fit lại.

Bảng từng ô: `P2/numbers_k2b.json`, `P2/k2b_runs.csv`. Hình: `P2/k2b/fig8_k2b.png`. Nhật ký lệch: `P2/K2B_DEVIATIONS.md`.
**Orin:** đã dừng logger, không còn unit `k2b*`, 15W, nvfancontrol chạy, không container, nhiệt độ 59 °C; giữ `~/topic22_k2b` đến khi bài được nhận.
