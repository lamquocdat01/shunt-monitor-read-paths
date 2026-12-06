# ANALYSIS_DEVIATIONS — E1 (so với `analyze_e1.py` tag `e1-analysis-v1`)

## DEV-1 (06-12-2026, sau khi có dữ liệu) — chỉ phần khám phá (a), không đụng tiêu chí chính
**Lý do.** `jump_metrics` lấy I_off = trung vị các mẫu MDUMP trước t0 − 0,2 s. MDUMP thật bắt đầu khoảng 3,2 s trước train, tức là còn trong **plateau**: mẫu trước t0 = I_on (ví dụ `main_x3.000_D25`: trung vị 125,9 mA). Hậu quả: O ≈ −100 % và cờ "bước nhảy" bật ở gần như mọi run. Dữ liệu mô phỏng lúc thử không có plateau trong MDUMP nên không bắt được lỗi này.
**Sửa.** I_off = P_off_W / V_bus,plat của chính run đó (đúng nhánh dự phòng đã có trong code đã gắn tag; ANALYSIS_NOTE (a) không chỉ định nguồn I_off).
**Ảnh hưởng.** Trước khi sửa: hầu hết run có cờ. Sau khi sửa: 0 run có cờ. §5.1–§5.4, §6, §8 và kết cục E1 **không đổi** (10/39 ô trượt; slope [0,902; 1,114]).
**Diff:**
```diff
--- code/analyze_e1.bak_e1-analysis-v1.py	2026-12-06 07:53:42.038281000 +0700
+++ code/analyze_e1.py	2026-12-06 07:53:42.091604900 +0700
@@ -72,8 +72,8 @@
     s, e = e1_host.shunt_windows(t, T_SH_US, T_BUS_US)
     n = int(f(row["n_pulse"])); P = f(row["P_us"]); w = (t1 - t0 - (n - 1) * P) if n > 0 else float("nan")
     ip = f(row["I_plat_A"]) * 1e3
-    pre = (e < t0 - 0.2e6)
-    i_off = float(np.median(i[pre])) if pre.sum() >= 3 else f(row["P_off_W"]) / max(f(row["Vbus_plat_V"]), 1e-9) * 1e3
+    # DEV-1 (ANALYSIS_DEVIATIONS.md): MDUMP bắt đầu trong plateau, mẫu trước t0 là I_on, không phải I_off.
+    i_off = f(row["P_off_W"]) / max(f(row["Vbus_plat_V"]), 1e-9) * 1e3
     inside, gapw = [], []
     for k in range(len(s)):
         if s[k] < t0 or e[k] > t1:
```
