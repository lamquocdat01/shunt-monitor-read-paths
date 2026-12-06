# K1_RUN_LOG — 06/07-12-2026 (ghi lúc 04:59 trước khi tắt máy)
- Job Task Scheduler `Topic22_K1`, 06-12 20:41:34 → 07-12 03:44:44 (7 h 03 phút). Kết thúc: **K1 XONG**, cấu hình **ĐÃ VỀ 0x3FFF** (INACFG đọc lại 0x3FFF; CONFIG cfg=0x3FFF, ina_ok=1).
- T_r 900 s: 0x3FEF 83 313,614 µs (thiếu 144 nhãn); 0x3FFF 133 288,519 µs (thiếu 14); 0x387F 66 730,118 µs (thiếu 288). κ đo 0,20008 / 0,5 / 0,998713.
- Công suất sau khi đo T_r: P(đạt|luật) 0,973; H_indep 0; H_flat 0 ⇒ POWER OK; tag `prereg-k1-v1-params` 21:26:58.
- Khối: 0x3FEF xong 23:33; 0x3FFF 01:37; 0x387F 03:44. Số dòng run: 270 (bù 0); dòng lỗi/lỗi mềm trong events.log: 0.
- **Chưa phân tích.** Ghi chú để kiểm khi phân tích: số nhãn thiếu ở pha T_r (144/288) cao hơn thử khô (0); xem ảnh hưởng tới κ̂.
- Kế tiếp (khi anh mở máy, gõ "K1 xong"): chạy `code/analyze_k1.py` (đã băm), K1_RESULTS_22.md, P2E_REPORT_22.md (CP2e).
