# P2C_DEVIATIONS — lệch so với `P2/P2C_PLAN_22.md` (sha256 ea54c1a8…, tag `p2c-plan-v1`)

| # | Mục kế hoạch | Lệch | Lý do | Ảnh hưởng |
|---|---|---|---|---|
| P2C-1 | R0a: tái lập α trong 2e-5 ở ≥ 99 % run | Đạt 91,5 % ≤ 2e-5; 100 % ≤ 1e-4; lệch lớn nhất 8,1e-5 (ở ô D05) | I_off của pha tắt không được lưu chính xác: chỉ có `P_off_W` làm tròn 1 µW, còn V_off lấy từ mã bus trước t0. Sai số này khuếch đại theo 1/D | Theo kế hoạch, mọi phân tích dùng `alpha_I_m3` đã lưu. 8e-5 ≪ nền 1,3–3,2e-3 |
| P2C-2 | R0b, H4-b2: khoảng 95 % bootstrap | Khoảng bootstrap suy biến về đúng một điểm lưới | Độ chính xác thật hẹp hơn bước lưới (L 20 µs, κ 0,0025, a 0,005) | Báo khoảng là "< 1 bước lưới" |
| P2C-3 | H4 (b1): hồi quy mean α | Thêm bản dùng mean e = mean(α − α_det) | mean α của ô SD lớn có SE tới 0,15 vì nhiễu pha; e bỏ được phần pha tất định | Chỉ báo kèm; quyết định bác/giữ H4 vẫn theo (b2) như kế hoạch |
| P2C-4 | Mô hình gộp: a_eff "ở (b1) hoặc (b2)" | Chọn (b2) (khớp cấp cửa sổ trên ô đối chứng) làm a_eff chính; (b1) chỉ để so độ nhạy | Kế hoạch chưa nói rõ dùng bản nào. Chọn trước khi tính mô hình gộp, vì (b2) không dùng α | — |
| P2C-5 | H1 (iii): Allan plateau 10 s | Chỉ có khoảng 21 mẫu plateau cuối mỗi run trong MDUMP, mã chỉ nhận 1–2 giá trị; không tính Allan | Bị giới hạn bởi dữ liệu và phân giải 1 LSB | Chỉ báo trung bình/SD của tỉ số đuôi plateau so với Ī_plat |
| P2C-6 | H3: u(w) | u(w) = 1 µs (δ_sw Type B, CP2a), V_w ≈ (∂SD/∂w·u)² + 2·SD·\|∂SD/∂w·u\| (tuyến tính hoá, cận trên) | Kế hoạch không ghi dạng | Cận trên |
| P2C-7 | H1 (iii) đuôi plateau | Thống kê tính lần đầu (`numbers_p2c.json` H1.plat_tail: mean ≈ −1 %) bị lẫn cửa sổ vắt qua lúc tắt plateau (mã 95…1281). Bản sửa chỉ lấy mã ≥ 0,98 × trung vị (`explore.json` E_e): mean −3e-4…+2e-4, SD 2–5e-4 | Lỗi kỹ thuật của mặt nạ | Dùng bản sửa |
| P2C-8 | — (ngoài kế hoạch) | E-a: đường phần dư cấp cửa sổ ở cả sườn lên và sườn xuống, κ = 0,5 | Đường sườn lên ở κ̂ = 0,4975 có dạng "lên rồi xuống", không giống vọt dòng thuần, nên nghi κ̂ lệch | Chỉ để chẩn đoán |
| P2C-9 | — (ngoài kế hoạch) | E-b: khớp đồng thời (L, κ, a, τ) cấp cửa sổ trên ô đối chứng (1/3 số run, cả ba tập: toàn bộ, A, B) | R0b khớp κ khi bỏ qua dạng xung nên κ̂ lệch: các ô zero mong manh bác κ̂ = 0,4975 (SD dự đoán gấp 3–5 lần quan sát) | Cho κ = 0,5, a = 0,08, τ = 4,5 ms |
| P2C-10 | — (ngoài kế hoạch) | E-c: ràng κ từ SD của ba ô zero mong manh | Như trên | κ ∈ [0,49925; 0,50075] |
| P2C-11 | Mô hình gộp | Mô hình gộp theo luật kế hoạch (giữ H1, H2, H3 vì không bị bác; bỏ H4 vì hệ số dốc 1,51 có khoảng 95 % [1,36; 1,66] không chứa 1) dự đoán quá cao ở ô zero mong manh (do κ̂). Thêm **M_alt** = Model 2 với dạng xung E-b + H1 (SD(J) gộp), κ = 0,5, kèm kiểm chéo hai nửa | M_alt dựng **sau khi** thấy mô hình gộp theo kế hoạch thất bại: hậu nghiệm hai lần | Báo cả hai. M_alt chỉ là giả thuyết cho E1b, không phải kết quả xác nhận |
