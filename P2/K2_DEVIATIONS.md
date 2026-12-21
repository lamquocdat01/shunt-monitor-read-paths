# K2_DEVIATIONS — 21-12-2026
Không có thay đổi logic, tiêu chí, tham số hay khoảng sau tag `prereg-k2-v1` và `prereg-k2-v1-params`. 13/13 file khớp băm khi phân tích; 5 file trên Orin khớp băm.

| # | Việc | Ảnh hưởng |
|---|---|---|
| 1 | Lưới chạy 3,42 giờ, ước tính 2,77 giờ. Job tự hoãn 4 lần (11–12 phút/lần, tổng 47 phút) quanh timer bảo trì, đúng PREREG §8 | Không loại run |
| 2 | Không có lượt bù (0 run bị loại) | Không |
| 3 | Thêm `code/k2/hn_k2_posthoc.py` sau kết cục: phần A là các số phụ đã đăng ký, phần B là chẩn đoán HN | Không đổi kết cục; trong bài ghi "post hoc" |
| 4 | Hình trong bài (`fig6_k2.pdf`) vẽ theo ô thay cho hình SD theo K của script đã tag. Lý do: K bỏ sót khoá 4:5, nên trục K gây hiểu sai ở ô trượt. Hình đăng ký vẫn lưu ở `P2/fig_k2_sdK.png` | Chỉ trình bày |
