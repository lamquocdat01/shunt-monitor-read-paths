# E1B_DEVIATIONS — lệch sau khi băm `prereg-e1b-mini-v1` (P2D)

| # | Lúc | Lệch | Ảnh hưởng |
|---|---|---|---|
| D-1 | 06-12 ~10:50, **trước khi job chạm rig** | Tag `prereg-e1b-mini-v1` dời từ commit 9590609 sang e896025. Lý do: file `prereg/E1B_MINI_CODE.sha256` ghi theo định dạng `sha256sum` (dấu `*` trước đường dẫn), mà `check_lock` không đọc được. Sửa định dạng (bỏ `*`); **không file nào được băm đổi nội dung** (diff: chỉ ký tự `*`). | Không. Job 10:58 báo "code lock khớp" |
| D-2 | 06-12 11:00–11:15 (Việc 5.3, ngoài phạm vi PREREG) | `code/verify_refs.py`: bỏ gọi export.arxiv.org và UA "Mozilla/5.0" (trái luật 08-11 và 15-11), lấy tiêu đề arXiv qua DataCite; thêm một mục EXPLAINED (khan2018rapl). `code/make_lit_bib.py`: ghép phụ đề Crossref; thêm 10 DOI. Có backup `.bak_20261206_pre_p2d`. | Không liên quan phân tích mini-E1b |
| D-3 | 06-12 17:50, sau khi job xong, trước khi chạy phân tích | File `prereg/E1B_MINI_PARAMS.sha256` do job ghi có dòng kết thúc CRLF, nên `sha256sum -c` không đọc được trực tiếp. Đã kiểm lại bằng `tr -d '\r' < … \| sha256sum -c`: 6/6 file khớp. Không sửa file băm. | Không. Nội dung tham số khớp băm |
| D-4 | 06-12 ~18:00, sau kết cục | Thêm `code/e1b/posthoc_describe.py` → `P2/e1b/posthoc_e1b.json`. Script mô tả **hậu nghiệm**, ngoài PREREG: phân bố α, run có I_plat lệch, độ nhạy T1 khi bỏ r04–r05 của ô P = 4,5. Không chạm `analyze_e1b.py` và không đổi kết cục. | Chỉ dùng trong `E1B_RESULTS_22.md` §6, có nhãn HN |
