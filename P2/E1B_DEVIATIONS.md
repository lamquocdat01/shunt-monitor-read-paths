# E1B_DEVIATIONS — lệch sau khi băm `prereg-e1b-mini-v1` (P2D)

| # | Lúc | Lệch | Ảnh hưởng |
|---|---|---|---|
| D-1 | 06-12 ~10:50, **trước khi job chạm rig** | Tag `prereg-e1b-mini-v1` dời từ commit 9590609 sang e896025. Lý do: file `prereg/E1B_MINI_CODE.sha256` ghi theo định dạng `sha256sum` (dấu `*` trước đường dẫn), mà `check_lock` không đọc được. Sửa định dạng (bỏ `*`); **không file nào được băm đổi nội dung** (diff: chỉ ký tự `*`). | Không. Job 10:58 báo "code lock khớp" |
| D-2 | 06-12 11:00–11:15 (Việc 5.3, ngoài phạm vi PREREG) | `code/verify_refs.py`: bỏ gọi export.arxiv.org và UA "Mozilla/5.0" (trái luật 08-11 và 15-11), lấy tiêu đề arXiv qua DataCite; thêm một mục EXPLAINED (khan2018rapl). `code/make_lit_bib.py`: ghép phụ đề Crossref; thêm 10 DOI. Có backup `.bak_20261206_pre_p2d`. | Không liên quan phân tích mini-E1b |
