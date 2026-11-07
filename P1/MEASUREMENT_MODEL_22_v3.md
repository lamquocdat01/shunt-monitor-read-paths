# MEASUREMENT_MODEL_22_v3 — Mô hình đo theo JCGM 100 §4 (P1c, 07-11-2026)

**Thay cho** `P1/MEASUREMENT_MODEL_22_v2.md`. v2 giữ nguyên văn, vì S3b-R đã kiểm trên v2. Số mới lấy từ `P1/numbers_p1c.json`.

| S3b-R | Đã sửa ở | Tóm tắt |
|---|---|---|
| R-M2 | §2, §5 | Mọi dự đoán δ_alias và tiêu chí E1 tính bằng Model 2, với đúng n xung và thời điểm cửa sổ của host |
| R-m3 | §4 | Bỏ "≥ 10×"; khoảng phủ theo kiểm hợp lệ JCGM 101:2008 §8 từng ô |
| R-m4 | §2 | E_m dùng dạng 1/(1 + δ_AV) và **chỉ cho ô không khoá**; ô khoá chỉ báo α |
| R-m5 | §2.1, §2.2, §3 | Thủ tục mô phỏng chung δ_AV; bỏ ΔE_sw khỏi E_m, giữ δ_sw trong α |
| S3b-R §5 | §2.1 | "gộp δ_AV đã sửa" (P1B_REPORT) nay có thủ tục ở §2.1 |

**Phạm vi tuyên bố.** Giữ như v2.
- Bài chỉ tuyên bố chắc về **α**, độ lệch tương đối của năng lượng biên so với chỉ thị dừng của chính monitor. Ở đó thang (R_sh, gain, g_T) triệt.
- Phần tuyệt đối chỉ là **chứng nhận linh kiện**. Nó **không phải metrological traceability theo VIM 2.41**.

## 1. Measurand

Giữ như v2 §1. **E_m** là năng lượng điện biên cấp vào **nhánh tải sau VIN−**, gồm cả MOSFET đóng cắt và trở tải, trong một chuỗi xung.

## 2. Phương trình đo

**(E_m, chỉ cho ô không khoá theo `THEORY_22_v3.md` §4.3):**

E_m = V_on·(1 + δV_g) · T_r·(1 + δ_clk) · Σ_{k∈W} [ (V̂sh_k − V̂sh_off + δsh_q,k)·(1 + δI_g) / (R_sh·(1 + g_T)) ] / (1 + δ_AV)

- Định nghĩa δ_AV: Ê_m = E_m·(1 + δ_AV). Dạng chia 1/(1 + δ_AV) là **chính xác**, không phải khai triển bậc một.
- Dạng bậc một (1 − δ_AV) của v2 có sai số tương đối đúng bằng δ_AV², vì (1 − δ)(1 + δ) = 1 − δ².
- **Miền dùng:** chỉ các ô không khoá (K_min ≥ √N/π với tập cộng hưởng v3). Trên lưới v3, SD Model 2 của δ_alias ở các ô đó ≤ 0,0337. Nếu ai vẫn dùng dạng bậc một ở đó, với |δ| ≤ 3·SD thì sai số ≤ 1,02%.
- Ở ô khoá, δ_alias trải tới ±1 (`THEORY_22_v3.md` §6.2), nên E_m không ước lượng được với u có nghĩa: tại δ → −1 phương trình không nghịch đảo được. **Ô khoá chỉ báo α.**
- **ΔE_sw đã bỏ khỏi E_m**, lý do ở §2.2.

**(α, đại lượng bài tuyên bố, Model 2):**

1 + α_I = T_r Σ_{k∈W} (Î_k − Ī_off) / [(Ī_plat − Ī_off)·Σ t_on] = (1 + δ_alias)(1 + δ_sw)(1 + δ_T)(1 + δ_dc)(1 + δ_q)

- Dạng tích là chính xác. Dạng tổng α ≈ Σδ chỉ dùng khi mọi |δ| ≪ 1, tức ở ô không khoá.
- Thang R_sh, g_T, δI_g triệt hẳn trong α, nhưng không triệt trong E_m (S3b-R C.2, `P1/s3br_check/out_C.txt`).
- δ_clk triệt vì T_r và t_on cùng đo bằng systimer.

**(MWIN):** giữ như v2, chỉ là ghi chú phương pháp.

### 2.1 Thủ tục mô phỏng chung δ_AV (R-m5)

δ_alias (kênh dòng) và δ_VI (V lấy mẫu ở cửa sổ bus, lệch thời điểm với cửa sổ shunt) là hai hàm của **cùng** pha. Vì vậy chúng được rút **chung** trong một MC, không cộng phương sai. S3b-R C.3 (`P1/s3br_check/out_C.txt`) cho thấy cộng phương sai làm SD thiếu khi hai số hạng tương quan dương.

**(U) pha đều.** Mỗi lượt rút MCM i:
1. Rút θ_i ~ U[0, T̂_r) và T_r,i = T̂_r·(1 + u_rel·Z), với T_c,i = T_r,i/2.
2. Dựng cửa sổ shunt [θ_i + kT_r,i − …, + T_c,i) và cửa sổ bus ngay sau, như MODE 111, trên đúng train của run: n xung, P̂, ŵ.
3. Tính Î_k = I_off + ΔI·(độ giao shunt)/T_c,i. Tính V̂_k = V_off − R_src·(dòng trung bình trên cửa sổ bus), với R_src từ `--dcdc-check`.
4. Ê_m,i = T̂_r Σ_k V̂_k (Î_k − Ī_off) − ΔE_off. Lấy E_m,i = ∫ V(t)(I(t) − I_off) dt trên cùng train.
5. δ_AV,i = Ê_m,i/E_m,i − 1.

Các đầu vào khác của §3 rút độc lập theo phân bố của chúng, trong cùng lượt i. Khoảng phủ là khoảng đối xứng xác suất 95 % của MCM (§4). Với α_I (chỉ kênh dòng), V không vào, và δ_AV = δ_alias = r_n.

**(F) pha cố định, đã đo φ̂, ρ̂, T̂_c.** δ_AV = e_b(φ̂; ρ̂, T̂_c) + δ_dư:
- e_b là hiệu chính đã biết (`THEORY_22_v2.md` Phụ lục A.3, cộng phần δ_VI tính theo cùng φ̂). Nó được trừ khỏi ước lượng.
- δ_dư được rút như sau: φ ~ N(φ̂, u(φ)), T_r ~ N(T̂_r, u(T_r)), T_c = T_r/2, P ~ N(P̂, u(P)), rồi δ_dư = δ_AV(φ, T_r, P) − e_b(φ̂; ρ̂, T̂_c), tính bằng bước 2–5 ở trên với θ = φ cố định.

P2 chọn (F) hay (U) sau khi đo jitter nhãn CNVR (CP1b §7). Luật chọn ghi vào PREREG.

### 2.2 ΔE_sw: bỏ khỏi E_m, giữ δ_sw trong α (R-m5)

**Mâu thuẫn trong v2.** Shunt nằm ở VIN−/VIN+, nối tiếp với **toàn bộ** nhánh tải sau nó, gồm MOSFET. Dòng qua shunt trong các sườn đóng cắt là dòng thật của nhánh, nên monitor đã đo cả năng lượng tiêu tán trong MOSFET khi chuyển mạch. Trừ thêm ΔE_sw là trừ hai lần.

**Chọn: bỏ ΔE_sw khỏi phương trình E_m** (phương án A).
- Measurand vẫn là năng lượng cấp vào nhánh sau VIN−, như §1. Năng lượng này gồm tổn hao đóng cắt, và chính đó là cái monitor đo.
- Phần phụ thuộc sườn chỉ xuất hiện trong **α**, qua giá trị tham chiếu. Q_ref = (Ī_plat − Ī_off)·Σt_on dùng t_on do firmware đo, còn thời gian dẫn thật lệch t_on một khoảng cỡ thời gian sườn. Vì vậy δ_sw = (t_dẫn − t_on)/t_on, ước lượng +500 ns/w ± 289 ns/w (một phía, JCGM 100 F.2.4.4), nằm trong α và không nằm trong E_m.

**Phương án B, không chọn:** định nghĩa lại measurand là năng lượng của xung chữ nhật lý tưởng theo lệnh. Khi đó ΔE_sw là hiệu chính hợp lệ. Nhưng xung lý tưởng không là đại lượng monitor đo được, và cũng không là đại lượng người dùng quan tâm (năng lượng thật của tải). CP1d câu 3 hỏi anh chọn.

## 3. Bảng đại lượng vào (rig INA219, E1)

Giữ như v2 §3, trừ các dòng sau:

| Ký hiệu | Ước lượng | u (k = 1) | Loại / phân bố | Nguồn | Hệ số nhạy tương đối (E_m; α) | K |
|---|---|---|---|---|---|---|
| **δ_alias (U)** | 0 | **Luật 1** của `THEORY_22_v3.md` §4.3: Model 2 tại thời điểm cửa sổ thực đo. Lùi luật 2, rồi luật 3. **Không dùng luật 0** | B (tính) + A (E1) | `THEORY_22_v3.md` §2.3, §4.3 | −1 (qua 1/(1 + δ_AV)); +1 | **có, ghi K từng run (`beats_v3`)** |
| **δ_alias (F)** | e_b(φ̂; ρ̂, T̂_c) (hiệu chính) | §2.1 (F) | B | `THEORY_22_v2.md` A.3 | −1; +1 | **có** |
| δ_VI | Trong δ_AV, rút chung (§2.1) | MC chung theo pha | B | v1 §4 | trong δ_AV; 0 với α_I | có |
| ~~ΔE_sw~~ | **Bỏ khỏi E_m** (§2.2) | — | — | — | — | — |
| δ_sw | +500 ns/w (một phía) | 289 ns/w, chữ nhật | B → A (khi đo hai bề rộng) | JCGM 100 F.2.4.4 | 0; +1 | — |
| T_c | = T_r/2 (ràng buộc MODE 111) | Theo u(T_r) | A | `THEORY_22_v3.md` §1 | qua δ_alias, ∂SD/∂ln T_c tới ±97 (Model 1) | **có** |

## 4. Bất định tổng hợp và khoảng phủ (R-m3)

- **Cho α:** u²(α) = u²_A(α) + u²(δ_alias | K) + u²(δ_sw) + u²(δ_T) + u²(δ_dc) + u²(δ_q). Phương trình này chỉ dùng ở ô không khoá. Ở ô khoá, toàn bộ phân bố lấy từ MCM theo §2.1.
- **Khoảng phủ.** Mỗi ô làm kiểm hợp lệ JCGM 101:2008 §8.1.3 (đã đối chiếu toàn văn):
  - GUF: y ± U_p, với U_p = k·u_c;
  - MCM: khoảng đối xứng xác suất 95 %;
  - δ theo 7.9.2, với n_dig = 2;
  - GUF hợp lệ khi d_low và d_high đều ≤ δ. Không hợp lệ thì báo khoảng MCM.
- Áp trên 10 dòng §6.2 của THEORY_v3: **GUF hợp lệ 0/10**. Như vậy ở mọi ô khoá và gần khoá, khoảng phủ là khoảng MCM. Ô không khoá kiểm ở P2 với số đo thật.
- Ngưỡng "δ_alias ≥ 10× các số hạng khác" của v2 **bỏ**. Ngưỡng đó không có nguồn trong JCGM. JCGM 101 5.7.2 Note 4 chỉ nói GUF *có thể* không áp dụng được khi một đầu vào không Gauss chiếm ưu thế, và để §8 quyết định.
- **Cho E_m (phụ, chỉ ô không khoá):** giữ như v2 §4, bỏ số hạng ΔE_sw.

## 5. Bảng ngân sách mẫu cho một ô E1

| Số hạng | u | K của run | Ghi chú |
|---|---|---|---|
| Type A của α | E1 | E1 | 30 run |
| δ_alias | Model 2, luật 1 (`predicted_var_m2_from_starts`) | E1 (`beats_v3`) | So với Type A theo `P1/E1_PLAN_v3.md` §1 |
| δ_sw | 289 ns/w | — | Thay bằng số đo hai bề rộng |
| δ_T | E1 | — | DS18B20 |
| δ_dc | E1 | — | `--dcdc-check` |
| δ_q | q/√12 hoặc theo dither | — | |
| Khoảng phủ 95 % | Kiểm §8 rồi GUF hoặc MCM | — | Không dùng k = 2 khi §8 không đạt |
