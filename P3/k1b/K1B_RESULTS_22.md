# K1B_RESULTS_22 — kết cục K1b (09-12-2026)

Plan: `prereg/PREREG_K1B_22.md`, tag `prereg-k1b-v1` (commit cade1a5). Analysis: `code/analyze_k1b.py` as tagged, unchanged. Session 20261209T202211, grid finished 23:17, itrace 23:26. Rig returned to 0x3FFF and read back (`CONFIG cfg=0x3FFF ina_ok=1`).

## Outcome (verbatim from the tagged code)

**K1b KHÔNG ĐẠT**: T1 ĐẠT (ΔBIC 12 412, R²_w 0.976); **T2 KHÔNG ĐẠT (q₀ = 0.437 ms, 95 % CI [0.417; 0.464], plan band [0.45; 0.70])**; T3 ĐẠT (c = +0.073 %, CI [+0.02; +0.13] %, limit 0.3 %).

The interpretation sentence fixed in the PREREG for "KHÔNG ĐẠT" applies: the mean deviation at κ≈1 stays **unexplained**, and §6.2 uses the `\Konebpassfalse` branch.

## Cells (0x387F, 15 valid runs each, 122 runs in total, 2 excluded)

| Cell | w (ms) | gap (ms) | mean α | SE | α·w (µs) | fit residual / SE |
|---|---|---|---|---|---|---|
| W08 | 8 | 37.7 | 0.05256 | 0.00055 | 420 | −5.0 |
| W13 | 13 | 61.3 | 0.03152 | 0.00043 | 410 | −6.5 |
| W22 | 22 | 103.7 | 0.02412 | 0.00024 | 531 | +14.9 |
| W36 | 36 | 169.7 | 0.01388 | 0.00037 | 500 | +2.7 |
| W60 | 60 | 282.9 | 0.00772 | 0.00008 | 463 | −3.7 |
| G13S | 13 | 40 | 0.04084 | 0.00077 | 531 | +8.5 |
| G13L | 13 | 300 | 0.03357 | 0.00020 | 436 | −3.7 |
| R387FU | 20.02 | 503.8 | 0.03101 | 0.00034 | 621 | +25.1 |

Exclusions: W13 runs 5 and 9 (TimeoutError on MDUMP, job stopped safely and was restarted with the same command). Both were made up under the hashed rule (≤ 3 per cell). χ² of the width fit is 311 on 3 d.o.f., so the 1/w line does not fit within the run-to-run SE, even though R²_w = 0.976.

## Secondary comparisons (stated in the PREREG)

- **S1, gap at w = 13 ms**: short gap minus long gap = +0.00727 ± 0.00080, z = 9.1. The mean depends on the gap, which is not in the q₀/w model.
- **S2, repeat of K1 cell 387F_U**: 0.03101 vs 0.02968 in K1, Δ = +0.00133, z = 3.9. The fit predicts 0.0225 for this cell, and the cell lies 25 SE above it.
- **S4, direct I(t) in 0x3805**: probe 499 labels/s, 72 trains (36 at w = 13 ms, 36 at w = 60 ms). **The tagged summary gave NaN.** The plateau files contain no on-state sample (I > 60 mA: 0/2048), because the 2048-label ring had been overwritten before MDUMP. Labels also come in ring order (not monotonic).

## HN (post hoc, not part of the outcome)

- `code/hn_k1b_itrace.py` uses the same S4 algorithm, with labels sorted by time and the plateau taken as the median of samples > 60 mA inside the trains. It gives q_total = −0.26 ms (w = 13) and −0.17 ms (w = 60), with no empty bins. **The current itself shows no positive excess of the size of q₀.** This is sensitive to the plateau choice: in-pulse 125.0 mA at w = 13 vs 122 mA in the grid runs. Description only. Figure: `fig_k1b_itrace_hn.png`.
- `code/hn_k1b_q0.py` (criterion written before running: |m − q₀/w| ≤ 2 SE; a cell is informative if 2 SE < q₀/w). With q₀ = 0.437 ms, 32 of 45 E1/K1 cells agree. Among the 25 informative cells, 14 agree.

## What this means for the paper

- The mean deviation at κ≈1 (+0.77 to +5.3 % here) is real and reproducible at the 0.1-point level, but a fixed charge per pulse does not describe it. It depends on gap or duty (S1, S2), and a direct record of I(t) does not show a matching excess current (HN).
- A converter-side cause (INA219 averaging/conversion at the edges) is more consistent with S4-HN than a load-side cause, but this was not tested. No claim is made.

Files: `numbers_k1b.json`, `fig_k1b_alpha_invw.png`, `fig_k1b_itrace.png` (empty, NaN), `fig_k1b_itrace_hn.png`, `hn_k1b_itrace.json`, `hn_k1b_q0.json`, `events.log`, `grid/runs.csv`, `itrace/`.
