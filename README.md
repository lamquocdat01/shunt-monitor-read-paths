# Shunt-monitor read paths: data, code and pre-registrations

Raw run logs, analysis code and hashed plans for a study of the aliasing dispersion of the charge indicated by two shunt monitors (INA219 rig; INA3221 on a Jetson Orin Nano) under periodic pulse loads.

## Reproduce the main tables

Python 3.11 with numpy 1.26, scipy 1.16 and matplotlib 3.10 (versions used). About 2.5 minutes, three processes.

```
python code/reproduce_tables.py
```

It re-runs the seven registered analyses from the raw data and compares every value with the committed result files (relative tolerance 1e-6).

| Test | Plan (`prereg/`) | Raw data | Result file | Outcome |
|---|---|---|---|---|
| E1 | `PREREG_E1_22.md` | `P2/e1/` | `P2/numbers_e1.json` | not met |
| mini-E1b | `PREREG_E1B_MINI_22.md` | `P2/e1b/` | `P2/numbers_e1b.json` | not met |
| K0 (retrospective) | `PREREG_K0_22.md` | E1 and mini-E1b runs | `P2/numbers_k0.json` | met |
| K1 | `PREREG_K1_22.md` | `P2/k1/` | `P2/numbers_k1.json` | met, T2 at its threshold |
| K1b | `PREREG_K1B_22.md` | `P3/k1b/` | `P3/k1b/numbers_k1b.json` | not met |
| K2 | `PREREG_K2_22.md` | `P2/k2/` | `P2/numbers_k2.json` | met, T2 at its threshold |
| K2b | `PREREG_K2B_22.md` | `P2/k2b/` | `P2/numbers_k2b.json` | met, T2 at its threshold |

`python code/make_numbers_p3.py .`, then `make_numbers_p3r.py`, `make_numbers_k2.py`, `make_numbers_r2b.py` and `make_numbers_k2b.py` with the same argument, write the numbers and table rows of the manuscript to `submission_package/latex/`.

## About this history

- This is a filtered copy of the working repository. Internal notes and manuscript drafts were removed from every commit, so commit hashes differ from the working copy and some commit messages were shortened. Data, analysis code, plans, author dates and commit dates are unchanged.
- `prereg/*.sha256` lists the hashes of the plans, code and parameter files at registration. A few listed files were changed after registration; see `P2/*_DEVIATIONS.md`. Check a list at its own tag, for example `git checkout prereg-k1-v1.1` and `sha256sum -c prereg/K1_CODE.sha256`. `E1B_MINI_PARAMS.sha256` has CRLF line ends; pass it through `tr -d "\r"` first.
- Plans, logs and code comments are partly in Vietnamese.

## Milestones

The `prereg-*` tags mark the plans. Other milestones named in the supplementary material:

| Milestone | Commit | Time |
|---|---|---|
| `e1-analysis-v1` | `c96969bb75` | 2026-12-04 23:16:57 +0700 |
| `e1-complete` | `03b56bc932` | 2026-12-06 07:55:24 +0700 |
| `p2c-plan-v1` | `a19def6a2d` | 2026-12-06 08:20:57 +0700 |
| `p2c-complete` | `55fe2debe4` | 2026-12-06 09:10:43 +0700 |
| `e1b-mini-complete` | `7569a48a10` | 2026-12-06 17:55:38 +0700 |
| `k0-complete` | `dc1a94bbbd` | 2026-12-06 19:51:15 +0700 |
| `k1-data` | `b4b9ddc358` | 2026-12-07 04:59:21 +0700 |
| `p2e-complete` | `8427a90b7b` | 2026-12-07 05:02:33 +0700 |
| `p3-complete` | `0ba4beda14` | 2026-12-07 18:26:26 +0700 |
| `p3r-complete` | `988ce9831c` | 2026-12-09 23:35:45 +0700 |
| `k2-complete` | `4efdd283e3` | 2026-12-21 14:34:51 +0700 |
| `k2b-complete` | `10650b73b4` | 2026-12-22 06:57:10 +0700 |
