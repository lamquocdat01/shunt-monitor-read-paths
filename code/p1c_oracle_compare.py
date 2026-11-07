#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""p1c_oracle_compare.py -- Topic 22 / P1c. Compare the re-runs of the two oracles (made in P1/p1c_oracle_rerun/, a copy;
the oracle folders P1/s3b_check/ and P1/s3br_check/ are not touched) with their original outputs, and run the R-M2
acceptance test of PROMPT_22_P1C Viec 2 against the S3b-R Model-2 Monte Carlo (check_A6_model2_mc.py, unchanged).

Number-token comparison: every number in each output line, in order; lines with 'runtime' are skipped.
A6 acceptance: v3 sd_pred_M2 within 2 % of the oracle MC at every cell S3b-R checked. The oracle used n = floor(60 s / P)
and the v2 P (not rounded to the host's integer-us gap); the host runs n = round(60 s / P). Both comparisons are reported:
  (i)  same n and P as the oracle  -> tests the v3 computation;
  (ii) v3 grid value (host n, host P) -> the literal acceptance test.
Deterministic. Usage: python code/p1c_oracle_compare.py --seed 22     Writes P1/p1c_oracle_compare.json
"""
import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
P1 = ROOT / 'P1'
RR = P1 / 'p1c_oracle_rerun'
NUM = re.compile(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?')
TC, TR = 68.10, 136.20


def tokens(path):
    """Number tokens, skipping runtime lines and Python warning lines (they carry the script path)."""
    txt = Path(path).read_bytes().decode('utf-8', errors='replace')
    out = []
    for ln in txt.splitlines():
        if 'runtime' in ln or 'Warning' in ln or ln.strip().startswith('worst = max'):
            continue
        out.append(NUM.findall(ln))
    return [t for ln in out for t in ln]


def close(x, y):
    if x == y:
        return True
    try:
        a, b = float(x), float(y)
    except ValueError:
        return False
    return abs(a - b) <= 1e-12 + 1e-9 * abs(b)


def cmp(a, b):
    ta, tb = tokens(a), tokens(b)
    same = ta == tb
    nclose = sum(1 for x, y in zip(ta, tb) if not close(x, y)) + abs(len(ta) - len(tb))
    ndiff = sum(1 for x, y in zip(ta, tb) if x != y) + abs(len(ta) - len(tb))
    return dict(a=str(Path(a).relative_to(ROOT)), b=str(Path(b).relative_to(ROOT)), n_tokens=len(ta), identical=same, n_diff=ndiff,
                identical_to_roundoff=bool(nclose == 0), n_diff_beyond_roundoff=nclose)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    a = ap.parse_args()
    res = dict(seed=a.seed, s3b=[], s3b_vs_p1b_rerun=[], s3br=[],
               note='s3b originals were produced on the S3b machine; differences there are floating-point round-off (<= 1e-12 abs). '
                    's3b_vs_p1b_rerun compares with the P1b re-run on this machine.')
    for s, o in [('check_lemma1_cor', 'out_lemma1'), ('check_t1abc', 'out_t1abc'), ('check_rest', 'out_rest'), ('check_m2', 'out_m2')]:
        res['s3b'].append(cmp(RR / ('rerun_s3b_%s.txt' % s), P1 / 's3b_check' / ('%s.txt' % o)))
        res['s3b_vs_p1b_rerun'].append(cmp(RR / ('rerun_s3b_%s.txt' % s), P1 / 's3b_rerun' / ('rerun_%s.txt' % s)))
    for o in ['out_A_unlock.txt', 'out_A6_model2.txt', 'out_B.txt', 'out_C.txt', 'out_A_summary.json']:
        res['s3br'].append(cmp(RR / 's3br_check' / o, P1 / 's3br_check' / o))
    # A6 acceptance
    v2 = {r['point_id']: r for r in csv.DictReader(open(P1 / 'E1_GRID_v2.csv', encoding='utf-8'))}
    v3 = {r['point_id']: r for r in csv.DictReader(open(P1 / 'E1_GRID_v3.csv', encoding='utf-8'))}
    rows = []
    for ln in (RR / 's3br_check' / 'out_A6_model2.txt').read_text(encoding='utf-8').splitlines():
        m = re.match(r'\s+(\S+)\s+(\d+)\s+(\S+)\s+(\S+)\s+\[([^\]]+)\]', ln)
        if not m or m.group(1) not in v2:
            continue
        cell, n_or = m.group(1), int(m.group(2))
        mc = [float(x) for x in m.group(5).split()]
        mc_mean = sum(mc) / len(mc)
        w, P = float(v2[cell]['w_ms']), float(v2[cell]['P_ms'])
        same = math.sqrt(max(tm.rvn(w, P, n_or, TC, TR), 0.0))
        g = v3[cell]
        sd3 = float(g['sd_pred_M2'])
        rel_same = (same / mc_mean - 1) if mc_mean > 1e-5 else float('nan')
        rel_v3 = (sd3 / mc_mean - 1) if mc_mean > 1e-5 else float('nan')
        rows.append(dict(cell=cell, n_oracle=n_or, n_host=int(g['n_pulses']), P_oracle=P, P_host=float(g['P_ms']), mc_oracle=mc_mean, v3_at_oracle_nP=same,
                         rel_same=rel_same, v3_grid=sd3, rel_v3_grid=rel_v3, ok_same=bool(abs(rel_same) <= 0.02), ok_v3_grid=bool(abs(rel_v3) <= 0.02)))
    res['a6'] = dict(rows=rows, all_ok_same=all(r['ok_same'] for r in rows), all_ok_v3_grid=all(r['ok_v3_grid'] for r in rows),
                     n_ok_v3_grid=sum(r['ok_v3_grid'] for r in rows), n=len(rows), max_rel_same=max(abs(r['rel_same']) for r in rows))
    res['all_reruns_identical'] = all(x['identical'] for x in res['s3b'] + res['s3br'])
    res['all_reruns_roundoff'] = all(x['identical_to_roundoff'] for x in res['s3b'] + res['s3br'])
    (P1 / 'p1c_oracle_compare.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
    for x in res['s3b'] + res['s3b_vs_p1b_rerun'] + res['s3br']:
        print('%-55s vs %-40s identical=%s roundoff=%s tokens=%d diff=%d beyond=%d' % (x['a'], x['b'], x['identical'], x['identical_to_roundoff'], x['n_tokens'],
                                                                                    x['n_diff'], x['n_diff_beyond_roundoff']))
    for r in rows:
        print('%-24s n %d->%d  oracle MC %.6f  v3@oracle %.6f (%+.2f%%)  v3 grid %.6f (%+.2f%%)' % (
            r['cell'], r['n_oracle'], r['n_host'], r['mc_oracle'], r['v3_at_oracle_nP'], 100 * r['rel_same'], r['v3_grid'], 100 * r['rel_v3_grid']))
    print(json.dumps({k: v for k, v in res['a6'].items() if k != 'rows'}))


if __name__ == '__main__':
    main()
