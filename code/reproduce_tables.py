"""Re-run the seven registered analyses from the raw data of a clean clone and compare with the committed numbers.
Usage: python code/reproduce_tables.py      (overwrites the derived files in the clone; `git diff` shows any change)
Exit code 0 when every numeric value agrees within REL and every string (outcome) is identical; run times and paths are skipped."""
import json, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; REL = 1e-6
ENV = dict(os.environ, PYTHONUTF8='1', MPLBACKEND='Agg', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
J = {  # test: (command, committed result)
 'E1': (['code/analyze_e1.py'], 'P2/numbers_e1.json'),
 'mini-E1b': (['code/analyze_e1b.py'], 'P2/numbers_e1b.json'),
 'K0': (['code/analyze_k0.py'], 'P2/numbers_k0.json'),
 'K1': (['code/analyze_k1.py'], 'P2/numbers_k1.json'),
 'K1b': (['code/analyze_k1b.py'], 'P3/k1b/numbers_k1b.json'),
 'K2': (['code/k2/k2_analyze.py', 'P2/k2/grid_data', 'P2/k2/char_k2.json', 'P2/k2/power_k2.json', 'P2'], 'P2/numbers_k2.json'),
 'K2b': (['code/k2b/k2b_analyze.py', 'P2/k2b/grid_data', 'P2/k2/char_k2.json', 'P2/k2b/power_k2b.json', 'P2'], 'P2/numbers_k2b.json')}

def diff(a, b, p=''):
    if isinstance(a, dict) and isinstance(b, dict):
        return [x for k in sorted(set(a) | set(b), key=str) for x in (diff(a[k], b[k], p + '/' + str(k)) if k in a and k in b else [(p + '/' + str(k), 'key', k in a, k in b)])]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [x for i, (u, v) in enumerate(zip(a, b)) for x in diff(u, v, '%s[%d]' % (p, i))]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        same = (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=REL, abs_tol=1e-9)
        return [] if same else [(p, 'value', a, b)]
    return [] if a == b else [(p, 'value', a, b)]

SKIP = ('runtime', 'elapsed', 'time', 'date', 'path', 'generated', 'created')
def run(k):
    cmd, f = J[k]; ref = json.loads((ROOT / f).read_text(encoding='utf-8')); t = time.time()
    r = subprocess.run([sys.executable, *cmd], cwd=ROOT, env=ENV, capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode: return k, None, time.time() - t, r.stderr[-1500:]
    d = [x for x in diff(ref, json.loads((ROOT / f).read_text(encoding='utf-8'))) if not any(s in x[0].lower().rsplit('/', 1)[-1] for s in SKIP)]
    return k, d, time.time() - t, ''

if __name__ == '__main__':
    bad = 0
    with ThreadPoolExecutor(3) as ex:
        for k, d, s, err in ex.map(run, J):
            ok = d == []; bad += not ok
            print('%-9s %-9s %5.0f s  %s' % (k, 'IDENTICAL' if ok else 'ERROR' if d is None else 'DIFFERS', s, err or (d[:5] if d else '')), flush=True)
    sys.exit(1 if bad else 0)
