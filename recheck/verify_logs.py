"""Check that every group of main.txt and special.txt has an ok line, using strict parsing. Run in the folder with logs/."""
import re, sys
P = re.compile(r'(\d+) ok ax (-?\d+) n (\d+) D (\d+) level (-?\d+) open((?: \d+)*) left (\d+) detour (\d+) solved_max (\d+) unsolved (\d+) [\d.]+s direct [\d.]+s')
def items(f):
    r = {}
    for l in open(f):
        i, a, n = l.split()[:3]
        assert i not in r, ('repeated id', f, i)
        r[i] = (a, n)
    return r
M, S = items('main.txt'), items('special.txt')
assert not set(M) & set(S)
W = {**M, **S}; rerun = items('rerun.txt'); seen = {}; bad = []; per = {}
for f in ['part0', 'part1', 'part2', 'part3', 'tail3', 'special', 'rerun0', 'rerun1', 'rerun2']:
    ids = set()
    for l in open(f'logs/{f}.log'):
        m = P.fullmatch(l.strip())
        if not m: bad.append((f, l)); continue
        i, a, n, D, lev, _, left, det, mx, un = m.groups()
        lim = 19 if a == '-1' else 15
        # full bitmap at some level within the limit, or every leftover solved within the limit
        good = W.get(i) == (a, n) and un == '0' and int(mx) <= lim and int(lev) <= lim and (int(lev) > 0 or int(left) > 0) and int(det) <= int(left)
        if not good or i in ids: bad.append((f, l))
        ids.add(i); seen.setdefault(i, []).append(f)
    per[f] = len(ids)
print(per); print('bad lines', len(bad), bad[:5])
print('groups', len(W), 'passed', len(set(seen) & set(W)), 'missing', len(set(W) - set(seen)))
print('rerun list', len(rerun), 'passed again', sum(any(f.startswith('rerun') for f in seen.get(i, [])) for i in rerun))
sys.exit(bool(bad or set(W) - set(seen)))
