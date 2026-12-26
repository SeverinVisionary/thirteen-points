#!/usr/bin/env python3
"""Reads the last non-empty lists of the runs of check_lists and names every pattern that is left.
usage: last_patterns.py RUNS_DIR certificates/patterns_12.jsonl.xz [quick]      (quick: without the run for 13 kinds)
A pattern of n points is accepted as the regular n-gon if one n-cycle of the points keeps every colour (Lemma 5 of the paper).
The other patterns must be, up to the names of points and colours, one of those written out below, or have a certificate.
Python standard library only."""
import sys, json, lzma, itertools
MOST = {1: 4, 2: 5, 3: 6, 4: 7, 5: 8, 6: 8, 7: 9, 8: 10, 9: 10, 11: 11, 13: 12}        # most points for at most t kinds
def load(line):
    a, b = line.split('|'); a = [int(z) for z in a.split()]; n = a[0]; it = iter(a[1:]); c = [[-1]*n for _ in range(n)]
    for j in range(1, n):
        for i in range(j): c[i][j] = c[j][i] = next(it)
    return n, c, {tuple(map(int, t.split('.'))) for t in b.split()}
def kinds(p):
    n, c, F = p; T = {tuple(sorted((c[i][j], c[i][k], c[j][k]))) for i, j, k in itertools.combinations(range(n), 3)}
    return len(T-F), len(T)
def cycle(p):
    """an n-cycle that keeps all colours, as a list of images, or None"""
    n, c, F = p; m = []
    def go():
        if len(m) == n:
            x, k = m[0], 1
            while x: x = m[x]; k += 1
            return k == n
        for v in range(n):
            if v not in m and all(c[v][m[j]] == c[len(m)][j] for j in range(len(m))):
                m.append(v)
                if go(): return True
                m.pop()
        return False
    return m if go() else None
def same(p, q):
    """equal up to the names of the points and of the colours"""
    n, c, F = p; N, d, G = q
    if n != N or len(F) != len(G): return False
    m, to, back = [], {}, {}
    def go():
        i = len(m)
        if i == n: return {tuple(sorted(to[x] for x in t)) for t in F} == G
        for v in range(n):
            if v in m: continue
            new = []; ok = True
            for j in range(i):
                x, y = c[i][j], d[v][m[j]]
                if x not in to and y not in back: to[x] = y; back[y] = x; new.append((x, y))
                elif to.get(x) != y: ok = False; break
            if ok:
                m.append(v)
                if go(): return True
                m.pop()
            for x, y in new: del to[x], back[y]
        return False
    return go()
def pattern(n, colour, flat=()): return n, [[colour(min(i, j), max(i, j)) if i != j else -1 for j in range(n)] for i in range(n)], set(flat)
ring = lambda k: lambda i, j: min(j-i, k-j+i)-1
with_centre = lambda k, r: lambda i, j: r if j == k else ring(k)(i, j)
NAMED = {  # colours: sides and diagonals of the ring in order of length, then the radius
    'rectangle': pattern(4, lambda i, j: {(0, 1): 0, (2, 3): 0, (1, 2): 1, (0, 3): 1}.get((i, j), 2)),
    'square with its centre': pattern(5, with_centre(4, 2), [(1, 2, 2)]),
    'regular hexagon with its centre': pattern(7, with_centre(6, 0), [(0, 0, 2)]),               # radius = side
    'two equal squares, impossible by Lemma 10': load('8 0 0 1 1 0 0 2 3 3 4 4 3 3 2 1 3 2 4 3 0 0 3 4 2 3 0 0 1 |'),
}
def two_squares(p):
    """the points 0, 1, 3, 2 and 6, 4, 7, 5 are a1..a4 and b1..b4 of Lemma 10"""
    c = p[1]; a, b = (0, 1, 3, 2), (6, 4, 7, 5); e = lambda *z: len({c[i][j] for i, j in z}) == 1
    return (e(*((s[i], s[(i+1) % 4]) for s in (a, b) for i in range(4))) and e(*((s[i], s[i+2]) for s in (a, b) for i in (0, 1)))
            and all(e((a[i], b[k]), (a[i], b[k+2])) for i in range(4) for k in (i % 2,)))
if __name__ == '__main__':
    assert two_squares(NAMED['two equal squares, impossible by Lemma 10'])
    D, C12 = sys.argv[1:3]; quick = sys.argv[3:] == ['quick']; dead = [load(json.loads(l)[0]) for l in lzma.open(C12, 'rt')]; used = set(); good = True
    for t, m in MOST.items():
        if quick and t == 13: continue
        log = open(f'{D}/N{t}/log').read(); end = f'COMPLETE: every set of {m+1} points, not all on one line, has more than {t} kinds' in log
        names = []
        for l in open(f'{D}/N{t}/list_n{m}.txt'):
            p = load(l); x = [i for i, q in enumerate(dead) if same(p, q)]
            if cycle(p) and not p[2]: s = f'regular {m}-gon'
            elif x: s = f'impossible by certificate {x[0]+1} of patterns_12'; used.add(x[0])
            else: s = next((k for k, q in NAMED.items() if same(p, q)), 'UNKNOWN')
            names.append(f'{s} [{kinds(p)[0]} kinds, {kinds(p)[1]} with flat ones]')
        ok = end and not any('UNKNOWN' in s for s in names) and sum(s.startswith('regular %d-gon [' % m) for s in names) == 1; good &= ok
        print(f'at most {t} kinds: at most {m} points; left with {m} points: ' + '; '.join(sorted(names, reverse=True)) + ('' if ok else '   NOT OK'))
    good &= len(dead) == 3 and (quick or len(used) == 3)
    print('ALL NAMED' if good else 'NOT OK'); sys.exit(not good)
