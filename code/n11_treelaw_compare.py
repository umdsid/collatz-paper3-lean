#!/usr/bin/env python3
"""Compare the successor forest of the long survivors with the 3-adic covering model.

Usage: python3 n11_treelaw_compare.py LIST.csv TREELAW_OUTPUT.txt [N10_REPORT.txt] [HORIZON]

LIST.csv          output of longsurv (header line, then n,sigma_c)
TREELAW_OUTPUT   output of ./treelaw 20 NSAMP NTREES SEED
N10_REPORT       optional; the line 'm = G/(1+G) = ...' is read from it (default 0.51716)
HORIZON          number of orbit steps searched for a successor (default 150)
"""
import csv, math, re, sys
from collections import Counter
import numpy as np

list_path, tl_path = sys.argv[1], sys.argv[2]
m = 0.51716
if len(sys.argv) > 3:
    mt_ = re.search(r"m = G/\(1\+G\) = ([0-9.]+)", open(sys.argv[3]).read())
    if mt_: m = float(mt_.group(1))
H = int(sys.argv[4]) if len(sys.argv) > 4 else 150

rows = [int(r[0]) for r in list(csv.reader(open(list_path)))[1:] if r and r[0].isdigit()]
S = set(rows); N = len(rows)
succ = {}
for n in rows:
    x = n
    for _ in range(H):
        x = 3 * x + 1
        while x % 2 == 0:
            x //= 2
        if x in S:
            succ[n] = x
            break
indeg = Counter(succ.values())
deg = [indeg.get(n, 0) for n in rows]
off = Counter(deg)

def root(n):
    while n in succ:
        n = succ[n]
    return n
size = Counter(root(n) for n in rows)
tsz = Counter(size.values()); T = len(size)

txt = open(tl_path).read()
mo = {int(k): float(v) for k, v in re.findall(r"P\(K=(\d)\) = ([\d.]+)", txt)}
mt = {int(k): float(v) for k, v in re.findall(r"P\(size=(\d+)\) = ([\d.]+)", txt)}
mt[">=11"] = float(re.search(r"P\(size>=11\) = ([\d.]+)", txt).group(1))

def pois(k): return math.exp(-m) * m**k / math.factorial(k)
def borel(n): return math.exp(-m * n) * (m * n) ** (n - 1) / math.factorial(n)
def chi2(obs, exp, tot):
    c = 0.0; d = 0
    for o, e in zip(obs, exp):
        if e * tot < 5: continue
        c += (o - e * tot) ** 2 / (e * tot); d += 1
    return c, d - 1

print("elements N=%d  successors found %d  mean predecessors %.4f  variance %.4f  (m = %.5f)" %
      (N, len(succ), np.mean(deg), np.var(deg), m))
ks = [0, 1, 2, 3]
ob = [off[k] for k in ks]; ob.append(N - sum(ob))
mm = [mo[k] for k in ks]; mm.append(1 - sum(mm))
pp = [pois(k) for k in ks]; pp.append(1 - sum(pp))
print("\n k      observed   covering model   Poisson(m)")
for k, o, a, b in zip(["0", "1", "2", "3", ">=4"], ob, mm, pp):
    print(" %-4s   %.4f     %.4f           %.4f" % (k, o / N, a, b))
c1, d1 = chi2(ob, mm, N); c2, d2 = chi2(ob, pp, N)
print(" chi2: model %.1f (dof %d); Poisson %.1f (dof %d)" % (c1, d1, c2, d2))

szs = list(range(1, 11))
ob = [tsz[s] for s in szs]; ob.append(T - sum(ob))
mm = [mt[s] for s in szs] + [mt[">=11"]]
bb = [borel(s) for s in szs]; bb.append(1 - sum(bb))
print("\ntrees T=%d  mean size %.3f  largest %d" % (T, N / T, max(tsz)))
print(" size   observed   covering model   Borel(m)")
for s, o, a, b in zip([str(i) for i in szs] + [">=11"], ob, mm, bb):
    print(" %-4s   %.4f     %.4f           %.4f" % (s, o / T, a, b))
c1, d1 = chi2(ob, mm, T); c2, d2 = chi2(ob, bb, T)
print(" chi2: model %.1f (dof %d); Borel %.1f (dof %d)" % (c1, d1, c2, d2))
