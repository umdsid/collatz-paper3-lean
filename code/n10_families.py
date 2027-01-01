#!/usr/bin/env python3
"""
Orbit families of the long integer survivors.
  G      = sum_{s>=1} 3^{-s} |Omega_s|   (|Omega_s| = number of valuation words of length s with H_j >= 0 for j <= s)
  m      = G/(1+G)                       (mean number of immediate predecessors; exact consequence of the suffix factorisation)
Observed on the list (all odd n < 2^(logM+1) with sigma_c > r0):
  ancestor pairs   (n', x) with x = T^s(n') in the list, s >= 1, x > n'          -> compare with G
  forest           each element points to its first later orbit point lying in the list
  roots/N          compare with 1-m;   mean tree size compare with 1/(1-m)
  offspring law    number of immediate predecessors per element
  tree sizes       against the Borel law with parameter m
Usage: python3 n10_families.py LIST.csv [out.txt]
"""
import sys, math, csv
from math import exp, lgamma, log
import numpy as np
g = math.log(3.0); h = math.log(2.0); kappa = g / h
LINES = []
def out(s=""): print(s, flush=True); LINES.append(s)

def omega_profile(S):
    Pt = np.zeros(int(S * kappa) + 4); Pt[0] = 1.0
    prof = {}; G = 0.0
    for s in range(1, S + 1):
        km = int(math.floor(s * kappa))
        Sg = np.zeros_like(Pt)
        for K in range(1, km + 1):
            Sg[K] = Sg[K - 1] + Pt[K - 1]
        Sg = Sg / 3.0; Sg[km + 1:] = 0
        Pt = Sg; prof[s] = float(Pt.sum()); G += prof[s]
    return G, prof

def parity_split(S=400):
    P = np.zeros(int(S * kappa) + 6); P[0] = 1.0
    Go = Ge = 0.0
    for s in range(1, S + 1):
        km = int(math.floor(s * kappa))
        So = np.zeros_like(P); Se = np.zeros_like(P)
        for K in range(1, km + 1):
            So[K] = P[K - 1] + (So[K - 2] if K >= 2 else 0.0)
            Se[K] = (P[K - 2] if K >= 2 else 0.0) + (Se[K - 2] if K >= 2 else 0.0)
        So /= 3.0; Se /= 3.0; So[km + 1:] = 0; Se[km + 1:] = 0
        P = So + Se; Go += So.sum(); Ge += Se.sum()
    return Go, Ge

def main():
    path = sys.argv[1]
    ns = []
    with open(path) as fh:
        for row in csv.reader(fh):
            if row and row[0].strip().isdigit(): ns.append(int(row[0]))
    L = set(ns); N = len(ns)
    G, prof = omega_profile(400)
    m = G / (1 + G)
    out("== orbit families of %d long survivors ==" % N)
    out("G = sum_s 3^-s |Omega_s| = %.5f ;  m = G/(1+G) = %.5f ;  1-m = %.5f ;  1/(1-m) = %.4f" % (G, m, 1 - m, 1 / (1 - m)))
    succ = {}; byS = {}; pairs = 0
    for n in ns:
        x = n; first = True
        for s in range(1, 401):
            x = 3 * x + 1; t = (x & -x).bit_length() - 1; x >>= t
            if x > n and x in L:
                pairs += 1; byS[s] = byS.get(s, 0) + 1
                if first: succ[n] = x; first = False
    out("")
    out("ancestor pairs per element: observed %.4f ; predicted G = %.4f ; relative difference %+.2f%%" % (pairs / N, G, 100 * (pairs / N - G) / G))
    out("depth s : observed  predicted")
    for s in [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30]:
        out("  %3d    %.4f    %.4f" % (s, byS.get(s, 0) / N, prof[s]))
    nroots = N - len(succ)
    out("")
    out("elements with a successor in the list: %d ; roots: %d ; roots/N observed %.4f, predicted 1-m = %.4f" % (len(succ), nroots, nroots / N, 1 - m))
    off = {}
    for n, x in succ.items(): off[x] = off.get(x, 0) + 1
    cnt = np.zeros(12, int)
    for n in ns: cnt[min(off.get(n, 0), 11)] += 1
    mean = sum(k * cnt[k] for k in range(12)) / N
    var = sum(k * k * cnt[k] for k in range(12)) / N - mean ** 2
    out("")
    out("immediate predecessors per element: mean %.4f (m = %.4f), variance %.4f (Poisson would give %.4f)" % (mean, m, var, mean))
    out("   k   observed   Poisson(m)")
    for k in range(6): out("  %2d   %.4f     %.4f" % (k, cnt[k] / N, exp(-m + k * log(m) - lgamma(k + 1))))
    Go, Ge = parity_split()
    out("")
    out("predecessors by the class of x modulo 3 (x = 0: none; x = 2: last valuation odd; x = 1: last valuation even)")
    out("  class   share of list   mean observed   mean predicted")
    for c, pred in [(0, 0.0), (1, 3 * Ge / (1 + G)), (2, 3 * Go / (1 + G))]:
        xs = [x for x in ns if x % 3 == c]
        out("    %d       %.4f         %.4f          %.4f" % (c, len(xs) / N, float(np.mean([off.get(x, 0) for x in xs])), pred))
    def root(n):
        while n in succ: n = succ[n]
        return n
    sz = {}
    for n in ns:
        r = root(n); sz[r] = sz.get(r, 0) + 1
    sizes = np.array(list(sz.values()))
    out("")
    out("trees: %d, mean size %.3f (predicted %.3f), largest %d" % (len(sizes), sizes.mean(), 1 / (1 - m), sizes.max()))
    out("   size   observed   Borel(m)")
    for k in [1, 2, 3, 4, 5, 6, 8, 10]:
        out("  %4d    %.4f     %.4f" % (k, (sizes == k).mean(), exp(-m * k + (k - 1) * log(m * k) - lgamma(k + 1))))
    out("  >=11    %.4f" % (sizes >= 11).mean())
    if len(sys.argv) > 2:
        open(sys.argv[2], "w").write("\n".join(LINES) + "\n"); print("written", sys.argv[2])
main()
