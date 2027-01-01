#!/usr/bin/env python3
"""
Follow-up to n8_boundary.py: where does the small deficit of the mid-path height of integer survivors come from?
  T1  deficit of H_c by bit length of n
  T2  profile of E[H_j] (integers minus ensemble) along the path, and the part that falls beyond the window
  T3  exact test of the entrance law: counts of the integers in the cylinders of the first d valuations against the
      prediction 2^{-K_d} V_d(K_d) / Z_r0 of the exact dynamic programme (no Monte Carlo noise in the prediction)
"""
import sys, math, argparse, csv, importlib.util
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("n8", str(here / "n8_boundary.py"))
n8 = importlib.util.module_from_spec(spec); spec.loader.exec_module(n8)
g, h, KAPPA, SIG = n8.g, n8.h, n8.KAPPA, n8.SIG

def backward_V(r):
    km = [int(math.floor(j * KAPPA)) for j in range(r + 1)]
    V = [None] * (r + 1)
    V[r] = np.ones(km[r] + 2); V[r][km[r] + 1:] = 0
    for j in range(r, 0, -1):
        prev = np.zeros(km[j - 1] + 3)
        Vj = V[j]; T = np.zeros(len(Vj) + 1)
        for K in range(len(Vj) - 2, -1, -1):
            T[K] = 0.5 * (Vj[K + 1] + T[K + 1])
        Vn = np.zeros(km[j - 1] + 2)
        for K in range(0, km[j - 1] + 1):
            Vn[K] = T[K] if K < len(T) else 0.0
        V[j - 1] = Vn
    return V

def exact_mean_H(r):
    km = [int(math.floor(j * KAPPA)) for j in range(r + 1)]
    V = backward_V(r)
    P = np.zeros(km[r] + 3); P[0] = 1.0
    res = {}
    for j in range(1, r + 1):
        S = np.zeros_like(P)
        for K in range(1, km[j] + 1):
            S[K] = 0.5 * (P[K - 1] + S[K - 1])
        P = S
        Vj = np.zeros_like(P); Vj[:len(V[j])] = V[j][:len(P)]
        wgt = P * Vj
        Ks = np.arange(len(P))
        res[j] = float(((j * g - h * Ks) * wgt).sum() / wgt.sum())
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--list', required=True); ap.add_argument('--r0', type=int, default=150)
    ap.add_argument('--nmc', type=int, default=4000000); ap.add_argument('--seed', type=int, default=2)
    ap.add_argument('--logm', type=int, default=34)
    ap.add_argument('--out', default=None)
    a = ap.parse_args(); r = a.r0
    rng = np.random.default_rng(a.seed)
    LOGM = a.logm
    ns = []
    with open(a.list) as fh:
        for row in csv.reader(fh):
            if row and row[0].strip().isdigit(): ns.append(int(row[0]))
    SIGS = []
    with open(a.list) as fh:
        for row in csv.reader(fh):
            if row and row[0].strip().isdigit(): SIGS.append(int(row[1]))
    ns = np.array(ns, dtype=object); N = len(ns)
    A_i, _, _ = n8.words_from_ints(ns, r)
    A_e, W_e, Zh, zse = n8.is_sample(r, a.nmc, rng)
    Hi = np.arange(1, r + 1)[None, :] * g - h * np.cumsum(A_i.astype(np.int32), axis=1)
    He = np.arange(1, r + 1)[None, :] * g - h * np.cumsum(A_e.astype(np.int32), axis=1)
    bits = np.array([int(n).bit_length() for n in ns])
    L = []
    def out(s=""): print(s, flush=True); L.append(s)
    out("== diagnosis of the mid-path deficit: %d integers, horizon %d ==" % (N, r))
    out("")
    out("-- T1: deficit of H_c by bit length of n (integers minus ensemble, in units of sigma sqrt(c)) --")
    for c in [r // 3, (2 * r) // 3]:
        me, se_e = n8.wstats(He[:, c - 1] / (SIG * math.sqrt(c)), W_e)
        row = []
        for lo, hi in [(0, 31), (32, 33), (34, 34), (35, 35)]:
            sel = (bits >= lo) & (bits <= hi)
            if sel.sum() < 50: continue
            mi, si = n8.wstats(Hi[sel, c - 1] / (SIG * math.sqrt(c)))
            row.append("bits %d-%d (N=%d): %+.4f +- %.4f" % (lo, hi, sel.sum(), mi - me, math.hypot(si, se_e)))
        out("   c=%d: " % c + " | ".join(row))
    out("")
    out("-- T2: E[H_j] integers minus ensemble along the path (nats) --")
    EX = exact_mean_H(r)
    out("   j      int-ens(MC)   int-ens(exact)   se(int)    z(exact)")
    for j in [5, 10, 15, 20, 22, 25, 30, 40, 50, 60, 75, 100, 125, 150]:
        if j > r: continue
        mi, si = n8.wstats(Hi[:, j - 1]); me, se = n8.wstats(He[:, j - 1], W_e)
        out("   %3d   %+9.4f     %+9.4f       %.4f    %+5.2f" % (j, mi - me, mi - EX[j], si, (mi - EX[j]) / si))
    out("   (the window is j <= 22: for j beyond it the valuations of an integer are fixed by the high zero bits of n)")
    out("")
    out("-- T3: occupation of the cylinders of the first d valuations (expected counts from the exact recursion) --")
    V = backward_V(r)
    Zr = n8.z_exact(r)[r]
    Aint = A_i.astype(np.int64)
    for d in [4, 6, 8, 10, 12, 14]:
        exp = {}
        kmax = [int(math.floor(j * KAPPA)) for j in range(d + 1)]
        thr = 5.0 / N
        stack = [((), 0)]
        while stack:
            w, K = stack.pop()
            j = len(w)
            if j == d:
                p = 2.0 ** (-K) * V[d][K] / Zr
                exp[w] = p; continue
            for aa in range(1, kmax[j + 1] - K + 1):
                K2 = K + aa
                if 2.0 ** (-K2) * V[j + 1][K2] / Zr < thr * 0.05 and j + 1 < d:
                    continue
                stack.append((w + (aa,), K2))
        obs = {}
        for row in Aint[:, :d]:
            t = tuple(int(x) for x in row); obs[t] = obs.get(t, 0) + 1
        tot_p = sum(exp.values())
        chi = 0.0; ncls = 0; pool_o = 0; pool_e = 0.0
        for w, p in exp.items():
            E = N * p; O = obs.get(w, 0)
            if E >= 5: chi += (O - E) ** 2 / E; ncls += 1
            else: pool_o += O; pool_e += E
        miss = N - sum(obs.get(w, 0) for w in exp) - 0
        pool_o += max(miss, 0); pool_e += N * max(1 - tot_p, 0)
        if pool_e >= 5: chi += (pool_o - pool_e) ** 2 / pool_e; ncls += 1
        out("   d=%2d: classes %4d (expected >= 5, plus pooled rest)   chi2 = %8.1f   dof = %4d   chi2/dof = %.3f" % (d, ncls, chi, ncls - 1, chi / max(ncls - 1, 1)))
    out("")
    out("-- T4: orbit families. Integers whose orbits share a point during the first 150 steps are one family --")
    R4 = 150
    idx4 = [i for i in range(N) if SIGS[i] > R4]
    ns4 = [int(ns[i]) for i in idx4]; sg4 = np.array([SIGS[i] for i in idx4])
    par = list(range(len(ns4)))
    def find(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    owner = {}
    for i, n in enumerate(ns4):
        x = n
        for j in range(R4 + 1):
            if x in owner:
                u, v = find(i), find(owner[x])
                if u != v: par[u] = v
            else: owner[x] = i
            x = 3 * x + 1; t = (x & -x).bit_length() - 1; x >>= t
    lab = np.array([find(i) for i in range(len(ns4))])
    uq, inv, cnt = np.unique(lab, return_inverse=True, return_counts=True)
    out("   integers with sigma_c > %d: %d, orbit families: %d, mean family size %.2f, largest %d" % (R4, len(ns4), len(uq), len(ns4) / len(uq), cnt.max()))
    Zx = n8.z_exact(400)
    out("   threshold r   integers   families   expected 2^34 Z_r   ratio(integers)   mean family size")
    for rr in [150, 200, 250, 275, 300, 325]:
        m = sg4 > rr
        if m.sum() == 0: continue
        nf = len(set(lab[m].tolist()))
        lam = (2.0 ** (LOGM)) * Zx[rr]
        out("   %6d        %6d     %6d    %14.2f         %7.3f          %6.2f" % (rr, m.sum(), nf, lam, m.sum() / lam, m.sum() / nf))
    out("   (the Poisson yardstick of Table 4 treats the integers as independent; families are the independent units)")
    out("")
    out("-- T5: mid-path deficit of the integers against the exact ensemble mean, with cluster-robust errors (families as clusters) --")
    A4, _, _ = n8.words_from_ints(np.array(ns4, dtype=object), R4)
    H4 = np.arange(1, R4 + 1)[None, :] * g - h * np.cumsum(A4.astype(np.int32), axis=1)
    EX4 = exact_mean_H(R4)
    out("   j    deficit(nats)   se(iid)   z(iid)   se(robust)   z(robust)")
    for j in [30, 40, 50, 75, 100, 150]:
        x = H4[:, j - 1] - EX4[j]; mm = x.mean(); si = x.std(ddof=1) / math.sqrt(len(x))
        ss = np.bincount(inv, weights=(x - mm)); sr = math.sqrt((ss ** 2).sum()) / len(x)
        out("   %3d    %+8.4f      %.4f   %+6.2f     %.4f    %+6.2f" % (j, mm, si, mm / si, sr, mm / sr))
    if a.out: Path(a.out).write_text("\n".join(L) + "\n"); print("written", a.out)

if __name__ == '__main__':
    main()
