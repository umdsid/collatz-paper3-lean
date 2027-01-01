#!/usr/bin/env python3
"""
Boundary experiment: do the long integer survivors of the sieve behave like samples of the
critical-state ensemble, and what do they look like at the boundary (2-adic digits, ternary digits,
local time of the wall)?

Inputs
  --list   CSV written by longsurv (columns n,sigma_c; all odd n < 2^(logM+1) with sigma_c > r0)
  --r0     horizon (the words are the first r0 valuations; survival means H_j >= 0 for j <= r0)
Baseline
  Importance sampling of the ensemble conditioned on survival to r0: valuations are drawn from the
  zero-drift (tilted) geometric law Q with mean kappa; a path that stays in Omega_r0 gets weight
  w = (kappa-1)^r0 (kappa/(2(kappa-1)))^K  = rho^r0 exp(-theta_* H_r0),  so that  E_Q[w 1_surv] = Z_r0.
  The estimate of Z_r0 is compared with the exact dynamic programme (self test).
Quantities (all are functions of the word of valuations)
  hn_c    H_c/(sigma sqrt c) at c = r0/6, r0/3, 2r0/3.  Survival to r0 has probability ~ r0^(-3/2) rho^r0, the signature of a Brownian EXCURSION:
          the conditioned path leaves the wall, rises like Bessel-3 and returns to O(1) heights at the horizon.  Continuum prediction
          E[hn_c] = 1.5958 sqrt(1 - c/r0)   (Maxwell mean times the excursion factor), up to O(1/sqrt r0) lattice corrections.
  Hend    H_r0 itself (not normalised): the exit height, of order 1/theta_* and independent of r0
  L       local time of the wall, L = sum_{i<r0} exp(-H_i) = 3 C_r/3^r   (translation term of the affine block)
  minH10  closest approach to the wall after step 10
  fper    best fraction of matches a_{i+p}=a_i over periods p <= 30 (compare with the ensemble value, not with 1/3: survivors have many valuations equal to 1)
  lead1   number of leading valuations equal to 1 (n = ...1 1 1 in binary)
  runs, pop, run1, run0   structure of the lowest B bits of the cylinder residue -C_r 3^{-r} mod 2^B
  x mod 81 the terminal ternary digits of T^r0(n); they depend only on the last four valuations
Outputs a report to stdout and to --out.
"""
import sys, math, argparse, csv, time
from pathlib import Path
import numpy as np
from fractions import Fraction

g = math.log(3.0); h = math.log(2.0); KAPPA = g / h
SIG = math.sqrt(g * (g - h))
LOGW_R = math.log(KAPPA - 1.0)
LOGW_K = math.log(KAPPA / (2.0 * (KAPPA - 1.0)))
RHO = math.exp(LOGW_R + KAPPA * LOGW_K)
BBITS = 20

LINES = []
def out(s=""):
    print(s, flush=True); LINES.append(s)

def z_exact(R):
    P = np.zeros(int(math.floor(R * KAPPA)) + 3); P[0] = 1.0
    res = [1.0]
    for j in range(1, R + 1):
        km = int(math.floor(j * KAPPA))
        S = np.zeros_like(P)
        for K in range(1, km + 1):
            S[K] = 0.5 * (P[K - 1] + S[K - 1])
        P = S
        res.append(float(P.sum()))
    return res

def is_sample(r, nmc, rng, chunk=40000):
    jk = np.floor(np.arange(1, r + 1) * KAPPA).astype(np.int32)
    blocksA, blocksW = [], []
    wsum = 0.0; w2sum = 0.0; done = 0
    while done < nmc:
        m = min(chunk, nmc - done)
        a = rng.geometric(1.0 / KAPPA, size=(m, r))
        Kc = np.cumsum(a, axis=1, dtype=np.int32)
        ok = (Kc <= jk).all(axis=1)
        if ok.any():
            A = a[ok].astype(np.int16)
            K = Kc[ok, -1].astype(np.float64)
            w = np.exp(r * LOGW_R + K * LOGW_K)
            blocksA.append(A); blocksW.append(w)
            wsum += w.sum(); w2sum += (w * w).sum()
        done += m
    Zhat = wsum / nmc
    se = math.sqrt(max(w2sum / nmc - Zhat ** 2, 0.0) / nmc)
    A = np.concatenate(blocksA, axis=0); W = np.concatenate(blocksW)
    return A, W, Zhat, se

def features(A, r, B=BBITS):
    N = A.shape[0]
    A32 = A.astype(np.int32)
    Kc = np.cumsum(A32, axis=1)
    j = np.arange(1, r + 1)
    H = j[None, :] * g - h * Kc
    f = {}
    for c in [r // 6, r // 3, (2 * r) // 3]:
        f['hn%d' % c] = H[:, c - 1] / (SIG * math.sqrt(c))
    f['Hend'] = H[:, r - 1].copy()
    Hi = np.concatenate([np.zeros((N, 1)), H[:, :r - 1]], axis=1)
    f['L'] = np.exp(-Hi).sum(axis=1)
    m10 = min(10, r - 1)
    f['minH10'] = H[:, m10 - 1:].min(axis=1)
    best = np.zeros(N)
    for p in range(1, min(30, r // 2) + 1):
        best = np.maximum(best, (A32[:, p:] == A32[:, :-p]).mean(axis=1))
    f['fper'] = best
    f['lead1'] = np.cumprod(A32 == 1, axis=1).sum(axis=1).astype(float)
    mask = (1 << B) - 1
    C = np.zeros(N, dtype=np.int64); Kp = np.zeros(N, dtype=np.int64)
    C81 = np.zeros(N, dtype=np.int64)
    kmax = int(Kc.max()) + 2
    t2 = np.array([pow(2, k, 81) for k in range(kmax)], dtype=np.int64)
    ti = np.array([pow(41, k, 81) for k in range(kmax)], dtype=np.int64)
    for jx in range(r):
        pw = np.where(Kp < B, np.left_shift(np.int64(1), np.minimum(Kp, B)), 0)
        C = (3 * C + pw) & mask
        C81 = (3 * C81 + t2[Kp]) % 81
        Kp = Kc[:, jx].astype(np.int64)
    inv3 = pow(3, -r, 1 << B)
    res = (((-C) % (1 << B)) * inv3) & mask
    xb = (C81 * ti[Kp]) % 81
    return f, res, xb

def bit_feats(res, B=BBITS):
    bits = ((res[:, None] >> np.arange(B)[None, :]) & 1).astype(np.int8)
    runs = 1 + (bits[:, 1:] != bits[:, :-1]).sum(axis=1)
    pop = bits.sum(axis=1)
    def maxrun(b):
        cur = np.zeros(len(bits), dtype=np.int64); best = np.zeros(len(bits), dtype=np.int64)
        for k in range(B):
            cur = np.where(bits[:, k] == b, cur + 1, 0)
            best = np.maximum(best, cur)
        return best
    return {'runs': runs.astype(float), 'pop': pop.astype(float),
            'run1': maxrun(1).astype(float), 'run0': maxrun(0).astype(float)}

def words_from_ints(ns, r):
    N = len(ns)
    A = np.zeros((N, r), dtype=np.int16)
    xr = np.zeros(N, dtype=np.int64)
    xbig = []
    for i, n in enumerate(ns):
        x = int(n)
        for j in range(r):
            x = 3 * x + 1
            a = (x & -x).bit_length() - 1
            x >>= a
            A[i, j] = a
        xr[i] = x % 81
        xbig.append(x)
    return A, xr, xbig

def wstats(x, W=None):
    x = np.asarray(x, dtype=float)
    if W is None:
        return x.mean(), x.std(ddof=1) / math.sqrt(len(x))
    m = (W * x).sum() / W.sum()
    se = math.sqrt(((W ** 2) * (x - m) ** 2).sum()) / W.sum()
    return m, se

def wquant(x, W, q):
    o = np.argsort(x); cw = np.cumsum(W[o]); cw /= cw[-1]
    return float(x[o][np.searchsorted(cw, q)])

def v2(m):
    if m == 0: return 10 ** 9
    return (m & -m).bit_length() - 1

def exact_checks(ns, A, xbig, r, nchk=200):
    ok = 0
    for i in range(min(nchk, len(ns))):
        n = int(ns[i]); a = [int(t) for t in A[i]]
        C = 0; K = 0
        for t in a:
            C = 3 * C + (1 << K); K += t
        assert 3 ** r * n + C == (1 << K) * xbig[i], "affine identity fails for n=%d" % n
        L_exact = Fraction(3 * C, 3 ** r)
        Kc = 0; Lf = 0.0
        for jx in range(r):
            Lf += math.exp(-(jx * g - h * Kc)); Kc += a[jx]
        assert abs(float(L_exact) - Lf) < 1e-8 * max(1.0, Lf), "local time identity fails for n=%d" % n
        ok += 1
    return ok

def top_table(ns, sig, nshow=25, maxlen=600):
    order = np.argsort(-sig, kind='stable')[:nshow]
    out("   n            sigma_c  bits  low 36 bits of n                       p  repeats  prefix  H_p     v2(n-x*_p)")
    for i in order:
        n = int(ns[i]); s = int(sig[i]); l = min(s - 1, maxlen)
        x = n; a = []
        for j in range(l):
            x = 3 * x + 1
            t = (x & -x).bit_length() - 1
            x >>= t; a.append(t)
        best = (0.0, 1, 0)
        for p in range(1, min(40, l // 2) + 1):
            run = 0
            while run + p < l and a[run + p] == a[run]: run += 1
            reps = (run + p) / float(p)
            if reps > best[0] + 1e-12: best = (reps, p, run + p)
        reps, p, sh = best
        Kp = sum(a[:p]); Cp = 0; kk = 0
        for t in a[:p]:
            Cp = 3 * Cp + (1 << kk); kk += t
        Hp = p * g - h * Kp
        vv = v2(n * ((1 << Kp) - 3 ** p) - Cp)
        out("   %-12d %6d  %4d  %-36s  %2d  %6.2f  %6d  %+6.2f  %d" %
            (n, s, n.bit_length(), format(n & ((1 << 36) - 1), '036b'), p, reps, sh, Hp, vv))

def window_section(zex, datadir):
    out("-- window-edge counts: odd n < 2^(logM+1) surviving to r_w = floor((logM+1)/kappa) steps --")
    out("   logM   r_w   C(r_w)          2^logM * Z_exact(r_w)    ratio     log2 C / (logM+1)")
    for lm, fn in [(24, 'sieve_small.csv'), (28, 'sieve_small.csv'), (32, 'sieve_small.csv'), (34, 'sieve_34.csv')]:
        path = datadir / fn
        if not path.exists():
            out("   (missing data file %s; copy it from the Part II repository)" % fn); continue
        cnt = {}
        with open(path) as fh:
            for row in csv.reader(fh):
                if not row or not row[0].strip().isdigit(): continue
                if int(row[0]) == lm: cnt[int(row[1])] = int(row[2])
        rw = int(math.floor((lm + 1) / KAPPA))
        if rw in cnt and rw < len(zex):
            pred = (2.0 ** lm) * zex[rw]
            out("   %3d    %3d   %-15d  %-22.1f   %.4f    %.4f" % (lm, rw, cnt[rw], pred, cnt[rw] / pred, math.log2(cnt[rw]) / (lm + 1)))
    out("   inside the window the integer counts coincide with the Haar prediction digit for digit (each cylinder of modulus 2^K <= 2^(logM+1) holds exactly its share)")
    out("   dimension of the 2-adic survivor set: s(kappa)/ln3 = 1 + log3(rho) = %.6f" % (1 + math.log(RHO) / g))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--list', required=True)
    ap.add_argument('--r0', type=int, default=150)
    ap.add_argument('--nmc', type=int, default=3000000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--maxint', type=int, default=60000)
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    r = args.r0
    t0 = time.time()
    rng = np.random.default_rng(args.seed)

    ns, sig = [], []
    with open(args.list) as fh:
        for row in csv.reader(fh):
            if not row or not row[0].strip().isdigit(): continue
            ns.append(int(row[0])); sig.append(int(row[1]))
    ns = np.array(ns, dtype=object); sig = np.array(sig, dtype=np.int64)
    ntot = len(ns)
    if ntot == 0:
        out("the list is empty"); return
    if ntot > args.maxint:
        idx = np.sort(rng.choice(ntot, size=args.maxint, replace=False))
        ns_u, sig_u = ns[idx], sig[idx]
    else:
        ns_u, sig_u = ns, sig
    out("== Boundary experiment: integer survivors versus the importance-sampled ensemble ==")
    out("horizon r0 = %d; integers listed: %d (analysed: %d); sigma_c range %d..%d" % (r, ntot, len(ns_u), sig.min(), sig.max()))

    zex = z_exact(max(r, 30))
    A_e, W_e, Zhat, zse = is_sample(r, args.nmc, rng)
    ess = W_e.sum() ** 2 / (W_e ** 2).sum()
    out("ensemble: %d paths, %d survivors, effective sample size %.0f" % (args.nmc, len(W_e), ess))
    out("self test: IS estimate of Z_r0 = %.6e +- %.1e ; exact dynamic programme %.6e ; z = %+.2f" %
        (Zhat, zse, zex[r], (Zhat - zex[r]) / zse))

    A_i, xr_i, xbig = words_from_ints(ns_u, r)
    Kc = np.cumsum(A_i.astype(np.int32), axis=1)
    jk = np.floor(np.arange(1, r + 1) * KAPPA).astype(np.int32)
    assert (Kc <= jk).all(), "an integer in the list leaves Omega_r0: the list does not match the definition"
    nchk = exact_checks(ns_u, A_i, xbig, r)
    out("identity checks on %d integers: 3^r n + C_r = 2^K x_r and C_r/3^r = L_r/3 hold exactly" % nchk)

    f_i, res_i, xb_i = features(A_i, r)
    mask = (1 << BBITS) - 1
    nlow = np.array([int(n) & mask for n in ns_u], dtype=np.int64)
    assert (nlow == res_i).all(), "cylinder residue -C_r 3^{-r} mod 2^B differs from n mod 2^B"
    assert (xb_i == xr_i).all(), "terminal digit x_r mod 81 differs from the word formula"
    out("cylinder identities: n = -C_r 3^{-r} (mod 2^%d) and x_r = C_r 2^{-K} (mod 81) hold for all integers" % BBITS)
    big = np.array([int(n) >= (1 << BBITS) for n in ns_u])
    bf_i = bit_feats(res_i[big])
    for k in bf_i: f_i[k] = np.full(len(ns_u), np.nan); f_i[k][big] = bf_i[k]

    f_e = {}; xb_e = []; res_e = []
    for s in range(0, len(W_e), 20000):
        fb, rb, xbb = features(A_e[s:s + 20000], r)
        for k, v in fb.items(): f_e.setdefault(k, []).append(v)
        xb_e.append(xbb); res_e.append(rb)
    f_e = {k: np.concatenate(v) for k, v in f_e.items()}
    xb_e = np.concatenate(xb_e); res_e = np.concatenate(res_e)
    f_e.update(bit_feats(res_e))

    out("")
    out("-- features: integers (uniform weights) versus ensemble conditioned on survival (importance weights) --")
    out("   feature     integers              ensemble              z      median(int)  median(ens)")
    names = ['hn%d' % c for c in [r // 6, r // 3, (2 * r) // 3]] + ['Hend', 'L', 'minH10', 'fper', 'lead1', 'runs', 'pop', 'run1', 'run0']
    for k in names:
        xi = f_i[k]; xi = xi[~np.isnan(xi)]
        mi, si = wstats(xi); me, se = wstats(f_e[k], W_e)
        z = (mi - me) / math.sqrt(si ** 2 + se ** 2)
        out("   %-10s %9.4f +- %-8.4f %9.4f +- %-8.4f %+6.2f   %9.4f    %9.4f" %
            (k, mi, si, me, se, z, float(np.median(xi)), wquant(f_e[k], W_e, 0.5)))
    out("   (runs, pop, run1, run0 use the lowest %d bits; integers below 2^%d excluded from them: %d of %d)" %
        (BBITS, BBITS, int((~big).sum()), len(ns_u)))
    out("   excursion limit for hn_c, c = r/6, r/3, 2r/3:  " + "  ".join("%.3f" % (1.5958 * math.sqrt(1 - c / r)) for c in [r // 6, r // 3, (2 * r) // 3]) + "   (finite-r corrections of order 1/sqrt(r))")

    out("")
    out("-- terminal ternary digits: x_r0 mod 81 over the 54 residues prime to 3 --")
    units = [c for c in range(81) if c % 3 != 0]
    O = np.bincount(xb_i, minlength=81)[units].astype(float)
    pIS = np.bincount(xb_e, weights=W_e, minlength=81)[units]; pIS /= pIS.sum()
    aP = rng.geometric(0.5, size=(2000000, 4))
    CP = np.zeros(len(aP), dtype=np.int64); KP = np.zeros(len(aP), dtype=np.int64)
    t2 = np.array([pow(2, k, 81) for k in range(200)], dtype=np.int64)
    ti = np.array([pow(41, k, 81) for k in range(200)], dtype=np.int64)
    for jx in range(4):
        CP = (3 * CP + t2[KP]) % 81; KP = KP + aP[:, jx]
    xP = (CP * ti[KP]) % 81
    pP = np.bincount(xP, minlength=81)[units].astype(float); pP /= pP.sum()
    Nn = O.sum()
    def chi(p): return float((((O - Nn * p) ** 2) / (Nn * p)).sum())
    out("   chi^2 (53 dof) of the integers against:  conditioned ensemble %.1f ;  i.i.d. P-law of the last four valuations %.1f ;  uniform %.1f" %
        (chi(pIS), chi(pP), chi(np.full(54, 1 / 54.0))))
    one_i = float((xb_i % 3 == 1).mean()); one_e = float(np.bincount(xb_e % 3, weights=W_e, minlength=3)[1] / W_e.sum())
    out("   P(x_r = 1 mod 3) = P(a_r even): integers %.4f, ensemble %.4f, i.i.d. P-law %.4f" % (one_i, one_e, 1 / 3.0))

    out("")
    out("-- the longest survivors --")
    top_table(ns, sig)
    out("   columns: p = period with the most repeats of the opening block of the valuation word, repeats = prefix/p, prefix = length of the p-periodic prefix,")
    out("   H_p = height gained by one period of the block, v2 = 2-adic agreement of n with the rational periodic point of the block (a repeat count below 2 means no shadowing).")

    out("")
    window_section(zex, Path(__file__).resolve().parent.parent / 'data')
    out("")
    out("elapsed %.0f s" % (time.time() - t0))
    if args.out:
        Path(args.out).write_text("\n".join(LINES) + "\n")
        print("report written to", args.out)

if __name__ == '__main__':
    main()
