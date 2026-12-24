#!/usr/bin/env python3
"""Search genus-2 curves y^2 = f(x) over F = Q(sqrt d) with small coefficients for the
induced signature of examples/induced/screen_induced_F.m, as a fast prefilter.

If A[p] ~ Ind_{G_K}^{G_F} sigma for a quadratic K/F, then a_P = 0 (mod p) at every good prime P of
F inert in K, i.e. at about half of all primes; a random curve has a_P = 0 (mod p) at about 1/p of
them.  We count a_P (mod p) at degree-one primes of F only (residue field F_q, sqrt d -> r mod q),
which is enough: a quadratic character of K/F is -1 at half of them.

Curves: f = sum_{i=0}^{6} (u_i + v_i sqrt d) x^i with u_i, v_i in a box [-B, B], deg f in {5, 6}.
Stage 1 uses the first N1 degree-one primes and keeps curves whose zero count is unusually high
for some p; stage 2 recounts the survivors on N2 primes and keeps those with a binomial tail
probability below TAIL (null hypothesis: a_P = 0 mod p with probability 1/p) and at least 45% zeros
(an induced curve has about 1/2 + 1/(2p)).  Primes where the
model has bad reduction are not detected here (they only add noise); the Magma screen recomputes
everything exactly.

A survivor induced at two or more p at once, or whose zeros are mostly exact zeros (a_P = 0 in
Z), is flagged "char0": there the
l-adic representation itself is induced (the Jacobian is potentially of GL2-type over K, e.g. it
has extra endomorphisms), which is not the mod-p phenomenon we are after.

Usage:  python3 examples/induced/search_small_F.py D [B] [OUT]          full box, h = 0
        python3 examples/induced/search_small_F.py sample D B HOURS SEED OUT   random curves y^2 + h y = f
writes a Magma data file for  magma -b DATA:=OUT examples/induced/screen_induced_F.m
"""
import itertools, math, sys, time
import numpy as np

PS = [5, 7, 11, 13]      # p = 3, 5 are known modular (Langlands-Tunnell; X(5) is P^1 + Box), so
TARGET = [7, 11, 13]     # only p >= 7 is a target; p = 5 is kept to detect char-0 induction

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

def degree_one_primes(d, count):
    out = []
    for q in primes_upto(20000):
        if q == 2 or d % q == 0: continue
        if pow(d % q, (q - 1) // 2, q) != 1: continue
        r = next(x for x in range(1, q) if x * x % q == d % q)
        out += [(q, r), (q, q - r)]
        if len(out) >= count: break
    return out[:count]

def ap_table(U, V, primes):
    """a_P for every curve (rows of U, V: coefficient of x^i in column i) and every prime."""
    N = U.shape[0]; A = np.zeros((N, len(primes)), dtype=np.int32)
    for j, (q, r) in enumerate(primes):
        C = (U + V * r) % q                                        # (N, 7), f mod P
        X = np.array([[pow(x, i, q) for x in range(q)] for i in range(7)], dtype=np.float64)
        chi = np.zeros(q, dtype=np.int32)
        chi[[x * x % q for x in range(1, q)]] = 1
        chi[chi == 0] = -1; chi[0] = 0
        vals = (C.astype(np.float64) @ X).astype(np.int64) % q     # exact: entries < 7 q^2
        aff = chi[vals].sum(axis=1)                                # sum_x chi(f(x))
        inf = np.where(C[:, 6] != 0, chi[C[:, 6]], 0)              # deg 6: 1 + chi(lead); deg 5: 1
        A[:, j] = -(aff + inf)                                     # a_P = q + 1 - #C(F_q)
    return A

def log_tail(n, k, p):
    """log10 P(Bin(n, 1/p) >= k)."""
    tot = 0.0
    for i in range(k, n + 1):
        tot += math.comb(n, i) * (1 / p) ** i * (1 - 1 / p) ** (n - i)
    return math.log10(tot) if tot > 0 else -400.0

def filter_chunk(u, v, P1, P2, TAIL=-9.0):
    """Stage 1 on P1, stage 2 on P2.  Yields (row index, hits, char0) for the survivors, where
    hits = [(p, zeros, exact zeros, log10 tail)]."""
    N1, N2 = len(P1), len(P2)
    A = ap_table(u, v, P1)
    keep = np.zeros(len(u), dtype=bool)
    for p in PS:
        k = (A % p == 0).sum(axis=1)
        keep |= k >= math.ceil(0.4 * N1)              # induced: ~0.57 N1 at p = 7; random: N1/p
    idx = np.nonzero(keep)[0]
    if len(idx) == 0: return
    A = ap_table(u[idx], v[idx], P2)
    for j, i in enumerate(idx):
        hits = []
        for p in PS:
            z = A[j] % p == 0; k = int(z.sum())
            lt = log_tail(N2, k, p)
            if lt < TAIL and k >= 0.45 * N2:          # induced: about N2 (1/2 + 1/2p) zeros
                hits.append((p, k, int((A[j][z] == 0).sum()), lt))
        if not hits: continue
        # induced at two or more primes at once, or mostly exact zeros: the l-adic
        # representation is induced (extra endomorphisms, CM); not a mod-p phenomenon
        char0 = len(hits) >= 2 or any(h[2] >= 0.6 * h[1] for h in hits)
        yield int(i), hits, char0

def mul(au, av, bu, bv, d):
    """(au + av s)(bu + bv s) with s^2 = d, coefficientwise on arrays."""
    return au * bu + d * av * bv, au * bv + av * bu

def sample(d, B, hours, seed, out):
    """Random curves y^2 + h y = f: f has degree 5 or 6 and coefficients u + v sqrt d with
    |u|, |v| <= B; h has degree <= 3 and coefficients in {0, 1, sqrt d, 1 + sqrt d}.  Counting
    uses the model y^2 = 4f + h^2, which has the same a_P at odd P.  Survivors (mod-p only, p in
    TARGET) are appended to OUT as Magma data lines as they are found; runs for HOURS."""
    rng = np.random.default_rng(seed)
    P1, P2 = degree_one_primes(d, 24), degree_one_primes(d, 160)
    t0 = time.time(); total = n0 = nk = 0; CH = 20000
    fh = open(out, "w"); fh.write("screen_data := [* \n"); first = True
    while time.time() - t0 < hours * 3600:
        Uf = rng.integers(-B, B + 1, size=(CH, 7)); Vf = rng.integers(-B, B + 1, size=(CH, 7))
        bad = (Uf[:, 6] == 0) & (Vf[:, 6] == 0) & (Uf[:, 5] == 0) & (Vf[:, 5] == 0)
        Uf[bad, 6] = 1
        Uh = rng.integers(0, 2, size=(CH, 4)); Vh = rng.integers(0, 2, size=(CH, 4))
        Ug, Vg = 4 * Uf, 4 * Vf
        for i in range(4):
            for j in range(4):
                a, b = mul(Uh[:, i], Vh[:, i], Uh[:, j], Vh[:, j], d)
                Ug[:, i + j] += a; Vg[:, i + j] += b
        total += CH
        for (i, hits, char0) in filter_chunk(Ug, Vg, P1, P2):
            if char0: n0 += 1; continue
            for (p, k, ex, lt) in hits:
                if p not in TARGET: continue
                nk += 1
                lab = f"d{d}-s{seed}-{total - CH + i}-p{p}-modp-k{k}-ex{ex}"
                fc = [[int(a), int(b)] for a, b in zip(Uf[i], Vf[i])]
                hc = [[int(a), int(b)] for a, b in zip(Uh[i], Vh[i])]
                fh.write(("" if first else ",\n") + f'<{d}, "{lab}", {fc}, {hc}>'); first = False; fh.flush()
        if total % (50 * CH) == 0:
            print(f"  {total} curves, {n0} char0, {nk} mod-p survivors, {time.time()-t0:.0f}s", flush=True)
    fh.write(" *];\n"); fh.close()
    print(f"d = {d}, B = {B}, seed {seed}: {total} curves, {n0} char0, {nk} mod-p survivors -> {out}")

def main():
    if sys.argv[1] == "sample":                    # sample D B HOURS SEED OUT
        d, B, hours, seed, out = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
        return sample(d, B, hours, seed, out)
    d = int(sys.argv[1]); B = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    out = sys.argv[3] if len(sys.argv) > 3 else f"search_small_d{d}_B{B}.m"
    N1, N2, TAIL, CHUNK = 24, 160, -9.0, 20000
    P1, P2 = degree_one_primes(d, N1), degree_one_primes(d, N2)
    rng = range(-B, B + 1)
    coeffs = list(itertools.product(rng, rng))                     # (u, v) per coefficient
    t0 = time.time(); kept = []; total = 0
    # iterate over (c0..c6); deg f in {5, 6}: c6 != 0 or c5 != 0
    for lead in itertools.product(range(len(coeffs)), repeat=2):  # (c5, c6) indices
        c5, c6 = coeffs[lead[0]], coeffs[lead[1]]
        if c6 == (0, 0) and c5 == (0, 0): continue
        if c6 == (0, 0) and c5 < (0, 0): continue                  # y^2 = f ~ y^2 = f(-x) for deg 5 up to sign of x
        low = np.array(list(itertools.product(range(len(coeffs)), repeat=5)), dtype=np.int32)
        cu = np.array([c[0] for c in coeffs]); cv = np.array([c[1] for c in coeffs])
        U = np.concatenate([cu[low], np.tile([c5[0], c6[0]], (len(low), 1))], axis=1)
        V = np.concatenate([cv[low], np.tile([c5[1], c6[1]], (len(low), 1))], axis=1)
        for s in range(0, len(U), CHUNK):
            u, v = U[s:s + CHUNK], V[s:s + CHUNK]; total += len(u)
            for (i, hits, char0) in filter_chunk(u, v, P1, P2):
                for (p, k, ex, lt) in hits:
                    if p in TARGET or char0:
                        kept.append((p, k, ex, lt, u[i].tolist(), v[i].tolist(), char0))
        print(f"  lead {c5},{c6}: {total} curves, {len(kept)} kept, {time.time()-t0:.0f}s", flush=True)
    # write Magma data
    rows = []
    for idx, (p, k, ex, lt, u, v, c0) in enumerate(kept):
        tag = "char0" if c0 else "modp"
        lab = f"d{d}-{idx}-p{p}-{tag}-k{k}-ex{ex}"
        rows.append(f'<{d}, "{lab}", {[[a, b] for a, b in zip(u, v)]}, [[0, 0]]>')
    with open(out, "w") as fh:
        fh.write("screen_data := [* " + ",\n".join(rows) + " *];\n")
    n0 = sum(1 for r in kept if r[6])
    print(f"d = {d}, B = {B}: {total} curves, {len(kept)} survivors ({n0} char0, {len(kept)-n0} modp) -> {out}")

if __name__ == "__main__":
    main()
