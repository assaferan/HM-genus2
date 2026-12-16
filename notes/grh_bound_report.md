# Are the "GRH certificates" rigorous now that ERH, Artin-GRH and Artin holomorphy are theorems?

Date: 2026-12-16. Scope: `examples/torsion/grh_kernel.m`, `grh_14303.m`, `grh_881.m`,
`grh_kernel_validate.m`, `examples/induced/goal2_grh.m`, plus the justifications in
`examples/torsion/results_torsion_hmf.md` §4b and `examples/induced/writeup.md` §3.4.

**Short answer: no.** BOUND = 400/800/3000/10^4 is not supported by any theorem I could find, under
the hypotheses now proven or even under GRH for every automorphic L-function. The scripts justify
the bound by "GRH conductor-based Faltings–Serre bound ~(log cond)^2, independent of the splitting
field". That reasoning is a **category error**. It applies to comparing two characteristic-0
compatible systems through Rankin–Selberg L-functions. The scripts compare two **mod-ℓ**
representations, and a mod-ℓ congruence is not detected by any L-function of the char-0 objects.
For mod-ℓ representations, the right tool is Chebotarev in the finite field L cut out by the pair.
The best available tool, Bellaïche's Littlewood-complexity form (which needs GRH and the Artin
conjecture, both now available), gives a threshold of roughly 10^7 to 10^9 for the 2-dimensional
torsion cases and 10^12 to 10^15 for idx 33. Only the Bellaïche constant is unknown, so the true
figure moves within that range but not by enough to change the conclusion. The ERH-only bounds
(Bach–Sorenson, Grenié–Molteni, Oesterlé) give 10^18 to 10^27.

---

## 1. What each script actually establishes

All scripts make the same kind of comparison: a **Brauer–Nesbitt comparison of two semisimple
mod-ℓ Galois representations**, checking equal Frobenius traces at every good prime up to BOUND.
None of them is a Faltings–Serre/Livné ℓ-adic comparison, and none identifies kernel fields.

| script | base | reps compared | traces checked | what is needed to conclude |
|---|---|---|---|---|
| `grh_14303.m` | F=Q(√2) | σ ⊂ A[11] (A[11]^ss = 1+χ₁₁+σ) vs ρ̄_{f,λ}, f the HMF of level norm 14303 (char-0 eigenform, λ of degree 1) | tr σ(Frob_P) = −#C(F_P) mod 11 vs a_P(f) mod λ, for all good P with N(P) ≤ 3000 (degree-1 and degree-2 primes) | Some prime P of F with Frob_P in D = {g ∈ Gal(L/F) : tr σ(g) ≠ tr ρ̄(g)}, where L is the field cut out by σ ⊕ ρ̄_f. Its Galois group H lies in {(g₁,g₂) ∈ GL₂(F₁₁)² : det g₁ = det g₂}, with order up to 1.74·10^7. |
| `grh_881.m` | Q(√2) | same, with ℓ = 13 and the level p₂³·P₈₈₁ | same, BOUND 3000 | same, with \|H\| up to 5.72·10^7 |
| `grh_kernel.m` | Q(√2) or Q(√3) | σ vs the mod-ℓ eigensystem of the "survivor" eigenvector v (a_P from v·T_P = c_P·v). A characteristic-0 form comes from the Deligne–Serre lifting lemma. | same, with BOUND tiered 3000/800/400 | same |
| `grh_kernel_validate.m` | Q(√2) | consistency check (survivor eigenvalue = char-0 reduction = curve trace up to 3000) | — | Asserts nothing about GRH. It validates the survivor route only. |
| `goal2_grh.m` (idx 33) | **Q** | 4-dimensional mod-7 representations: A[7] vs Ind_F^Q ρ̄_f, with F = Q(√10) and ρ̄_f valued in F₄₉ | for split p, a_p(A) ≡ a_P + a_P' (computed in F₄₉); for inert p, a_p(A) ≡ 0; all good p < 10^4 | A rational prime p with Frob_p in {tr A[7] ≠ tr Ind ρ̄_f}, inside a group of order about 10^11 (writeup §3.4) |

Correctness notes on the scripts as Brauer–Nesbitt checks. These are not the main issue.

- In dimension 2, equal determinants (both χ_ℓ) plus equal traces on all of the group give equal
  characteristic polynomials, so Brauer–Nesbitt applies. The determinant claim det σ = χ_ℓ is
  not checked; it follows from the 1+χ+σ structure and the Weil pairing. σ is irreducible (an
  irreducible characteristic polynomial is exhibited), so it is semisimple.
- For idx 33 the dimension is 4 < 7, so traces on all of G determine characteristic polynomials
  (Newton's identities).
- `goal2_grh.m` checks only the **sum** a_P + a_P' at split p, which is the 4-dimensional trace.
  It does not check the individual 2-dimensional traces over F. So the writeup's 2-dimensional
  Goursat picture over F is not literally what was verified. The 4-dimensional formulation over Q
  is what applies, and that is what I use below.
- The kernel route: the survivor eigenvector may correspond to an oldform eigensystem. That is
  harmless, because it still gives a Galois representation.
- Ramification of L. If σ ≇ ρ̄, then L is ramified wherever **either** representation is,
  including every prime of bad reduction of C. For the cases below this is the same set as the
  level of f (conductors computed in Magma, §3).

What GRH must deliver: an x such that every proper nonempty conjugacy-stable D of the actual
(unknown) group contains Frob_P for some good P with N(P) ≤ x. This is a statement about a group
of order 10^7 to 10^11. No characteristic-0 conductor controls it.

---

## 2. Theorems with constants (read from primary sources unless marked)

### 2.1 Bellaïche, *Théorème de Chebotarev et complexité de Littlewood*, Ann. Sci. ENS 49 (2016) 579–632, arXiv:1308.1022 ([arxiv](https://arxiv.org/abs/1308.1022)) — read in full text (the arXiv v1 version)

- **Definition** (eq. (1)): for a class function f on G, λ(f) = Σ_π |f̂(π)| dim π, where
  f̂(π) = ⟨f, χ_π⟩. For a subset D, λ(D) := λ(1_D). Also
  φ_G(D) = inf λ(f)/μ(f), taken over real f with μ(f) > 0 that are positive only on D.
- **Théorème 1.** Assume GRH and Artin holomorphy for the irreducible representations in the
  spectral support of f, with L/Q Galois with group G and M the product of the ramified primes.
  Then for x ≥ 3,
  |π(f,x) − μ(f)Li(x)| < c₁ x^{1/2} λ(f)(log x + log M + log|G|).
  **c₁ is an absolute constant and is not made explicit.** The proof goes through Iwaniec–Kowalski
  Thm 5.15 and the conductor bound log q(π) ≤ 2 dim π (log M + log|G|), citing
  Murty–Murty–Saradha [21] and Murty–Murty [22, Prop 7.4].
- **Théorème 3.** The least p with Frob_p in D satisfies p < c₃ φ_G(D)² log² M.
  **c₃ is not explicit.**
- **Proposition 21.** This is exactly our situation: G ≤ GL₂(F_ℓ)² with det g₁ = det g₂ and
  A = {tr g₁ ≠ tr g₂} ≠ ∅. Then φ_G(A) < c ℓ^{5/2}, explicitly
  φ ≤ 8(1 + √(ℓ⁴(ℓ²+ℓ)/(ℓ−1))). Theorem 22 applies this to non-isogenous elliptic curves:
  p < c (log M)²(log log 2M)⁵.
  **Caveat found on reading.** The proof uses Lemma 8 (|A| ≥ |G|/(2d²)), which is proved for
  **complex** characters through integrality of ⟨χ,χ⟩. It is applied to mod-ℓ traces without
  comment. It also takes |U| = ℓ−1 for the central subgroup U = {(x,x)}, which assumes G contains
  all the scalars. Neither step is automatic for mod-ℓ data. My numbers below avoid both: I use
  a Goursat case split and an exact character computation.
- Remarks in the paper. Iwaniec–Kowalski claim the same result without Artin's conjecture, and
  Bellaïche says that claim is wrong (confirmed by Kowalski). Artin holomorphy is now available
  (Alpöge), so this route is open.

### 2.2 ERH-only bounds (in terms of d_L and n_L)

- **Bach–Sorenson**, Math. Comp. 65 (1996) 1717–1735
  ([AMS](https://www.ams.org/journals/mcom/1996-65-216/S0025-5718-96-00763-6)). Under ERH, the
  least P with Frob_P = C satisfies N(P) ≤ (4 log Δ_L + 2.5 n_L + 5)². *Constants taken as quoted
  in Thorner–Zaman, arXiv:1604.01750, eq. (1.4), which I read. I did not read the Bach–Sorenson
  paper itself.*
- **Grenié–Molteni**, *An explicit Chebotarev density theorem under GRH*, J. Number Theory (2019),
  arXiv:1709.07609 ([arxiv](https://arxiv.org/abs/1709.07609)) — Theorem 1.1, read. Under GRH,
  for all x ≥ 1:
  |(|G|/|C|) ψ_C(x) − x| ≤ √x [ (log x/(2π) + 2) log Δ_L + (log² x/(8π) + 2) n_L ].
  Summing over the classes of a union D removes the dependence on |D|. *Their GRH is for the
  Dedekind and Hecke L-functions involved, so ERH suffices; I checked the hypothesis statement but
  not the proof.*
- **Serre**, *Quelques applications du théorème de densité de Chebotarev*, Publ. IHÉS 54 (1981)
  ([numdam](http://www.numdam.org/item/PMIHES_1981__54__123_0.pdf)) — read, though the OCR is poor.
  - **Prop. 6:** log d_E ≤ (n−1) Σ_{p∈P(E)} log p + n|P(E)| log n. In the Galois case,
    (n/2) Σ log p ≤ log d_E ≤ (n−1) Σ log p + n log n.
  - **Thm 5:** under GRH, π_C(x) ≥ 1 for x ≥ c (log d_L)², and "d'après Oesterlé on peut prendre
    c = 70". Oesterlé's proof is announced, not published.
- **Thorner–Zaman** (unconditional, arXiv:1604.01750) and **Kadiri–Ng–Wong** (unconditional) are
  much worse here, so they are not used.

### 2.3 Discriminant and conductor inputs (proved here, standard ramification theory)

Take L/F Galois, P a prime of F, and u_max(P) the largest upper-numbering ramification break.

- (a) For any irreducible π of Gal(L/F): f_P(π) = ∫_{−1}^{∞} codim π^{G^u} du ≤ dim π·(1 + u_max).
- (b) Upper numbering passes to quotients, and L is the compositum of L_σ and L_ρ. So u_max(L) is
  the larger of u_max(L_σ) and u_max(L_ρ). For faithful σ, f_P(σ) ≥ 1 + u_max(L_σ).
- Hence log q(π) ≤ dim π · Q, with **Q := log d_F + Σ_{P∈S} m_P log N(P)** and
  m_P := max(f_P(σ), f_P(ρ̄)).
- Similarly log Δ_L ≤ [L:F]·Q. This is sharper than Serre's Prop. 6, which has an extra n log n.
- For P ∤ ℓ: f_P(σ) ≤ f_P(A[ℓ]) ≤ f_P(V_ℓA), the conductor exponent of C (subquotient and
  reduction both only decrease the tame part; the Swan part is unchanged).
- For P | ℓ with A good at ℓ and ℓ unramified in F: A[ℓ] is finite flat. By Fontaine
  ("Il n'y a pas de variété abélienne sur Z", Thm A), u_max ≤ 1/(ℓ−1), so m_P ≤ 1 + 1/(ℓ−1). The
  same holds for ρ̄_f, which is crystalline with Hodge–Tate weights {0,1}.
  *Fontaine's bound is cited from memory, not re-read.*

---

## 3. Per-curve inputs and bounds

Conductors were computed with Magma `Conductor(C)`: scripts in
`notes/grh_bound/cond_*.m`, output in `cond_*.out`.

| case | F, ℓ | Cond(C) primes (norm^exp) | level of f | S (primes of F) and m_P | Q |
|---|---|---|---|---|---|
| 14303.1 | Q(√2), 11 | 14303¹ (prime) | 14303¹ | P₁₄₃₀₃: m=1. P₁₁ (11 inert, N=121): m≤1.1 | 16.92 |
| 881.1 | Q(√2), 13 | 2⁴ · 881¹ | p₂³ · 881 | p₂: m = max(4,3) = 4. P₈₈₁: m=1. P₁₃ (N=169): m≤13/12 | 17.19 |
| 785473.12 / .5 (idx 38/39) | Q(√3), 11 | 13·23·37·71 (each exp 1) | 785473, e=0 | four tame primes with m=1. 11 splits into two primes, m≤1.1 each | 21.33 |
| idx 33 | Q, 7 | 2⁸·3·5⁵ (4-dimensional) | Ind conductor 2400000 | m₂=8, m₃=1, m₅=5, m₇≤7/6 | 16.96 |

### 3.1 Littlewood complexity for the 2-dimensional cases (exact computation)

The first step is a Goursat case split. It is rigorous; the ingredients are standard and listed
below.

- **Large image.** Assume the projective images of σ and ρ̄ contain PSL₂(F_ℓ) (proving this is a
  finite witness computation, see §4). Then the joint projective image is either the graph of an
  isomorphism, or it contains PSL₂×PSL₂.
- **Graph case.** Every automorphism of PSL₂(F_ℓ) comes from PGL₂(F_ℓ), so σ ≅ ρ̄⊗ψ with ψ
  quadratic and unramified outside S∪∞.
  - This is **case (i)**. It is decidable without GRH: for each of the finitely many such ψ,
    exhibit a prime P with ψ(P) = −1 and tr σ(P) = tr ρ̄(P) ≠ 0.
- **Product case.** H ⊇ SL₂×SL₂. Because F ∩ Q(ζ_ℓ) = Q, it follows that
  H = {(g₁,g₂) : det g₁ = det g₂}.
  - This is **case (ii)**, the only case that needs Chebotarev.

In case (ii), with A' = {tr g₁ = tr g₂} = H∖A, I computed in Magma
(`notes/grh_bound/lam.m`, output `lam.out`), using the
character table of GL₂(F_ℓ):

- the exact |A'| and μ(A);
- λ_{G×G}(F) for F = Σ_{(t,d)} 1_{tr=t,det=d} ⊗ 1_{tr=t,det=d}. F restricts to 1_{A'} on H, and
  restriction does not increase λ (triangle inequality on Res χ_π);
- φ_H(A) ≤ λ(1_A)/μ(A) = (1 + λ(A') − 2μ(A'))/μ(A).

| ℓ | \|H\| | μ(A) | λ_H(A') ≤ (exact λ_{G×G}) | Cauchy–Schwarz √(\|A'\|/(ℓ−1)) | **φ_H(A) ≤** | Bellaïche Prop 21 bound |
|---|---|---|---|---|---|---|
| 11 | 17 424 000 | 13081/14400 = 0.908 | 220.3 | 399.5 | **243.5** | 3525 |
| 13 | 57 238 272 | 26041/28224 = 0.923 | 312.4 | 607.4 | **339.5** | 5273 |

For idx 33 I did not compute φ exactly: the character table of GL₂(F₄₉) with its trace-matching
sum is too large for a quick run. Instead I used Cauchy–Schwarz on the case-(ii) group (order
about 1.7·10^11 over Q), with A' of density about 1/7 on the index-2 part. Traces on the inert
coset are 0 for both sides, so they can never differ there; this gives μ(A) ≈ 3/7. The estimate is
φ between about 5·10^4 and 2·10^5. **This is an estimate, not a computation.**

### 3.2 Resulting thresholds x (a prime with differing traces is guaranteed with N(P) ≤ x)

Computed by `notes/grh_bound/bounds.py`. Here log Δ_L ≤ [L:F]·Q
and n_L = n_F·|H|.

| case | BOUND used | (φQ)² — Bellaïche, optimistic constant ≈1 | Bellaïche + Grenié–Molteni-shaped constants (*heuristic*) | Grenié–Molteni (ERH) | Bach–Sorenson (ERH) | Oesterlé c=70 (ERH, *unpublished constant*) |
|---|---|---|---|---|---|---|
| 14303.1 | 3000 | 1.7·10^7 | 9.7·10^8 | 3.2·10^19 | 1.6·10^18 | 6.1·10^18 |
| 881.1 | 3000 | 3.4·10^7 | 2.1·10^9 | 4.0·10^20 | 1.8·10^19 | 6.8·10^19 |
| 785473 pair | 400–800 (not finished) | 2.7·10^7 | 1.4·10^9 | 4.0·10^19 | 2.5·10^18 | 9.7·10^18 |
| idx 33 | 10^4 | 7·10^11 – 1.2·10^13 | 7·10^13 – 1.4·10^15 | 3.7·10^27 | 1.4·10^26 | 5.6·10^26 |

How to read the Bellaïche columns.

- **Grenié–Molteni-shaped column.** Bellaïche's c₁ is not explicit, and I found no published
  explicit version of Théorème 1. This column plugs in the Grenié–Molteni constants per Artin
  L-function, replacing log Δ_L by log q(π) ≤ dim π·Q and n_L by n_F·dim π. **It is plausible
  but unverified.**
- **(φQ)² column.** This is what a Bach-type smoothed explicit formula with constant about 1 would
  give. Treat it as an optimistic floor, not a theorem.
- **Even φ = 1 is not enough.** φ ≥ 1 always (λ(f) ≥ |μ(f)|), and with φ = 1 the
  Grenié–Molteni-shaped threshold is still about 6000 for Q ≈ 17. Equivalently, BOUND = 3000 would
  need φ ≤ 0.85, which is impossible.
- **The order of magnitude is not in doubt.** BOUND is too small by a factor of 10^4 to 10^6
  (2-dimensional cases) and 10^8 or more (idx 33) under every theorem I could find.

---

## 4. Conclusions and routes

1. **None of the certificates is rigorous at its BOUND**, under the now-proven ERH/Artin-GRH/AC or
   under any GRH. The "(log cond)² ≈ 200, independent of the splitting field" sentence appears in:
   - the script comments;
   - `results_torsion_hmf.md` lines 41–42, 180–181, 219, 311 and 368;
   - `writeup.md` lines 142–146 and the caveat at 154–155;
   - the `goal2_grh_out.txt` banner.

   It has no source, and it does not apply to mod-ℓ comparisons. The "Theorem [GRH]" statements
   for the 37 curves and for idx 33 should be downgraded to "verified for all N(P) ≤ BOUND;
   conditional on an effective Chebotarev bound that we have not established".
2. **What is unconditionally provable cheaply** (no GRH needed):
   - Large image for σ (equivalently ρ̄_f, since the traces agree). Exhibit Frobenius witnesses
     that rule out each of Dickson's subgroup types in turn:
     - Borel: an irreducible characteristic polynomial (already done);
     - exceptional: projective order ≥ 6;
     - dihedral: for every quadratic ε unramified outside S, a P with ε(P) = −1 and tr ≠ 0.
   - **Case (i)** (σ ≅ ρ̄⊗ψ) is excluded by the same witnesses.

   After this, GRH is needed **only for case (ii)**, where the disagreement density is at least
   0.91. Stating this reduction in the paper is cheap and makes the dependence precise.
3. **Case (ii) by computation is not feasible.**
   - For 14303.1 the most optimistic threshold, ~1.7·10^7, means about 10^6 degree-1 primes of F,
     each needing a_P(f) mod λ, i.e. Hecke operators at norm up to 10^7.
   - For the kernel/survivor route at dim 595 to 76606 this is years of CPU. The measured cost
     is ~340 s per prime at N(P) ≤ 800 for dim 39k, and it grows with N(P).
   - With a fully explicit Bellaïche constant the threshold would more likely be 10^9.
   - The curve side (−#C(F_P) up to 10^9) is feasible with average-polynomial-time methods.
     The Hecke side is not.
   - idx 33 (10^12 or more) is out of reach.
4. **A different argument is needed** to remove the conditionality in case (ii). Candidates:
   - Identify kernel fields: compute the degree-(ℓ+1) projective fields for σ (from A[ℓ]) and for
     ρ̄_f, and test them for isomorphism. This is hard on both sides.
   - A modularity theorem for σ, after which a Sturm bound finishes the job (as the repo notes).
   - Faltings–Serre/Livné does **not** help. It presupposes the residual isomorphism and
     compares ℓ-adic lifts, so it cannot prove the residual isomorphism.
5. **Reasons it might already be fine, checked and rejected.**
   - (a) A characteristic-0 Rankin–Selberg argument would need L(s, π_f × "σ"), but σ has no
     characteristic-0 avatar.
   - (b) Smaller joint images would shrink |H|, but they fall in case (i) or are excluded by large
     image; they never help case (ii).
   - (c) A cleverer test function cannot beat φ ≥ 1.
   - (d) The heuristic "density 0.91 and 400 agreements" is overwhelming **evidence**:
     0.09^400 ≈ 10^-418 if Frobenius elements were independent. It is not a proof.

## 5. Open uncertainties

- Bellaïche's c₁ and c₃ are non-explicit. The "explicit" Bellaïche column uses Grenié–Molteni-shaped
  constants for Artin L-functions, which is **unverified**; a fully explicit version needs its own
  derivation. That would be a modest project: it is the Weil explicit formula for entire Artin
  L-functions, with all zeros on the critical line, plus the conductor bound above.
- The Bach–Sorenson constants (4, 2.5, 5) come from a secondary quotation (Thorner–Zaman), not
  from the original paper.
- Oesterlé's c = 70 is unpublished, as Serre notes.
- Fontaine's ramification bound is used from memory.
- The base-field adaptation of Bellaïche (he works over Q) is standard but not written down in his
  paper.
- The joint-image structure for idx 33 (A[7] ⊗ F₄₉ restricted to G_F splitting as σ_A ⊕ σ_A^τ),
  and therefore the φ estimate, comes from the writeup and was not re-derived.
- Bellaïche Prop. 21 has the mod-ℓ gap noted in §2.1. It does not affect the numbers here.
- I did not check `torsion_data` entries beyond the 4 curves above, so Q for the other 35 curves is
  not computed. Each is of the same size (log of the level norm is 7 to 13.6), so their thresholds
  are within a factor of about 2 of the table.

## Sources

- Bellaïche, arXiv:1308.1022 — https://arxiv.org/abs/1308.1022 (ASENS 49 (2016) 579–632; https://www.numdam.org/item/ASENS_2016__49_3_579_0)
- Grenié–Molteni, arXiv:1709.07609 — https://arxiv.org/abs/1709.07609
- Thorner–Zaman, arXiv:1604.01750 — https://arxiv.org/abs/1604.01750 (quotes Bach–Sorenson)
- Bach–Sorenson, Math. Comp. 65 (1996) — https://www.ams.org/journals/mcom/1996-65-216/S0025-5718-96-00763-6
- Serre, Publ. IHÉS 54 (1981) — http://www.numdam.org/item/PMIHES_1981__54__123_0.pdf
- Mayle–Wang, arXiv:2109.08656 (checked: uses Bach–Sorenson, gives no new explicit Artin bound)

Working files: `notes/grh_bound/` (lam.m/lam.out, cond_*.m/out, bounds.py). Run the Magma scripts from the repository root.
