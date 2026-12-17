# σ ≅ ρ̄_f for all 39 torsion curves, conditional on Serre's conjecture

This note replaces the "GRH certificates" of `results_torsion_hmf.md` §4b. Those were never proofs.
`notes/grh_bound_report.md` shows that even under GRH the effective Chebotarev bound is about
10⁷–10⁹, not ~200. What can be proved instead is a conditional theorem whose only open input is
Serre's modularity conjecture for σ.

Scripts: `examples/torsion/serre_level.m` (the level bound), `serre_unique.m` (the Hecke
computation, one curve) and `serre_gate.m` (all 39 curves; in the test gate).
Evidence: `evidence/serre/serre_<idx>.out` and `evidence/matches/kernel_<idx>.out`.

## Setup

C/F is one of the 39 genus-2 curves, with F = ℚ(√2) or ℚ(√3) and ℓ ∈ {11, 13}. Let A = Jac(C).
By `torsion_points.m` and `large_image_notes.md`, A[ℓ]^ss ≅ 1 ⊕ χ_ℓ ⊕ σ with det σ = χ_ℓ,
tr σ(Frob_P) = −#C(𝔽_P) at good P ∤ ℓ, and σ(G_F) = GL₂(𝔽_ℓ). These are unconditional theorems.
Hence σ is absolutely irreducible, σ|G_{F(ζ_ℓ)} has image SL₂(𝔽_ℓ) and is absolutely irreducible,
and σ is totally odd: det σ(c) = χ_ℓ(c) = −1 at both real places.

`N(σ)` denotes the prime-to-ℓ Artin conductor of σ. The *survivor* at a level 𝔏 is
`E(𝔏) = ⋂_{P∈S} ker(T_P − t_P)`, computed over 𝔽_ℓ on `HilbertCuspForms(F, 𝔏, [2,2])`. Here S is
the fingerprint set: 14 primes P ∤ 2ℓ·Disc(C) with t_P = −#C(𝔽_P) mod ℓ.

## The statement

> **Theorem (\*), conditional.** Let C be any of the 39 curves, and let 𝔏 be the level in the
> table below. Assume (S⁺) for σ. Then every T_Q with Q ∤ 𝔏ℓ acts on the matched survivor vector v
> by a scalar c_Q, and tr σ(Frob_Q) = c_Q for **every** such Q. Hence σ ≅ ρ̄_{f,λ}, where f is the
> characteristic-0 Hilbert eigenform of parallel weight 2 and level 𝔏 obtained from v by the
> Deligne–Serre lifting lemma (`results_torsion_hmf.md` §4b), and λ | ℓ.

For 35 curves 𝔏 is the match level. For 881.x and 4057.x it is the match level times 𝔭₂; there
f can be taken of level 𝔭₂³·𝔭₈₈₁ resp. 𝔭₂²·𝔭₄₀₅₇, the match level.

As a byproduct, under (S⁺) the conductor N(σ) equals 𝔏 for the 35 curves that are good at 2: a
proper divisor would give g at least two old copies at 𝔏, so dim E(𝔏) ≥ 2. For 881.x and 4057.x
we only prove N(σ) | 𝔏. That σ lives at the match level, one power of 𝔭₂ below 𝔏, is consistent
with ℓ dividing the component group at 𝔭₂, but it is **not proved**: a newform of level 𝔏 congruent
to f could reduce into the same exact eigenspace, so dim E(𝔏) = 2 does not exclude it. The exact
value of n_{𝔭₂}(A) is not known either. The Euler factor at 𝔭₂ is 1 − T (toric rank 1), so
n_{𝔭₂}(A) = 3 for 4057.x and n_{𝔭₂}(A) ∈ {3, 4} for 881.x.

**What is assumed.** Only (S⁺), plus the published theorems listed next, whose exact statements
I have not checked line by line.

**What is not proved.** Modularity of σ. Nothing here shows that σ is modular. (\*) says that if σ
is modular at all, the form is the one we found, at every prime and not only the tested ones.

## Assumed theorems

**(S) Serre's conjecture over F, weak form.** Every continuous, absolutely irreducible, totally
odd ρ̄ : G_F → GL₂(𝔽̄_ℓ) is ρ̄_{h,λ} for some Hilbert cuspidal eigenform h over F.
This is open for every real quadratic F. It is the one unproved input.

**(S⁺) The strong form, for our σ.** σ ≅ ρ̄_{g,λ} for a Hilbert newform g over F of parallel
weight 2, trivial central character, and level N(σ). This is what Buzzard–Diamond–Jarvis
predict, Duke Math. J. 155 (2010) 105–161, Conj. 1.1 together with §4. For our σ, (S) implies
(S⁺) by the following results. Their hypotheses: ℓ > 2 (here ℓ ≥ 11, so the ℓ = 5 exceptions do
not arise); σ|G_{F(ζ_ℓ)} absolutely irreducible (proved); ℓ unramified in F (true).

- **Weight.** σ|G_{F_v} for v | ℓ is finite flat. It is a subquotient of A[ℓ], A has good reduction
  at v (checked: v ∤ Disc(C)), and e(v/ℓ) = 1 < ℓ − 1 (Raynaud). So σ|G_{F_v} is Fontaine–Laffaille
  with Hodge–Tate weights {0, 1} at each embedding, and the trivial Serre weight (parallel weight 2)
  lies in W^BDJ(σ). Then σ is modular of that weight by Gee–Liu–Savitt, *The weight part of Serre's
  conjecture for GL(2)*, Forum Math. Pi 3 (2015) e2; see also Gee–Kisin, Forum Math. Pi 2 (2014) e1.
- **Level and character.** The level can be lowered to N(σ), with determinant χ_ℓ, i.e. trivial
  central character. References: Fujiwara, *Level optimization in the totally real case*,
  arXiv:math/0602586; Rajaei, J. reine angew. Math. 537 (2001) 33–65; Jarvis, Pacific J. Math. 213
  (2004). Alternatively, in one step: Gee, *Automorphic lifts of prescribed types*, Math. Ann. 350
  (2011) 107–144, with minimally ramified types at v ∤ ℓ, Barsotti–Tate type at v | ℓ, and fixed
  determinant.

The argument below uses only "g has level **dividing** 𝔏", not level exactly N(σ).

**Galois representations.** For a Hilbert newform g of parallel weight 2, ρ_{g,λ} exists and
tr ρ_{g,λ}(Frob_Q) = a_Q(g) for Q ∤ level·ℓ. References: Carayol, Ann. Sci. ÉNS 19 (1986); Taylor,
Invent. Math. 98 (1989); Blasius–Rogawski, Invent. Math. 114 (1993).

**Jacquet–Langlands, and Magma's model.** F has even degree, so the quaternion algebra B/F ramified
exactly at the two real places exists and is split at every finite place. Jacquet–Langlands
identifies S₂(K₀(𝔏)) Hecke-equivariantly, for all T_Q, with the non-Eisenstein functions on
B^×\B̂^×/Ô₀(𝔏)^×. That is the space Magma's definite method computes. See Dembélé–Voight,
*Explicit methods for Hilbert modular forms*, in *Elliptic curves, Hilbert modular forms and Galois
deformations* (2013).

**Newform theory.** A cuspidal π of conductor 𝔠 | 𝔏 has π^{K₀(𝔏)} of dimension d(𝔏/𝔠), the
number of ideal divisors. This is Casselman, Math. Ann. 201 (1973), applied place by place.
T_Q acts on π^{K₀(𝔏)} by the scalar a_Q(π) for Q ∤ 𝔏.

**Conductors of genus-2 curves.** Two results.
- Saito, Duke Math. J. 57 (1988): −Art(X/S) = n + m − 1 for a regular model X, where n is the
  conductor exponent of A and m the number of geometric components of X_s.
- Liu, *Conducteur et discriminant minimal de courbes de genre 2*, Compositio Math. 94 (1994):
  −Art(X_min/S) ≤ v(Δ_min), with Δ = 2⁻¹²·disc(4f + h²), which is Magma's `Discriminant(C)`.

Together: **n_P(A) ≤ v_P(Disc) − m_P + 1 for any integral model**, where m_P is computed on the
minimal regular model. Since m_P ≥ 1, in particular n_P(A) ≤ v_P(Disc). Magma's `Conductor` at
p = 2 is exactly this Ogg-type expression (`hyplser.m`, `LocalDataWithRegularModel`).

## Level: N(σ) | 𝔏, proved per curve

This is `serre_level.m`. Every step is computed live in the gate.

1. **σ to A[ℓ] to A.** For P ∤ ℓ we have n_P(σ) ≤ n_P(A[ℓ]) ≤ n_P(A).
   - The second inequality: Swan conductors agree, because wild inertia is a pro-p group with
     p ≠ ℓ. The tame part only drops on reduction, since (T_ℓA)^I ⊗ 𝔽_ℓ ↪ A[ℓ]^I.
   - The first inequality: along 0 ⊂ W ⊂ W^⊥ ⊂ A[ℓ], conductors are superadditive. Swan is
     additive, and dim V^I ≤ dim X^I + dim Z^I for 0 → X → V → Z → 0. The characters 1 and χ_ℓ
     contribute 0.
2. **Odd primes.** n_P(A) ≤ v_P(Disc). For all 39 curves the odd part of Disc(C)·O_F equals
   *exactly* the base ideal `kernel_torsion.m` matched at. Over ℚ(√2) that is Hugo's ideal; over
   ℚ(√3) it is the odd part of Magma's `Conductor`. Every v_P(Disc) is 1, except at the norm-17
   prime for 173111.x, where it is 2; there the base also has exponent 2.
3. **The prime 𝔭₂ | 2.**
   - **35 curves have v_{𝔭₂}(Disc) = 0.** The given model has good reduction at 𝔭₂, so n_{𝔭₂}(σ) = 0.
   - **881.x: v_{𝔭₂}(Disc) = 10.** Magma's regular model at 𝔭₂ has 7 components, all of
     multiplicity 1, with self-intersections −2 and −3. All 7 are geometrically irreducible; this
     is checked because Magma's own `Conductor` (v − Σ splitting degrees + 1) equals v − 7 + 1.
     With constant field 𝔽₂ and no E² = −1, there is no exceptional curve, so the model is
     minimal. Hence **n_{𝔭₂}(A) ≤ 10 − 7 + 1 = 4**.
   - **4057.x: v_{𝔭₂}(Disc) = 7.** Same argument with m = 5, so **n_{𝔭₂}(A) ≤ 3**.
   - In both cases the component group is ℤ/ℓ: ℤ/13 for 881.x and ℤ/11 for 4057.x. This is the
     situation where mod-ℓ level lowering removes one unit of the 2-conductor, the
     Mazur-principle / Tamagawa mechanism. It explains why the matches were found at e = 3 and
     e = 2 rather than at Magma's e_max = 4 and 3.
   - We do **not** need to prove that drop. We work at 𝔏 = base·𝔭₂^{e_max}, where N(σ) | 𝔏 is
     proved, and absorb the old forms in the uniqueness step.
4. **ℓ.** ℓ is unramified in F and prime to Disc(C), so A is good at every v | ℓ. The weight
   argument above needs this.

On the potentially-good route suggested in the task: it is not needed, and it does not apply.
The special fibres at 𝔭₂ are reduced, and the graph of their components contains a cycle: 7
components and 7 intersecting pairs for 881, 5 and 6 for 4057. So the Néron model has a toric
part (Raynaud), A does not have potentially good reduction at 𝔭₂, and inertia does not act
through a finite group. Magma's `Conductor` at 2 is an Ogg-formula value computed from the given,
possibly non-minimal, model. By Saito and Liu it is an **upper bound**, which is all we use.
Whether 4 (resp. 3) is the exact value of n_{𝔭₂}(A) is not needed and not proved.

## Uniqueness: one eigensystem at 𝔏, all primes

Write 𝕋 = ℤ_ℓ[T_Q : Q ∤ 𝔏ℓ], the anemic Hecke algebra. Everything below is about its
eigensystems, so U_P for P | 𝔏 and the old forms cause no trouble.

**Lattice.** Magma represents T_Q as `bm·T_big·bmi` (`hecke.m`, `restriction`). Here T_big is
the action on functions on the finite quaternionic set. In weight 2 its entries are
neighbour counts, integers for every Q (`definite.m`, `HeckeOperatorDefiniteBig`). The matrix bm
has rows e_i − (w_i/g)e_k, with w Magma's masses (`Zcomplement`), and bmi is 0/1. In
`InnerProductMatrixBig` (`definite.m`) the mass of class i is (ulcm div u_i), divided by the GCD
of all of them, where u_i is the order of the stabiliser of class i and ulcm is the LCM of the
u_j. In `Zcomplement`, g is the GCD of the w_i when that GCD is one of them, and otherwise
min(w_i), which is itself a mass.
- If ℓ divides no mass, Magma's coordinate lattice Λ = (cusp space) ∩ ℤ_(ℓ)ⁿ is stable under
  **every** T_Q.
- Every prime dividing a mass (or g) divides ulcm, hence some u_j, the order of a finite subgroup
  of B^×/F^×. An element of prime order p there
  generates a CM quadratic extension of F containing a primitive root of unity of order p or 2p.
  So φ(p) | 4, and p ∈ {2, 3, 5}.
- Hence Λ is 𝕋-stable for ℓ ∈ {11, 13}, on every space. `serre_unique.m` also checks it directly
  on each space it builds: the masses, and for dim ≤ 3000 the denominators of bm and bmi.

**Lemma 1 (counting eigensystems).** The ring homomorphisms θ̄ : 𝕋 → 𝔽̄_ℓ with θ̄(T_P) = t_P for
all P ∈ S number at most dim E(𝔏).

*Proof.* 𝕋 = ∏_𝔪 𝕋_𝔪 and Λ = ⊕ Λ_𝔪 with Λ_𝔪 ≠ 0. By Nakayama, Λ_𝔪/ℓ ≠ 0, so it contains a
nonzero vector killed by 𝔪. Over 𝔽̄_ℓ that gives an eigenvector for each θ̄ in the Galois orbit
of 𝔪. Eigenvectors for distinct θ̄ are linearly independent. Those with θ̄(T_P) = t_P lie in
E(𝔏) ⊗ 𝔽̄_ℓ. ∎

**Lemma 2 (old forms).** Let π be cuspidal of conductor 𝔠 | 𝔏 with eigenvalues θ_π. Then the
reduction of π^{K₀(𝔏)} is a subspace of Λ/λ of dimension d(𝔏/𝔠), on which 𝕋 acts by the scalar
θ̄_π.

*Proof.* Take the saturated lattice of π^{K₀(𝔏)} inside Λ ⊗ O. Saturation makes the reduction
injective. 𝕋 acts on π^{K₀(𝔏)} by scalars. ∎

**Criterion (`serre_unique.m`).** Let 𝔏′ = base·𝔭₂^{e′} be the least level in the 2-power tower
with E(𝔏′) ≠ 0. PASS means: dim E(𝔏′) = 1 and dim E(𝔏) = d(𝔏/𝔏′).

**Proof that PASS gives (\*) under (S⁺).**
1. dim E(𝔏′) = 1, and E(𝔏′) is 𝕋(𝔏′)-stable. So the survivor v is an eigenvector of every T_Q,
   Q ∤ 𝔏′ℓ, with eigenvalues c_Q.
2. Deligne–Serre gives a characteristic-0 eigenform h, generating some π of conductor 𝔠 | 𝔏′,
   with θ̄_π = (c_Q).
3. By Lemma 2, π contributes d(𝔏/𝔠) ≥ d(𝔏/𝔏′) dimensions to E(𝔏), all with system θ̄_π.
   Equality dim E(𝔏) = d(𝔏/𝔏′) means E(𝔏) ⊗ 𝔽̄_ℓ is exactly that subspace.
4. By Lemma 1, any θ̄ with S-values t has an eigenvector in E(𝔏) ⊗ 𝔽̄_ℓ, so θ̄ = θ̄_π.
5. Now take g from (S⁺). Its level N(σ) divides 𝔏 (previous section). By Lemma 2 its system
   occurs at 𝔏, and θ̄_g(T_P) = tr σ(Frob_P) = t_P on S. So θ̄_g = θ̄_π.
6. Therefore tr σ(Frob_Q) = a_Q(g) mod λ = c_Q for every Q ∤ 𝔏ℓ. By Chebotarev and
   Brauer–Nesbitt (both sides are 2-dimensional, semisimple, with det χ_ℓ), σ ≅ ρ̄_{h,λ}. ∎

Notes on the criterion:
- **No Sturm bound is needed.** Lemma 1 bounds the number of eigensystems directly by the exact
  eigenspace dimension, on a lattice stable under the whole Hecke algebra. This is why only the
  ~14 fingerprint operators are ever computed.
- **dim G is irrelevant.** The generalized eigenspace dimension G of §4f does not enter. It can
  be > 1, as for 14303.x (5) and 145161.2 (2), without affecting uniqueness. The proof uses the
  exact eigenspace E. E is lattice-dependent, which is why the lattice paragraph is needed.
- **The exponent in step 5.** For the 35 curves with 𝔏 = 𝔏′, a proper divisor N(σ) of 𝔏 would
  give g at least two old copies at 𝔏, and Lemma 2 (one form at a time) makes dim E(𝔏) ≥ 2. For
  881.x and 4057.x (𝔏 ≠ 𝔏′) no such conclusion is drawn. Reductions of distinct congruent forms
  need not be independent in E: 14303.x has dim G = 5 but survivor 1. So a newform new at 𝔏
  congruent to f is not excluded, and nor is N(σ) = 𝔭₂^{e2} with part of the odd level dropped.
  Theorem (*) needs only N(σ) | 𝔏 and does not use the exponent.

## Coverage: 39 of 39

`serre_gate.m` (in `run_tests.sh`) re-proves the level bound for all 39 curves and checks the
Hecke evidence at that level:
- 31 curves were re-run live with `serre_unique.m`, which also checks the lattice; output in
  `evidence/serre/`.
- For the other 8 the criterion is dim E(base) = 1. That is exactly the banked `kernel_torsion.m`
  survivor at exactly this level (`evidence/matches/`). The fingerprint primes there are
  P ∤ 2ℓ·base, and base is the odd support of Disc(C), so they are good primes.

| idx | curve | F | ℓ | N(𝔏) | 2-part bound | dim at 𝔏 | dim E(𝔏′) / dim E(𝔏) / expected | Hecke evidence |
|---|---|---|--:|--:|---|--:|---|---|
| 1, 2 | 881.1, 881.2 | ℚ(√2) | 13 | 14096 | ≤ 4 (reg. model, Φ = ℤ/13) | 881 | 1 (at e′=3) / 2 / 2 | live |
| 3, 4 | 14303.1, .2 | ℚ(√2) | 11 | 14303 | 0 (good at 𝔭₂) | 595 | 1 / 1 / 1 | live |
| 5, 6 | 20447.3, .6 | ℚ(√2) | 11 | 20447 | 0 | 1023 | 1 / 1 / 1 | live |
| 7, 8 | 24889.1, .2 | ℚ(√2) | 13 | 24889 | 0 | 1038 | 1 / 1 / 1 | live |
| 9, 10 | 68193.1, .2 | ℚ(√2) | 11 | 68193 | 0 | 3159 | 1 / 1 / 1 | live |
| 11 | 100489.1 | ℚ(√2) | 13 | 100489 | 0 | 4188 | 1 / 1 / 1 | live |
| 12 | 105121.1 | ℚ(√2) | 11 | 105121 | 0 | 4523 | 1 / 1 / 1 | live |
| 13, 14 | 113609.1, .4 | ℚ(√2) | 13 | 113609 | 0 | 4783 | 1 / 1 / 1 | live |
| 15 | 145161.2 | ℚ(√2) | 13 | 145161 | 0 | 6827 | 1 / 1 / 1 | live |
| 16, 17 | 161089.2, .3 | ℚ(√2) | 11 | 161089 | 0 | 6879 | 1 / 1 / 1 | live |
| 18, 19 | 173111.2, .5 | ℚ(√2) | 13 | 173111 | 0 | 7649 | 1 / 1 / 1 | live |
| 20, 21 | 200273.1, .2 | ℚ(√2) | 11 | 200273 | 0 | 8345 | 1 / 1 / 1 | live |
| 22 | 243049.2 | ℚ(√2) | 13 | 243049 | 0 | 11371 | 1 / 1 / 1 | live |
| 23, 24 | 312769.2, .3 | ℚ(√2) | 11 | 312769 | 0 | 13095 | 1 / 1 / 1 | live |
| 25 | 328329.2 | ℚ(√2) | 13 | 328329 | 0 | 15359 | 1 / 1 / 1 | live |
| 26, 27 | 478593.1, .4 | ℚ(√2) | 11 | 478593 | 0 | 22719 | 1 | banked kernel |
| 28, 29 | 4057.1, .2 | ℚ(√3) | 11 | 32456 | ≤ 3 (reg. model, Φ = ℤ/11) | 4058 | 1 (at e′=2) / 2 / 2 | live |
| 30, 31 | 65209.2, .3 | ℚ(√3) | 13 | 65209 | 0 | 5532 | 1 / 1 / 1 | live |
| 32, 33 | 72649.1, .2 | ℚ(√3) | 13 | 72649 | 0 | 6056 | 1 / 1 / 1 | live |
| 34 | 377233.2 | ℚ(√3) | 11 | 377233 | 0 | 31774 | 1 | banked kernel |
| 35, 36 | 472993.1, .2 | ℚ(√3) | 11 | 472993 | 0 | 39418 | 1 | banked kernel |
| 37 | 569399.3 | ℚ(√3) | 13 | 569399 | 0 | 47728 | 1 | banked kernel (Magma #110 patch) |
| 38, 39 | 785473.12, .5 | ℚ(√3) | 11 | 785473 | 0 | 76606 | 1 | banked kernel (Magma #110 patch) |

Every curve has the wrong-fingerprint control 0 at 𝔏. The proof does not use the control.

**Uncovered: none.** The level for 881.x and 4057.x was raised from the match level to the
provable 𝔏 = match·𝔭₂. That cost seconds and minutes respectively: dim 881 and 4058.

## Where this can fail, honestly

- **Cited theorems.** The statements above for (S) ⇒ (S⁺), Saito, Liu and Casselman are from
  memory and not checked against the papers. The most delicate is the level-and-character step
  over an even-degree field. Jarvis 1999 is for odd degree only, which is why it is not cited.
  Before this goes in a paper, someone should pin down the exact theorem numbers and hypotheses.
- **Trust in Magma.** We rely on:
  - the Hecke matrices of the definite method;
  - for 881.x and 4057.x, `RegularModel` and `IntersectionMatrix` at 𝔭₂ (component count and
    self-intersections);
  - for idx 37–39, the patched V2.29-9 build of `results_torsion_hmf.md` §4d.
- **Banked survivors for 8 curves (idx 26, 27, 34–39).** They come from the earlier `kernel_torsion.m` runs, not
  from `serre_unique.m`. The computation is the same, but the explicit lattice check was not run
  on those spaces; the structural argument (masses only divisible by 2, 3, 5) covers it.
  Re-running them live costs, by the measured `kernel_torsion.m` times:

  | idx | dim | time | memory |
  |---|--:|---|---|
  | 26–27 | 22719 | ~1.5 h each on the original host; ~0.5–1 h here | ~45 GB peak (extrapolated from 21 GB at dim 15359), too close to this 48 GB machine |
  | 34 | 31774 | 3.4 h | |
  | 35–36 | 39418 | 6.1 h each | |
  | 37 | 47728 | 10.5 h | |
  | 38–39 | 76606 | ~36–38 h each | ~400 GB, one at a time |

  None of this is needed for the argument.
- **A rigour gap only at the level of Magma's internals.** Lattice stability is argued from
  Magma's source (`definite.m`, `hecke.m`), version V2.30-1, read for this note. The checks in
  `serre_unique.m` access the internal attributes `InnerProductBig`, `basis_matrix` and
  `basis_matrix_inv`.
