# Large image of σ, with no GRH (`large_image.m`)

**Claim.** For each of the 39 torsion curves, the image `G = σ(G_F)` of the 2-dimensional
mod-ℓ representation σ contains `SL₂(F_ℓ)`. In fact `G = GL₂(F_ℓ)`. σ is also not
isomorphic to any of its quadratic twists `σ ⊗ ε` with `ε ≠ 1`.

Every step is a finite computation (Frobenius witnesses, ray class groups, and an explicit
rational ℓ-torsion point) plus a cited theorem. GRH and effective Chebotarev are not used.
Scripts: `examples/torsion/large_image.m` and `examples/torsion/torsion_points.m`, for premise
(H). Outputs: `evidence/image/large_image.txt` and `evidence/image/torsion_points.txt`.
Together they run over all 39 curves in about 7 s.

## Premise (H), now a theorem (`torsion_points.m`)

- **(H)** `A[ℓ]^ss ≅ 1 ⊕ χ_ℓ ⊕ σ` with `σ` 2-dimensional over `F_ℓ` and `det σ = χ_ℓ`. For a
  prime P of good reduction with `P ∤ ℓ` this gives `tr σ(Frob_P) = t_P := a_P − 1 − N(P)` and
  `det σ(Frob_P) = N(P)` (mod ℓ). `large_image.m` uses (H) only through these two formulas. As
  a consistency check it also verifies that the Frobenius quartic mod ℓ equals
  `(T−1)(T−N)(T² − t_P T + N)` at every prime it uses.

**The torsion point.** For each of the 39 curves, `examples/torsion/torsion_points.m` rebuilds
an explicit F-rational divisor class `D ∈ J(F)`, `J = A = Jac(C)`, from
`examples/torsion/torsion_points_data.m`. It then checks `D ≠ 0` and `ℓ·D = 0` by exact
divisor-class arithmetic over F. No floating point is used and nothing is reduced mod a prime.
Because ℓ is prime, D has exact order ℓ. Status: **39/39 verified**, in well under a second.
Output: `evidence/image/torsion_points.txt`. The data was found by
`examples/torsion/find_torsion_points.m`.

- 37 curves: `D = [P − Q]` for two F-rational points P, Q of C of small height. In 13 cases
  P and Q are the two points at infinity. In 20 cases exactly one of them is at infinity, and in
  4 cases neither is.
- 200273.1 and 200273.2 have no F-rational point with `x = (u + v√2)/den`, `|u|,|v| ≤ 40`,
  `den ≤ 6`, and none at infinity. For these, `D = [E − D_∞]`, where E is the degree-2 divisor
  `u(x) = 0, y = v(x)` of a pair of conjugate points over a quadratic extension of F, and `D_∞`
  is the divisor of poles of x. The Mumford pairs are
  `(x² − (√2+1)x + 1, −(3√2+7)x + 2√2+3)` and `(x² + (√2−1)x + 1, 4x + √2−2)`.

So every curve has a rational ℓ-torsion point. The trivial character is a **sub**
representation in all 39 cases, and the dual case (μ_ℓ as the sub, with no rational ℓ-torsion
point) does not arise. That case would be handled by the same argument with the roles of W and
`V/W^⊥` swapped.

**Deduction of (H).** Let `V = A[ℓ]`, a 4-dimensional `F_ℓ[G_F]`-module. Let
`e : V × V → μ_ℓ` be the Weil pairing of the principal polarisation (the theta divisor of C).
It is nondegenerate, alternating and Galois-equivariant: `e(gx, gy) = g·e(x, y)`. Let
`W = ⟨D⟩ ≅ Z/ℓ`, which has trivial Galois action because D is F-rational.

1. `W^⊥ = {x : e(x, D) = 1}` is 3-dimensional, because e is nondegenerate. It is Galois-stable,
   since `e(gx, D) = e(gx, gD) = g·e(x, D)`. It contains W, since e is alternating.
2. `V/W^⊥ ≅ μ_ℓ`. The map `x ↦ e(x, D)` is Galois-equivariant (same identity as in 1), its
   kernel is `W^⊥`, and it is onto μ_ℓ by dimension count. So G_F acts on `V/W^⊥` by `χ_ℓ`.
3. `M = W^⊥/W` is 2-dimensional, and e descends to it. For `x, y ∈ W^⊥` and `w, w' ∈ W`,
   `e(x+w, y+w') = e(x, y)`, since every cross term involves W against `W^⊥`, and
   `e(w, w') = 1`. The radical of `e|W^⊥` is `W^⊥ ∩ (W^⊥)^⊥ = W^⊥ ∩ W = W`, so the
   descended pairing on M is nondegenerate. A nondegenerate alternating form on a 2-dimensional
   space satisfies `e(gx, gy) = det(g|M)·e(x, y)`. Equivariance gives
   `e(gx, gy) = χ_ℓ(g)·e(x, y)`. Hence `det(M) = χ_ℓ`.

The filtration `0 ⊂ W ⊂ W^⊥ ⊂ V` has graded pieces `1, M, χ_ℓ`. By Jordan–Hölder,
`V^ss ≅ 1 ⊕ χ_ℓ ⊕ M^ss`. Set `σ = M`. Step 1 below shows that σ is irreducible, so `M = M^ss`.
Until then, statements about σ use only traces and determinants, and these see only `M^ss`.

**Trace formula.** Let P be a prime of good reduction, `P ∤ ℓ`, `q = N(P)`. Reduction
`A[ℓ] → Ã_P[ℓ]` is an isomorphism of `G_{F_P}`-modules, and σ is unramified at P. `Frob_P`
(arithmetic) acts on `Ã_P[ℓ]` as the Frobenius endomorphism π. The characteristic polynomial
of π is `T⁴ − a_P T³ + … + q²`, the reverse of `L_P(X) = 1 − a_P X + …`, and it has
`a_P = q + 1 − #C(F_q)`. The characteristic polynomial is multiplicative along the filtration,
and `χ_ℓ(Frob_P) = q mod ℓ` (Frob_P acts on μ_ℓ by `ζ ↦ ζ^q`). So, mod ℓ,

`T⁴ − a_P T³ + … ≡ (T − 1)(T − q)(T² − tr σ(Frob_P) T + det σ(Frob_P))`.

The determinant is `χ_ℓ(Frob_P) = q`, and comparing `T³` coefficients gives
`a_P ≡ 1 + q + tr σ(Frob_P)`. So `tr σ(Frob_P) = a_P − 1 − q = −#C(F_q)`, which is exactly the
`t_P` used by `large_image.m`. The full factorisation is the one `validate.m` and
`large_image.m` check numerically. It is now a consequence of the theorem rather than evidence
for the premise.

## Good primes

"Good" means `P ∤ 2ℓ·Disc(C)`, where `Disc(C)` is the discriminant of the
given model. At such a P the model reduces to a smooth genus-2 curve (the script also asserts
this). So A has good reduction at P, and σ is unramified at P by Néron–Ogg–Shafarevich. No
conductor computation is used, and the bad set is a superset of the true one. A superset is
harmless: it only adds characters to exclude in step 2.

## Step 1: σ is absolutely irreducible

(a) **Witness.** A good P where `x² − t_P x + N(P)` is irreducible over `F_ℓ`. Every element of
a Borel subgroup of `GL₂(F_ℓ)` has its eigenvalues in `F_ℓ`. So G lies in no Borel subgroup,
and σ is irreducible over `F_ℓ`. This also excludes a split Cartan subgroup and scalar G.

(b) **No computation needed.** Suppose σ is irreducible over `F_ℓ` but reducible over `F̄_ℓ`.
By Schur, `End_G(F_ℓ²)` is a finite field, which here must be `F_{ℓ²}`. So G is abelian and lies
in a non-split Cartan subgroup `C_ns ≅ F_{ℓ²}^×`. Now let `c` be a complex conjugation; F is
real, so c exists. Then `σ(c)² = 1` and `det σ(c) = χ_ℓ(c) = −1`. In the cyclic group
`F_{ℓ²}^×` the only solutions of `x² = 1` are `±1`, and both have determinant 1. This is a
contradiction.

So a single irreducible characteristic polynomial is **not** enough on its own: it excludes
reducibility over `F_ℓ` but not the non-split-Cartan case. Complex conjugation supplies the
rest. This replaces the task's suggested route of bounding the conductors of `ψ₁, ψ₂` and
enumerating characters. That route is no longer needed: no ramification analysis at 2, 3 or ℓ
(Raynaud / Fontaine–Laffaille) enters step 1.

## Step 2: not dihedral (and not isomorphic to a quadratic twist)

Suppose `G ⊂ N(C)` for a Cartan subgroup C, with `G ⊄ C`. Then
`ε : G_F → G/(G∩C) ≅ {±1}` is a nontrivial quadratic character, and every
`g ∈ N(C) \ C` has trace 0. The reason: `g²` is scalar and g is not, so the minimal
polynomial of g is `x² − λ`. Hence `ε(Frob_P) = −1` forces `t_P = 0`.

**Lemma B (which ε can occur).** ε factors through σ, so ε is unramified at every good P.
Its local conductor exponent is bounded as follows.

- At odd P it is at most 1. A quadratic character kills the pro-p group `U¹`, with p odd.
- At `P | 2` it is at most `2e(P/2) + 1`. By Hensel's lemma, `1 + z` with `v(z) ≥ 2e+1` is a
  square, so `U^{(2e+1)} ⊂ (F_P^×)²`.

Hence ε is a character of the ray class group `Cl_m`, where

`m = ∏_{P|2} P^{2e+1} · ∏_{P | ℓ·Disc(C), P odd} P · ∞₁∞₂`.

In particular no wild analysis at 3 and no Raynaud bound at ℓ is needed: ℓ is simply allowed to
ramify.

The script computes `Cl_m / 2 ≅ (Z/2)^r`, with r between 5 and 9. For each of the `2^r − 1`
nontrivial characters it exhibits a good P with `ε(Frob_P) = −1` and `t_P ≠ 0`. Here
`ε(Frob_P)` is the character evaluated on the class of P, by the Artin map.

The character machinery was sanity-checked on known Kummer characters `F(√α)`, for example
`α = −1, 1+√2, 13`. Each matches exactly one character of `Cl_m/2`. `√3` correctly matches none
when `(√3) ∤ m`.

**Twists.** Suppose `σ ≅ σ ⊗ ψ`. Then `det` forces `ψ² = 1`. If ψ were ramified at a good P,
then `σ|I_P = 1` but `(σ⊗ψ)|I_P = ψ|I_P ≠ 1`. So ψ is in the same list. The same witness gives
`tr(σ⊗ψ)(Frob_P) = −t_P ≠ t_P`, since ℓ is odd. So the step-2 witnesses also prove that σ is
not isomorphic to any nontrivial quadratic twist, which the Goursat reduction needs.

## Step 3: not exceptional

**Witness.** A good P with `t_P² ≠ 4N(P)`. Then `σ(Frob_P)` is semisimple with distinct
eigenvalues α, β, and its order in `PGL₂` equals `ord(α/β)` in `F_{ℓ²}^×`. Equivalently, it is
determined by `u = t²/N`. The script requires this order to be at least 6. Elements of
`A₄, S₄, A₅` have orders in `{1, 2, 3, 4, 5}`.

Witnesses with `t² = 4N` are never used: there the order (1 or ℓ) cannot be read off the
characteristic polynomial.

## Step 4: Dickson (Serre 1972, Invent. Math. 15, §2)

We use two results:

- **Prop. 15.** If `G ⊂ GL₂(F_ℓ)` and `ℓ | #G`, then either `G ⊇ SL₂(F_ℓ)` or G is contained
  in a Borel subgroup.
- **Prop. 16.** If `ℓ ∤ #G` and H is the image of G in `PGL₂(F_ℓ)`, then H is cyclic, dihedral,
  or `≅ A₄, S₄, A₅`.

I could not open the original paper. The wording and numbering above were checked against a
secondary citation: Țurcaș, arXiv:2612.13015, proof of Lemma 5.1.

The two refinements we also use are elementary.

- **H cyclic ⇒ G lies in a Cartan subgroup.** If H is trivial, G is scalar. Otherwise take g
  mapping to a generator of H. It is semisimple, since its order is prime to ℓ, and not scalar.
  So `G ⊂ ⟨scalars, g⟩ ⊂ Z(g) = F_ℓ[g]^×`, which is a Cartan subgroup.
- **H dihedral, not cyclic ⇒ `G ⊂ N(C)` and `G ⊄ C`.** Take a cyclic subgroup `H₀` of index 2
  in H (any one if `H ≅ V₄`). Its preimage `G₀` lies in `C = F_ℓ[g]^×`, as above. G normalises
  `F_ℓ[G₀] = F_ℓ[g]`, hence normalises C. Finally `G ⊄ C`, because the image of C in `PGL₂` is
  cyclic.

**Conclusion.**

- If `ℓ | #G`: by Prop. 15, G is either in a Borel subgroup (excluded by step 1a) or contains
  `SL₂`.
- If `ℓ ∤ #G`, each case of Prop. 16 is excluded:
  - cyclic: by 1a (split Cartan) and 1b (non-split Cartan);
  - dihedral: by step 2;
  - exceptional: by step 3.

So `G ⊇ SL₂(F_ℓ)`. Since `det G = χ_ℓ(G_F)`, we get
`G = {g ∈ GL₂(F_ℓ) : det g ∈ χ_ℓ(G_F)}`. The script also exhibits a P with `N(P)` generating
`F_ℓ^×`, so `χ_ℓ` is onto. This is also clear a priori, because `F ∩ Q(ζ_ℓ) = Q`. Hence
`G = GL₂(F_ℓ)`.

The task's "projective image ⊇ PSL₂ ⇒ G ⊇ SL₂" is not needed as a separate lemma, because
Prop. 15 is applied to G directly. (It is true anyway: if `H ⊇ PSL₂` then `Z·G ⊇ SL₂` with Z the scalars, so `G ⊇ [G, G] = [Z·G, Z·G] ⊇ [SL₂, SL₂] = SL₂`, using that `SL₂(F_ℓ)` is perfect for `ℓ ≥ 5`.)

## What remains conditional

Nothing. Premise (H) used to be the dataset's unproved claim. It is now proved by the explicit
ℓ-torsion points of `torsion_points.m`, together with the Weil-pairing argument above. The proof
of `G = GL₂(F_ℓ)` for all 39 curves is unconditional. It uses no GRH and no unproved input:
`torsion_points.m` gives (H), and `large_image.m` gives steps 1–4.
