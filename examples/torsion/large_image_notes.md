# Large image of σ, with no GRH (`large_image.m`)

**Claim.** For each of the 39 torsion curves, the image `G = σ(G_F)` of the 2-dimensional
mod-ℓ representation σ contains `SL₂(F_ℓ)`. In fact `G = GL₂(F_ℓ)`. σ is also not
isomorphic to any of its quadratic twists `σ ⊗ ε` with `ε ≠ 1`.

Every step is a finite computation (Frobenius witnesses, ray class groups) plus a cited theorem.
GRH and effective Chebotarev are not used. Script: `examples/torsion/large_image.m`.
Output: `evidence/image/large_image.txt`. It runs over all 39 curves in about 6 s.

## Inputs (premises, not proved by the script)

- **(H)** `A[ℓ]^ss ≅ 1 ⊕ χ_ℓ ⊕ σ` with `σ` 2-dimensional over `F_ℓ`. This comes from the
  dataset's F-rational ℓ-torsion point on `A = Jac(C)`: it gives the factor `1`, and the Weil
  pairing `A[ℓ] ≅ A[ℓ]^∨(1)` gives `χ_ℓ`. Then `det σ = χ_ℓ² / χ_ℓ = χ_ℓ`. For a prime P of good
  reduction with `P ∤ ℓ`, this yields `tr σ(Frob_P) = t_P := a_P − 1 − N(P)` and
  `det σ(Frob_P) = N(P)`. The script does not prove that the torsion point exists. As a
  consistency check it verifies that the Frobenius quartic mod ℓ equals
  `(T−1)(T−N)(T² − t_P T + N)` exactly at every prime it uses.
  Below, σ means the semisimple 2-dimensional piece. Once σ is shown irreducible, any
  non-semisimple subquotient model of it coincides with σ.
- **Good primes.** "Good" means `P ∤ 2ℓ·Disc(C)`, where `Disc(C)` is the discriminant of the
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

Only premise **(H)**, the existence of the F-rational ℓ-torsion point that defines σ. It belongs
to the dataset and is not re-proved here. Everything downstream of (H) is unconditional.
