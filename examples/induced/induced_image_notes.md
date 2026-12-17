# Image of ρ̄_f for the induced examples idx 33 and idx 5, with no GRH (`induced_image.m`)

Script: `examples/induced/induced_image.m` (about 30 s, gate sentinel `INDUCED-IMAGE: ALL PASS (2/2)`).
Output: `evidence/image/induced_image.txt`.

This replaces the "transvection" arguments of `goal2_image.m`, `goal2_step3.m` and
`goal2_mod5_idx5.m`. Those took a Frobenius with `tr² = 4·det, tr ≠ 0` to be a transvection,
but a scalar matrix has the same characteristic polynomial, so the claims were unproved
(`notes/claims_audit.md`, idx-33 §3.2 row and idx-5 row). The argument below uses no
transvection. Its witnesses all have `t² ≠ 4N`, except the trivial `u = 4` values, which are
never used.

## The representations

Both are residual representations of a Hilbert newform, not of a curve.

| | idx 33 | idx 5 |
|---|---|---|
| F | `Q(√10)`, `w = √10` | `Q(√2)`, `w = √2` |
| p | 7 (inert in F) | 5 (inert in F) |
| level 𝔫 | `(2,w)²·(3,w+4)·(5,w)³`, norm 1500 | `(w)³·(5)²`, norm 5000 |
| f | orbit 10 of `NewformDecomposition(NewSubspace(HilbertCuspForms(F, 𝔫, [2,2])))` | orbit 6 of the same at its level (LMFDB `2.2.8.1-5000.1-j`) |
| Hecke field E | degree 18 (polynomial printed in the output) | `Q(e)`, `e² + 2e − 2 = 0`, so `E = Q(√3)` |
| λ | `(7, e + 3)`: `7 = λ·λ'` with residue degrees 2 and 16, so λ is **the unique prime of E above 7 with residue field F₄₉** | `(5)`, inert in E, residue field `F₂₅` |
| σ̄ | `ρ̄_{f,λ} : G_F → GL₂(F₄₉)` | `ρ̄_{f,λ} : G_F → GL₂(F₂₅)` |

Here `σ̄` is the semisimplified reduction of the λ-adic representation of f. For a prime P of
F with `P ∤ p𝔫`, σ̄ is unramified at P and

`char poly σ̄(Frob_P) = x² − (a_P(f) mod λ)·x + N(P)`,

so `det σ̄ = χ_p`, the mod-p cyclotomic character, in this normalisation. (The `.tex` writes
`ε⁻¹` with its own Frobenius convention. The kernel is `G_{F(ζ_p)}` either way.) This is the
standard construction for Hilbert newforms of parallel weight 2 (Carayol, Taylor,
Blasius–Rogawski). `a_P(f)` is the **exact** Hecke eigenvalue in E, as computed by Magma's
definite-quaternion (Jacquet–Langlands) algorithm. It is coerced into `O_E`, so it is checked
to be integral, and then reduced by `O_E → O_E/λ`. Nothing is read off the curve.

**Which λ.** The trace-agreement scripts (`goal2_grh.m`, `goal2_mod5_idx5.m`) take "the first
prime above p with residue degree 2" (idx 33) or "the prime above 5" (idx 5). For both examples
this prime is unique. `induced_image.m` also checks that it is the λ for which
`a_P + a_P' ≡ a_ℓ(A) (mod λ)` at every split `ℓ ≤ 400` (34/34 and 35/35 primes). This only
identifies λ. It is not used in the proof. The residue-degree-16 prime of idx 33 does not
match A and is skipped.

**Which primes are good.** Exactly those P with `P ∤ p𝔫`. In particular, for idx 33 the
prime `(3, w+2)` is good for σ̄, because only `(3, w+4)` divides 𝔫, even though 3 is bad for
the curve. The idx-33 witnesses SPL, EXC and DET use this prime.

## What is proven

**Theorem (idx 33).** Let `G = σ̄(G_F) ⊂ GL₂(F₄₉)`. Then

1. `G ⊇ SL₂(F₄₉)`, and `G = {g ∈ GL₂(F₄₉) : det g ∈ F₇^×}`. Hence
   `σ̄(G_{F(ζ₇)}) = SL₂(F₄₉)`.
2. `Proj σ̄^τ ≇ Proj σ̄`, where τ generates `Gal(F/Q)`.
3. Consequently `σ̄` is absolutely irreducible, `σ̄ ≇ σ̄^τ`, and `Ind_{G_F}^{G_Q} σ̄` is
   absolutely irreducible (Mackey).

**Theorem (idx 5).** The same statements hold with `F₄₉, F₇, ζ₇` replaced by
`F₂₅, F₅, ζ₅`.

Items 1 and 2 are exactly the hypotheses on `r = σ̄` that `modularity_idx33.tex`, Lemma
`lem:image`, feeds into BCGP Lemma 7.5.22: `r|G_{K(ζ_p)}` has image `SL₂(k)`, and
`Proj r^τ ≇ Proj r`. For idx 5 no lifting theorem is applied, because A is bad at 5. The
statement is the "Step 1" image claim of `goal2_mod5_notes.md`, now proved for `ρ̄_f`.

## The argument

Write `k = F_{p²}`, `q = p²`, and `G = σ̄(G_F) ⊂ GL₂(k)`.

**Reduction to SL₂.** `det σ̄` takes values in `F_p^×`, and every element of `F_p^×` is a
square in `F_{p²}`. So for each good P, `g = σ̄(Frob_P) ∈ G` gives `s = g/√N(P) ∈ SL₂(k)`. This
s lies in `G̃ := (k^×·G) ∩ SL₂(k)` and has `tr(s)² = u_P := a_P²/N(P)` (computed in k).

**(MAX) No maximal subgroup.** Magma's `MaximalSubgroups(SL(2, k))` gives 7 classes for
`q = 49` and 5 for `q = 25`. These are the classes Dickson's list predicts:

- q = 49: Borel (2352), N(split Cartan) (96), N(nonsplit Cartan) (100), two classes of
  `SL₂(F₇).2` (672), and two classes of `2.A₅` (120);
- q = 25: Borel (600), N(split Cartan) (48), N(nonsplit Cartan) (52), and two classes of
  `SL₂(F₅).2` (240). Here `2.A₄`, `2.S₄` and `2.A₅ = SL₂(F₅)` are not maximal.

For each class M the script finds a good P such that `u_P ≠ tr(m)²` for every `m ∈ M`. The trace
is a class function, so this is checked on class representatives. Since u is conjugation
invariant, `G̃` lies in no conjugate of any maximal subgroup, so `G̃ = SL₂(k)`.

**From G̃ to G.** `k^×·G ⊇ SL₂(k)`. Scalars are central, so
`G ⊇ [G, G] = [k^×G, k^×G] ⊇ [SL₂(k), SL₂(k)] = SL₂(k)`. The last equality holds because
`SL₂(F_q)` is perfect for `q ≥ 4`.

**(DET)** A good P with `N(P)` generating `F_p^×`. This gives `det G = F_p^×`, which also
follows from `F ∩ Q(ζ_p) = Q`. Hence `G = {g : det g ∈ F_p^×}`, and
`σ̄(G_{F(ζ_p)}) = G ∩ SL₂(k) = SL₂(k)`.

**(TAU)** A rational prime `ℓ = PP'` split in F, with P and P' good and
`a_{P'} ∉ {±a_P} (mod λ)`. Suppose `Proj σ̄^τ ≅ Proj σ̄`. Since σ̄ is absolutely irreducible,
Schur gives `σ̄^τ ≅ σ̄ ⊗ χ` for a character χ. Comparing determinants (χ_p is restricted from
`G_Q`, so it is τ-invariant) gives `χ² = 1`. χ is unramified at P: on `I_P`, `σ̄ ⊗ χ` is
`χ·1`, while `σ̄^τ` is trivial there. Since `σ̄^τ(Frob_P)` is conjugate to `σ̄(Frob_{P'})`,
we get `a_{P'} = χ(Frob_P)·a_P = ±a_P`, a contradiction. The witnesses are `ℓ = 13` (idx 33)
and `ℓ = 7` (idx 5).

**Dickson-style witnesses.** The script also prints the human-readable form of (MAX). These
witnesses are not needed for the proof, but they explain why each maximal class falls:

- **IRR** — t ≠ 0 and `t² − 4N` is a nonsquare in k. Such an element has no eigenvalue in k,
  so it lies in no Borel. Since `t ≠ 0` it is also not in `N(C_s)`: elements of `C_s` have
  eigenvalues in k, and elements of `N(C_s) ∖ C_s` have trace 0.
- **SPL** — t ≠ 0 and `t² − 4N` a nonzero square. The element is non-scalar with eigenvalues
  in k, so it is not in `C_ns`, whose non-scalar elements have conjugate eigenvalues outside k.
  Since `t ≠ 0` it is also not in `N(C_ns) ∖ C_ns`. So it is not in `N(C_ns)`.
- **EXC** — `t² ≠ 4N` and the eigenvalue ratio has order ≥ 6. This rules out `2.A₄`, `2.S₄`
  and `2.A₅`, whose projective orders are at most 5.
- **SUB** — `u = t²/N ∉ F_p`. For every element of `k^×·GL₂(F_p)`, `u ∈ F_p`.

**The dihedral case needs no quadratic characters.** IRR and SPL together exclude both Cartan
normalisers, so the ray-class-group enumeration of `examples/torsion/large_image.m` is not
needed. That enumeration also proves σ ≇ σ ⊗ ε for every quadratic ε, which the downstream
arguments here do not use. So no ramification modulus enters, and there is no need to bound
the conductor of σ̄ at 2, 3 or p.

**About ℓ = 5.** Here the field is `F₂₅`, not `F₅`. The groups that could hide the image are
the subfield groups `SL₂(F₅).2`, with projective image `PGL₂(F₅) ≅ S₅ ⊃ A₅ ≅ PSL₂(F₅)`. They
are excluded by SUB (`u = 4k.1+2 ∉ F₅` at the prime of norm 7), not by a projective order.
The projective-order test is only used against `2.A₄`, `2.S₄`, `2.A₅` at `q = 49`. Even
there, (MAX) is the actual proof.

## Inputs taken on trust

1. Existence of `ρ_{f,λ}` with the stated characteristic polynomials at `P ∤ p𝔫`, unramified
   there, with `det = χ_p`. This is standard for parallel weight 2 and trivial character.
2. Correctness of Magma's Hecke eigenvalues (`HeckeEigenvalue` on the definite quaternionic
   space) and of `MaximalSubgroups(SL(2, q))`. The latter agrees with Dickson's list above.
3. The orbit index (10, resp. 6) is the same expression as in `goal2_grh.m` and
   `goal2_mod5_idx5.m`, run in the same Magma. The (LAM) check confirms that the chosen
   (f, λ) is the one whose traces match A at small primes. The Hecke-field degrees are
   asserted (18, resp. 2).

## What is not proven (unchanged by this script)

- **Anything about σ_A or A[p] itself.** The old scripts derived their images from A's
  L-polynomials, through a 2-dimensional `σ_A` that exists only if `A[p]|G_F` is reducible.
  That is not proven, since the inert-prime `a_ℓ ≡ 0` checks are finite. All statements about
  A's residual image, including "`ρ̄_{A,7}` is absolutely irreducible", hold only **under** the
  residual isomorphism `A[p] ⊗ k ≅ Ind σ̄`, by transport from the theorem above. That
  isomorphism is still only verified at good `ℓ < 10⁴` (idx 33) and `ℓ < 12000` (idx 5).
- idx 33, the `F₄₉`-vs-`F₇` point of Rem. `rem:F49` (vast/tidy for `ρ̄_{A,7}` valued in
  `GSp₄(F₇)`). This is not addressed here.
- idx 5: no lifting route (A is bad at 5). The image theorem is a standalone statement.
