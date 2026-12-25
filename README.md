# HM-genus2

Reconstruct a genus-2 curve from a point parametrizing an abelian surface via the
**Horrocks–Mumford (HM) bundle**, using [Magma](http://magma.maths.usyd.edu.au/).

Given `x ∈ P³` (a section of the HM bundle), the pipeline recovers a genus-2 curve
`C/ℚ` whose Jacobian is linked to the HM surface `A_x` by a **rational cyclic
5-isogeny**:

```
x ∈ P³  ──HMSurface──►   A_x ⊂ P⁴   (smooth, degree 10, (1,5)-polarized)
        ──x_to_tau──►    period matrix τ ∈ H₂   (numeric inversion of the theta map)
        ──Genus2Curve──► genus-2 curve C/ℚ  with a rational 5-isogeny on Jac(C)
```

## Mathematical sketch

- The **Horrocks–Mumford bundle** `F` on `P⁴` has `h⁰(F)=4`; a section
  `s = Σ xᵢ·secᵢ` (`x ∈ P³`) cuts out a `(1,5)`-polarized abelian surface
  `A_x ⊂ P⁴` of degree 10.
- `A_τ = ℂ²/(τℤ² + diag(1,5)ℤ²)` embeds in `P⁴` by the five `(1,5)` theta
  functions. The forward map is transcendental with no closed form, so `x → τ`
  is solved **numerically**: a point `z ∈ A_τ` maps to a point that must satisfy
  the defining quintics of `A_x`, giving a residual `q(Θ(z))` minimized over the
  three entries of `τ`.
- The principally polarized `[τ | I]` is `5`-isogenous to `A_x`; its Jacobian is
  the reconstructed curve. The curve is recovered from its (rational) **absolute
  Igusa invariants**.

## Repository layout

The repository supports a paper with three sources of examples of 2-dimensional mod-ℓ
Galois representations of real quadratic fields, each matched to Hilbert modular forms.

```
src/                 the library: HM (1,5) and Gross–Popescu (1,11) pipelines, reduction, heights
tests/               pipeline tests (x ∈ P³ → curve; (1,11) pipeline; number-field example)
examples/siegel/     source 1: curves from points of the (1,5) and (1,11) Siegel moduli spaces,
                     and the mod-11 analysis of Curve A
examples/induced/    source 2: genus-2 curves over Q with A[p] induced from F = Q(√d)
                     (Goal 1 matching; Goal 2 modularity of idx 33; the mod-5 idx-5 example)
examples/torsion/    source 3: the 39 Nartz curves with A[ℓ]^ss = 1 + χ_ℓ + σ
evidence/            banked outputs of the torsion matches and certificates, self-checked
scratch/             exploratory, superseded and diagnostic scripts, kept for the record
magma110_patch/      workaround for Magma issue #110, needed for the three largest Q(√3) spaces
```

**Run everything from the repository root** (`magma examples/torsion/validate.m`, not
`cd examples/torsion && magma validate.m`): scripts load their data and import `src/` by
paths relative to the root. Run outputs are written to the root and are git-ignored.

`./run_tests.sh` is the test gate; see its header, and `CLAUDE.md` for why it checks
sentinels rather than exit codes.

## Where each result is proved

The paper column is filled in once the paper's numbering settles.

| Result | Script(s) | Output / evidence | Paper |
|---|---|---|---|
| **Source 1 — Siegel moduli** | | | |
| `x ∈ P³` gives a curve whose Jacobian has a rational cyclic 5-isogeny | `src/Genus2Curve.m` | `tests/test.m` (gate) | |
| (1,11) Gross–Popescu pipeline | `src/GP11Curve.m` | `tests/test_gp11.m` | Curve 1 over Q(ζ7)^+: invariants match the banked survivor, F_11 root of L_P mod 11 at 22/22 primes (~10 min, not gated) |
| `Q(√2)` (1,5) survivors and their Frobenius data | `examples/siegel/search_quadratic*.m`, `analyze_survivors.m`, `data_qsqrt2.m` | `examples/siegel/data_qsqrt2.txt` | |
| `Q(√5)` (1,11) Curve A | `examples/siegel/search_qsqrt5_gp11*.m`, `verify_curveA.m`, `data_qsqrt5_gp11.m` | `examples/siegel/results_gp11.md` | |
| (1,7) Manolache–Schreyer pipeline: `t ∈ P³` gives a curve with `A[7]^ss ⊇ 1 + χ₇` | `src/MS7.m`, `InversionMS7.m`, `MS7Curve.m` | `tests/test_ms7.m` (gate) | |
| (1,11) search over cubic and biquadratic `K`: two curves over `Q(ζ₇)⁺` with `A[11]^ss = 1 + χ₁₁ + σ`; for the first, `σ` is ramified at five odd primes (level too large to match) | `examples/siegel/search_gp11_field.m`, `sigma_level_gp11.m`, `src/GP11Level.m` | `examples/siegel/survivors_cubic7_gp11.m` | |
| Mod-11 representations of Curve A | see `examples/siegel/results_mod11_serre.md` | `*_out.txt` next to each script | |
| Curve A: `A[11]^ss = χ₋₁ + χ₋₁χ₁₁ + ρ` on `A_true`, `ρ ≅ ρ̄_g ⊗ χ₋₁` at 146 primes (corrects the two-irreducible-pieces claim) | `examples/siegel/curveA_structure.m`, `curveA_true_model.m` | gate | |
| Curve A in theorem (*): `A' = A_true ⊗ χ₋₁` has conductor `𝔭` and a `K`-rational point of order 11; `σ'` has image `GL₂(F₁₁)` and a unique eigensystem in `S₂(𝔭)`, so if `σ'` is modular then `σ' ≅ ρ̄_g` | `examples/siegel/curveA_level.m`, `curveA_torsion_point.m`, `curveA_serre.m` | gate | |
| **Source 2 — induced from `F`** | | | |
| Screen for `A[p] ≅ Ind σ` over real quadratic `F` (no mod-p-only example found) | `examples/induced/screen_induced_F.m`, `search_small_F.py` | control: `screen_F_control.m` | |
| Goal 1: 25 of 75 entries matched to Hilbert newforms | `examples/induced/kernel_sweep.m`, `goal1_sweep.m` | `kernel_sweep_out.txt`, `goal1_results.txt` | |
| idx 33: `A[7]` induced and irreducible | `examples/induced/goal2_image.m` | `goal2_image_out.txt` | |
| idx 33: images contain `SL₂(F₄₉)` | `examples/induced/goal2_step3.m` | `goal2_step3_out.txt` | |
| idx 33: `σ_A = ρ̄_f` over `F` | `examples/induced/goal2_step2.m`, `weilres_qsqrt10_c.m` | `goal2_step2_out.txt`, `weilres_qsqrt10_c_out.txt` | |
| idx 33: `A[7] ≅ Ind ρ̄_f` (GRH) | `examples/induced/goal2_grh.m` | `goal2_grh_out.txt` | |
| idx 5 (mod 5): trace certificate (GRH) | `examples/induced/goal2_mod5_idx5.m`, `goal2_mod5_idx5_cert2.m` | `goal2_mod5_idx5*_out.txt` | |
| **Source 3 — torsion (39 curves)** | | | |
| Dataset transcribed faithfully | `examples/torsion/verify_transcription.py` | needs `examples.json` (not committed) | |
| `A[ℓ]^ss = 1 + χ_ℓ + σ` for all 39 | `examples/torsion/validate.m` | gate | |
| All 39 matched to Hilbert newforms | `examples/torsion/kernel_torsion.m` | `evidence/matches/` | |
| `σ ≅ ρ̄_f` for 37 of 39 (GRH) | `examples/torsion/grh_kernel.m` | `evidence/certificates/` | |
| `σ ≅ ρ̄_f` for all 39, **if σ is modular** (Serre's conjecture over `F`) | `examples/torsion/serre_unique.m`, `serre_gate.m`; see `serre_conditional_notes.md` | `evidence/serre/`, gate | |
| Explicit forms for 881.1 and 14303.1 | `examples/torsion/sweep.m`, `grh_881.m`, `grh_14303.m` | `examples/torsion/hecke_cutters.m` | |
| Lifting hypothesis: Hecke matrices are ℓ-integral | `examples/torsion/verify_lattice.m` | gate | |
| No `σ` is dihedral | `examples/torsion/image_probe.m` | `evidence/image/` | |
| Hecke fields have degree > 1 | `examples/torsion/ladic_degree.m` | `evidence/ladic/` | |

Detailed write-ups: `examples/torsion/results_torsion_hmf.md`, `examples/induced/writeup.md`,
`examples/siegel/results_mod11_serre.md`.

## Library (`src/`)

| File              | Role |
|-------------------|------|
| `HMsurface.m`     | HM bundle and the surface `A_x = HMSurface(F, x)`; the `(1,5)` theta embedding. |
| `Inversion.m`     | Reference inverse `x_to_tau` (finite-difference Gauss–Newton) + `verify_tau`. |
| `InversionFast.m` | Production inverse `x_to_tau_fast`: analytic Jacobian, Levenberg–Marquardt, adaptive truncation, two-phase (low→high) precision with stagnation/eigenvalue pruning. |
| `Genus2Curve.m`   | Top-level driver `Genus2Curve(x : K := ...)`: `x → τ → curve/K` via Igusa invariants recognized in `K` (default `K = ℚ`; any number field supported). |
| `Reduction.m`     | Good-reduction-at-5 filter, conductor (per-prime over a number field), minimal quadratic twist, Frobenius polynomials. |
| `Heights.m`       | Enumerate `P³(K)` points (`K` quadratic) by increasing Weil height. |
| `GP11.m`          | Gross–Popescu (1,11) construction: Heisenberg generators, intertwining matrix, `PencilFromTorsion`, early finite-diff inversion (superseded). |
| `InversionGP11.m` | Production (1,11) inversion: analytic-Jacobian port of `InversionFast.m`. `InvertGP11Fast`; rejects Newton runs that drift to a cusp (linear convergence). |
| `GP11Curve.m`     | (1,11) driver: D₂ torsion point → pencil → `τ` → genus-2 curve. |
| `MS7.m`, `InversionMS7.m`, `MS7Curve.m` | (1,7) analogue from Manolache–Schreyer: `t ∈ P³` → 21 cubics in `P⁶` → `τ` → genus-2 curve. |

Searches over the Siegel moduli spaces live in `examples/siegel/`: `search_quadratic.m`
(screen `ℚ(√2)`-points by height, keep genuine-`K`, simple, potential-good-at-5 curves) and
`search_quadratic_ext.m`, then `analyze_survivors.m` and `data_qsqrt2.m`; the (1,11) analogues
`search_qsqrt5_gp11.m`, `search_qsqrt5_gp11_ext.m`, `data_qsqrt5_gp11.m`, `verify_curveA.m`.

## Dependencies

- **Magma** (commercial CAS) — provides the HM bundle, theta sums, scheme/ideal
  machinery, and curve/Jacobian arithmetic.
- **[CHIMP](https://github.com/edgarcosta/CHIMP)** — must be checked out as a
  sibling directory `../CHIMP` (so that `AttachSpec("../CHIMP/CHIMP.spec")`
  resolves). Provides `ComplexFieldExtra`, `ReduceSmallPeriodMatrix`,
  `ThetaDerivatives`, etc. CHIMP is **not** redistributed here.

Expected layout:

```
parent/
├── HM-genus2/      ← this repo
└── CHIMP/          ← https://github.com/edgarcosta/CHIMP
```

## Usage

```magma
// Build the curve from a P^3 point:
magma                             // started from the repository root
> load "src/Genus2Curve.m";
> C := Genus2Curve([1,2,3,4]);
> C;
Hyperelliptic Curve defined by y^2 = 12*x^6 + 4*x^5 + 36*x^4 + 12*x^3 + 39*x^2 + 8*x + 16 over Rational Field

// Run the 5-isogeny test:
magma tests/test.m
```

### Over a number field

The same driver handles `x ∈ P³(K)` for a number field `K`: pass `K := <field>` and
`x` over `K`. The surface is built over `K`, inverted via a chosen complex embedding,
the Igusa invariants are recognized in `K`, and the curve is descended to `K`
(Mestre's algorithm):

```magma
> load "src/Genus2Curve.m";
> K<s2> := QuadraticField(2);
> C, QI := Genus2Curve([K| 1, s2, 3, 4] : K := K);   // Embedding := 1 -> s2 |-> +1.41421...
> BaseRing(C);     // Q(sqrt2) -- the curve descends (no Mestre obstruction here)
```

or `magma tests/test_quadratic.m`. Notes:
- Over a number field only some embeddings yield a positive-definite period τ (which
  ones is `x`-dependent). `Embedding := 0` (default) auto-tries the embeddings and
  uses the first that works; `Embedding := i` forces the `i`-th (roots of `K`'s
  defining polynomial, sorted canonically). Different working embeddings give
  Galois-conjugate curves.
- The descended model can have very large coefficients — Magma's genus-2 model
  reduction does not support number fields, so reduction is applied only when `K = ℚ`.
- The Igusa invariants always lie in `K` (the field of moduli); a *model* over `K`
  exists exactly when the Mestre conic has a `K`-rational point.

### Good reduction at 5 and conductor

`src/Reduction.m` provides:

```magma
import "src/Reduction.m": PotentialGoodReductionAt5, GoodReductionAt5, ReductionReport;
PotentialGoodReductionAt5(QI, K);   // cheap, model-free filter from the Igusa invariants
GoodReductionAt5(C);                // definitive (conductor exponent 0 at p | 5)
ReductionReport(C);                 // status at 5 + conductor exponents per bad prime
```

- `PotentialGoodReductionAt5` uses the Igusa valuation criterion
  (`v_p(J₁₀)/10 ≤ v_p(J_{2i})/2i`) on the invariants the pipeline already returns —
  so you can **screen many `x` for good reduction at 5 without building the curve model**.
- The actual conductor exponent comes from `Conductor(C, p)`, which over a number field
  works at all **odd** primes (in particular `p | 5`) but is **not implemented at
  `p | 2`** ("fibre blowups"). Over `ℚ` the full `Conductor(C)` is available (its
  2-part uses Ogg's formula heuristically when `v₂(disc) ≥ 12`).
- Note: by construction every curve from this family already has a rational 5-isogeny,
  so the search is really over **good reduction at 5 + small conductor**.

### Searching a family

`examples/siegel/search_quadratic.m` enumerates `ℚ(√2)`-points of `P³` in **increasing height order**
(`Heights.m`: `BoundedHeightPoints`), and for each computes the Igusa invariants
(`Genus2Invariants` — the period computation **without** the Mestre descent, the cheap
way to screen), keeps only those with good reduction at 5, and ranks survivors by a
conductor-size proxy (norm of the bad primes away from 2 and 5, found cheaply at small
primes). Results stream to `search_results.txt`. For the best survivors, build the model
with `Genus2Curve` and read exact conductor exponents (odd primes) via `ReductionReport`.

The enumeration **excludes points `x ∈ P³(ℚ)`** (`ExcludeRational`), since a rational `x`
makes the whole construction — and the curve — defined over ℚ (so `C/K` is a base change).
As a complete check the driver also **rejects curves with rational Igusa invariants**
(geometrically defined over ℚ), which catches the rare irrational `x` landing on a ℚ-curve.

For each point the driver: computes `τ`; filters by **potential good reduction at 5**
(invariant criterion) and by **`End(J)=ℤ`** (`GeometricEndomorphismDimension(τ)==1`,
i.e. geometrically simple — both cheap and twist-invariant); and for survivors descends
to the curve, applies the **minimal quadratic twist** (`MinimalTwist`: twist to good
reduction at every prime of potential good reduction, so the conductor is as small as
possible), and records the conductor exponents and the factored **Frobenius polynomial
at 5**.

Low height tends to give low conductor, so processing in height order surfaces the best
candidates first. **Scale caveat:** `P³(K)` has ~`B⁸` points of height ≤ `B`, so an
exhaustive height bound is infeasible beyond tiny `B`; the driver enumerates within a
coordinate box (`BoxM`) and processes the lowest `MaxPts` points by height (both
configurable). The per-point period computation is the cost; the filters are cheap and
run before the (expensive) Mestre descent. Many of the very lowest-height points are
degenerate (the section leaves the abelian locus) and are skipped automatically.

**Twist subtleties.** The reconstructed curve is only determined up to quadratic twist,
and good reduction at 5 / the conductor / the Frobenius polynomial at 5 are all
twist-dependent (the 5-isogeny structure and `End=ℤ` are twist-invariant). `MinimalTwist`
pins the model with smallest conductor. Worked example: `x = [0,-1,1,1]` (height 1) gives
a **simple** Jacobian with a rational 5-isogeny whose minimal model has **good reduction
away from 2** (in particular good at 5), with Frobenius polynomial at 5 equal to
`(25T²+4T+1)²` (so its reduction mod 5 is `≅ E²` over `𝔽₂₅`).

## Notes

- The numeric inversion uses random restarts (only ~10% of starts land in the
  true basin), so a run does several short low-precision searches before a single
  full-precision polish. `Genus2Curve(x : Prec := 300)` controls the working
  precision.
- The test checks a **rational 5-isogeny** (a Galois-stable order-5 subgroup of
  `J[5]`), *not* a rational 5-torsion point — the latter is strictly stronger and
  need not hold. Concretely: at every prime `p` of good reduction (`p ≠ 5`), the
  mod-5 reduction of the `L`-polynomial of `C/𝔽ₚ` must have a root in `𝔽₅`.

## License

MIT — see [LICENSE](LICENSE).
