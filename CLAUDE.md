# CLAUDE.md

Guidance for working with this repository.

## Overview

This is a **Magma** (computational algebra) project that reconstructs a genus-2
curve from a point parametrizing an abelian surface via the **Horrocks–Mumford
(HM) bundle**. The end-to-end pipeline is:

```
x ∈ P³  ──HMSurface──►   abelian surface A_x ⊂ P⁴   (smooth, degree 10, (1,5)-polarized)
        ──x_to_tau──►    period matrix τ ∈ H₂      (2×2 symmetric, Im τ > 0)
        ──Genus2Curve──► genus-2 curve C with Jac(C) ≅ A_τ
```

The forward theta embedding `A_τ → P⁴` is transcendental and has no closed-form
inverse, so `x_to_tau` recovers `τ` **numerically**: it evaluates the surface's
defining quintics at theta images of random points and solves the resulting
least-squares problem for the three entries of `τ`.

## Mathematical background

- **Horrocks–Mumford bundle** `F`: the unique (up to twist) indecomposable
  rank-2 vector bundle on `P⁴` with `h⁰(F) = 4`. Its sections vanish on abelian
  surfaces. A choice of section `s = Σ xᵢ·secᵢ` (with `x ∈ P³`, since
  `h⁰(F) = 4`) cuts out a `(1,5)`-polarized abelian surface `A_x ⊂ P⁴` of
  degree 10.
- **(1,5) theta embedding**: for `τ` in the genus-2 Siegel upper half-space,
  `A_τ = C² / (τ Z² + diag(1,5) Z²)`, and `z ↦ ThetaPt(z, τ)` embeds `A_τ` into
  `P⁴` using the 5 theta functions with characteristics `j/5`, `j = 0..4`.
- **Inversion principle**: a point `z` lies on `A_τ`, so its image `Θ(z)` must
  satisfy every defining equation `q` of the surface `A_x`. Treating
  `q(Θ(z))` as a residual that depends on `τ = [[a,b],[b,c]]`, we solve for
  `(a,b,c)` by nonlinear least squares over several random sample points `z`.

## Files

Layout (see `README.md` for the full table of which script proves which result):

| Path | Role |
|------|------|
| `src/` | The library. `HMsurface.m` (HM bundle, `HMSurface(F, x)`, reference `ThetaPt`), `Inversion.m` (reference `x_to_tau`), `InversionFast.m` (production `x_to_tau_fast`), `Genus2Curve.m` (driver `x → τ → curve` via CHIMP), `Reduction.m`, `Heights.m`, and the (1,11) `GP11.m`, `InversionGP11.m`, `GP11Curve.m`. |
| `tests/` | `test.m` (from `x = [1,2,3,4]`, the Jacobian has a rational 5-isogeny), `test_gp11.m`, `test_quadratic.m`. |
| `examples/siegel/` | Source 1: searches over the (1,5) and (1,11) moduli spaces, and Curve A's mod-11 analysis. |
| `examples/induced/` | Source 2: curves over Q with `A[p]` induced from a real quadratic `F` (Goal 1, Goal 2 / idx 33, mod-5 idx 5). |
| `examples/torsion/` | Source 3: the 39 Nartz curves; matches, GRH certificates, `validate.m`. |
| `evidence/` | Banked match/certificate outputs, checked by `verify_evidence.sh`. |
| `scratch/` | Exploratory and superseded scripts, kept for the record; not cited by any result. |
| `run_tests.sh` | The test gate (sentinel-based; see **Testing & CI**). |
| `.github/workflows/ci.yml` | Self-hosted-runner CI that calls `run_tests.sh`. |
| `*.sig` | Magma-generated attach caches — **not source**, safe to ignore/regenerate. |

**Paths.** Every script is run from the repository root, and its `load`/`import` paths are
relative to the root (`load "examples/torsion/torsion_data.m"`, `import "src/Reduction.m"`).
Inside `src/`, imports are relative to `src/` itself, because Magma resolves a package's
imports from the package file's directory but a top-level script's from the working
directory. A script that imports from `src/` must `AttachSpec("../CHIMP/CHIMP.spec")` first:
the `AttachSpec` inside `src/Genus2Curve.m` does not run when the file is imported.

## Key functions

- `HMSurface(F, x)` — global section `s = Σ xᵢ secᵢ`, returns `Scheme` of the
  saturated zero ideal of `s`. Surface is dimension 2, degree 10, nonsingular.
- `ThetaPt(z, a, b, c, N, CC)` — truncated `(1,5)` theta point of `z`, lattice
  sum over `|n₁|,|n₂| ≤ N`. (`HMsurface.m` has a variant taking `tau` as a
  matrix.)
- `ThetaJet(...)` (in `InversionFast.m`) — returns theta values **and** their
  three `τ`-derivatives in a single lattice pass; the analytic Jacobian.
- `FindTau` / `FindTauFast` — least-squares solve for `(a,b,c)`. Fast variant
  uses Levenberg–Marquardt damping, backtracking, positive-definiteness guards,
  and ramps the truncation `N` up only as the residual shrinks.
- `x_to_tau` / `x_to_tau_fast` — random restarts, keeps best positive-definite
  solution, verifies on fresh points and the theta-null, returns the symmetric
  `τ`.
- `Genus2Curve(x : Prec := 200)` — composes the above with CHIMP's
  `ReconstructCurve`.

## Dependencies

- **Magma** (the HM bundle, theta sums, scheme/ideal machinery are all Magma).
- **CHIMP** — attached in `src/Genus2Curve.m` via
  `AttachSpec("../CHIMP/CHIMP.spec")`. Provides `ComplexFieldExtra`,
  `RationalsExtra`, and `ReconstructCurve`. **CHIMP must be checked out as a
  sibling directory** (`../CHIMP`).

## Running

```magma
// From the repository root. Build a curve from a P³ point:
magma
> load "src/Genus2Curve.m";
> Genus2Curve([1,2,3,4]);

// Smoke test:
magma tests/test.m
```

## Testing & CI

The test gate is **`./run_tests.sh`** (run from the repo root). It runs:

- `py_compile` on the Python scripts,
- `examples/torsion/validate.m` — dataset + `1+χ+σ` structure check over all 39 curves
  (self-contained, no CHIMP, ~10 s),
- `tests/test.m` — the full `x → curve → 5-isogeny` pipeline **only when
  `../CHIMP/CHIMP.spec` exists** (otherwise auto-skipped).

Knobs: `RUN_CHIMP_TESTS=0` skips the slow full-pipeline test; `MAGMA=/path/to/magma`
overrides the binary.

**Gotcha that shapes the whole gate: Magma always exits 0 — even on a runtime
error.** CI therefore cannot use exit codes. Each Magma gate script instead prints
a unique **success sentinel** on the happy path (e.g. `examples/torsion/validate.m` prints
`VALIDATE: ALL PASS (39/39 curves)`, `test.m` prints `PASS: Jac(C) admits ...`),
and `run_tests.sh` treats a gate as PASS iff its combined output contains that
sentinel **and** no error marker. **Any new test script must print its own
sentinel to be gate-able.**

### CI (self-hosted runner required)

Magma is proprietary, so it cannot run on a GitHub-hosted runner.
`.github/workflows/ci.yml` targets a **self-hosted** runner and just calls
`./run_tests.sh`. To enable it:

1. On a machine with a **licensed `magma` on `PATH`**: GitHub →
   **repo Settings → Actions → Runners → New self-hosted runner**, complete the
   setup, then add the label **`magma`** (the workflow uses
   `runs-on: [self-hosted, magma]`).
2. For the full-pipeline `test.m` to run rather than skip, set the repo **variable
   `CHIMP_DIR`** (Settings → Secrets and variables → Actions → Variables) to an
   existing CHIMP checkout on the runner. CI symlinks it to `../CHIMP`; unset/invalid
   ⇒ that test skips. (CHIMP has ~30 submodules, so we reuse a checkout rather than
   clone it fresh in CI.)

Until a runner is registered, the workflow is defined but nothing executes it.

New runner picked up jobs only after its label matched; note that jobs **queued
before** a matching runner exists are stamped unmatchable and won't auto-run — push
a fresh commit (or re-dispatch) once the runner/label is in place.

## Conventions & gotchas

- `τ` is stored throughout as the flat triple `[a, b, c]` representing the
  symmetric matrix `[[a, b], [b, c]]`; `SymmetricMatrix` rebuilds the matrix at
  the end.
- The surface is cut out **set-theoretically** by 3 quintics, but the saturated
  ideal's minimal basis has **more** than 3 generators (extra higher-degree
  elements). Code that needs the quintics filters with `Degree(b) eq 5` and
  asserts exactly 3 — do not assume `#MinimalBasis == 3`.
- Many sampling constants (random boxes for `zs` and `tau0`, restart counts,
  perturbation `eps`) are hard-coded — see the `TODO = make all the constants
  into parameters` markers. Convergence assumes the true `τ` falls in the
  hard-coded box.
- Precision: numeric inversion is tuned around `prec = 100..200`.
  `ReconstructCurve` needs high precision to recognize rationals; `Prec := 200`
  is the working default.
- For speed, the surface construction can be done over `GF(p)` instead of
  `Rationals()` (noted in the source) — the period computation itself is the
  expensive transcendental part.
