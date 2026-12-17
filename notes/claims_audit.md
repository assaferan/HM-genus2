# Claims audit: what survives now that the "GRH certificates" are not proofs

Date: 2026-12-16. Repo: Ariel, branch `reorganize-repo` (read-only audit). Companion to `grh_bound_report.md`.

Status key:
- **A**: rigorous as stated (construction, explicit computation, finite agreement, Deligne–Serre existence, the control). Leave it.
- **B**: rests on a trace-agreement "certificate". Downgrade to "verified at all good primes of norm ≤ B".
- **C**: a problem other than (or besides) the certificate: an overclaim, a circular or invalid inference, a stale number, or a false justification. Needs rewording.

**The two chains. Keep them apart everywhere.**
- *Existence chain (rigorous, A):* kernel survivor `v` (a mod-ℓ common eigenvector) + ℓ-integral Hecke lattice + Deligne–Serre Lemme 6.11 ⇒ there is a char-0 eigenform `f` of parallel weight 2 and level dividing `N`, and `λ | ℓ`, with `a_P(f) ≡ c_P (mod λ)` at every `P` where `v` was tested. `grh_kernel.m:82-84` *asserts* that `v` is a `T_Q`-eigenvector for every `Q` with `N(Q) ≤ BOUND`. So the rigorous content of each banked "certificate" is: **∃ newform `f` (level | N) with `tr σ(Frob_P) ≡ a_P(f) mod λ` for every good `P` with `N(P) ≤ BOUND`.**
- *Isomorphism chain (not proved):* `σ ≅ ρ̄_{f,λ}` (and `A[7] ≅ Ind ρ̄_f`, `A[5] ≅ Ind ρ̄_f`) needs agreement at **all** primes. The "(log cond)² ≈ 200" justification is a category error. Bellaïche (GRH + Artin) needs about 10^7–10^9, or 10^12+ for idx 33. Everything downstream of an isomorphism is therefore conditional: "σ is modular", "residually modular", the idx-33 modularity of `A`, and "σ comes from a dim-18 abelian variety".

Suggested generic replacement for "certificate": **"trace-agreement check (to norm B)"**, with the sentinel `... : MODULAR` → `... : TRACES AGREE to N(P)<=B`.

---

## Source 1: Siegel moduli (HM (1,5), GP (1,11), Curve A mod 11)

**Nothing in Source 1 depends on the certificates.** The problems below are independent of GRH.

| file:line | claim (short quote) | rests on | status | suggested wording |
|---|---|---|---|---|
| README.md:6-8, 13 | "recovers a genus-2 curve C/ℚ whose Jacobian is linked to A_x by a rational cyclic 5-isogeny" | HM construction (theory). The particular curve comes from numerical inversion + rational recognition of Igusa invariants | A | (none; the isogeny comes from the construction, not from a test) |
| tests/test.m:45 (sentinel), README.md:62 | "PASS: Jac(C) admits a rational cyclic 5-isogeny." | L-poly mod 5 has an F₅-root at good p ≤ 200: a **necessary** condition only (the header at :10-15 says so) | C | "PASS: L_p(C) mod 5 has an F_5-root at all N good p <= 200 (consistent with the rational 5-isogeny of the construction)". Update the sentinel in run_tests.sh to match. |
| examples/siegel/results_rational.md:4-5 | "Frobenius at 5 has T=1 as a root mod 5 in every case, confirming the rational 5-isogeny" | one prime | C | "…in every case, consistent with the rational 5-isogeny the construction guarantees" |
| README.md:32-33 | "three sources of examples … each matched to Hilbert modular forms" | Source 1's Curve-A match is **retracted** (results_mod11_serre.md:3-18) | C | "…; Sources 2 and 3 are compared with Hilbert modular forms by trace agreement up to a stated bound; the Source-1 (Curve A) match is not established." |
| examples/siegel/results_mod11_serre.md:3-18, 227; serre_mod11_note.tex:223 | "the Serre match for Curve A is NOT established" | refutation scripts | A | (correct as is) |
| examples/siegel/results_mod11_serre.md:40-44 | "seeing none is decisive ⇒ A[11] splits as ρ₁ ⊕ ρ₂" | finite factorization statistics. The actual proof is finding 4 (:66-71): the (1,11) polarization kernel is a K-rational 2-dim subspace | C (minor) | "The (1,11) isogeny gives a K-rational 2-dim subspace, so 0→ρ₁→A[11]→ρ₂→0. The factorization types over 290 primes are consistent with this." (Semisimplicity, ⊕, is not shown.) |
| examples/siegel/serre_mod11_note.tex:241-246 (Theorem "conditional on Serre's conjecture") | level 𝔭·(2)⁴ | Serre's conjecture **and** a numerical CFE determination a₂(A)=8 (results_mod11_serre.md:316 says "not a rigorous proof"), **and** the symmetric split a₂(ρ₁)=a₂(ρ₂) | C | Add these to the hypotheses: "conditional on Serre's conjecture over ℚ(√5), on the numerical determination a₂(A)=8, and on a₂(ρ₁)=a₂(ρ₂)". |
| HANDOFF.md:93, 172-175; examples/siegel/results_gp11.md:3, 65 | "Verified facts", "Fully verified" (construction, L-polys) | explicit computations | A | none |

## Source 2a: Goal 1 (non-base-change list)

**Goal 1 does not depend on the certificates.** Its matches are kernel intersections at **inert primes only**, with survivor dims 8–60, plus the control. Its problems are stale counts and the word "realizes".

| file:line | claim (short quote) | rests on | status | suggested wording |
|---|---|---|---|---|
| examples/induced/writeup.md:16-19 | "For 25 of the 75 … we exhibit a matching … newform, each certified by a discrimination control … [proved, computational]" | kernel ∩ over inert ℓ + control. Count is stale: results_goal1.md:162 says **54/75**, and :105 says "the '50 out of reach' claim above is wrong" | C | "For 54 of 75 entries there is a Hilbert eigenform f (weight [2,2] or [2,4]) with a_(ℓ)(f) ≡ c_ℓ (mod p) at every tested inert ℓ, and the wrong-fingerprint control has no such form. This is agreement at inert primes only; A[p] ≅ Ind ρ̄_f is not claimed." |
| examples/induced/results_goal1.md:10-12, 19-25 | task "realizes … A[p] ≅ Ind ρ̄_{f,λ}"; "25/75 matched (all validated)" | same | C | as above. Note that inert-prime data cannot distinguish f from f^τ or from some twists, which is why the survivors are larger than 1. |
| README.md:68 | "Goal 1: 25 of 75 entries matched to Hilbert newforms" | same | C | "Goal 1: 54 of 75 entries have an eigenform agreeing at the tested inert primes (control-validated)" |
| examples/induced/writeup.md:87-89; results_goal1.md:116-122 | "No matched form is rational" / idx-33 B_f "18-dimensional, not an elliptic curve" | Hecke field of the decomposed orbit. It is known only where NewformDecomposition ran (table "—" elsewhere) | C | "None of the matched forms whose Hecke field we computed (idx 0–11, 33) is rational; for kernel-only matches the Hecke field is unknown." |
| examples/induced/results_goal1.md:43-47 | full degree-4 char poly of A mod 7 agrees with Ind ρ̄_f at every good prime ≤ ~110 | finite computation | A | none |

## Source 2b: Goal 2, idx 33 (mod 7 over ℚ(√10))

The headline changes. "**A is modular under GRH**" becomes "**A is modular if A[7] ≅ Ind ρ̄_f, an isomorphism verified at all good ℓ < 10⁴**", plus the existing F₄₉ caveat. Separately, the image and irreducibility arguments have gaps that hold regardless of GRH.

| file:line | claim (short quote) | rests on | status | suggested wording |
|---|---|---|---|---|
| README.md:69; writeup.md:115-119 ("§3.1 … [proved]"); goal2_notes.md:18-24 | "A[7] induced and irreducible" / "Induced structure confirmed" | a₁ ≡ 0 mod 7 at 224/224 inert ℓ < 3000 (**finite**). Irreducibility is deduced *assuming* inducedness | C | "a_ℓ(A) ≡ 0 (mod 7) at all 224 inert ℓ < 3000, consistent with A[7] ≅ Ind σ_A. Ind ρ̄_f is irreducible (ρ̄_f ≇ ρ̄_f^τ, from a_𝔭(f) ≢ a_𝔭'(f) mod λ)." That last part is rigorous from f's own data. |
| README.md:70; writeup.md:121-125 (§3.2 "[proved]"); goal2_notes.md:71-79 ("rigorous"); goal2_step3.m:4-5, 49-52, 86-88 | "images ⊇ SL₂(F₄₉)" via irreducible + transvection + trace field (Dickson) | (a) the "transvection" test is `tr² = 4·det and tr ≠ 0` (goal2_step3.m:49), which a **scalar** matrix also passes, so a char poly cannot certify non-centrality; (b) for ρ̄_f the script computes **only** the trace field (step3.m:83), yet the text says "same for ρ̄_f"; (c) σ_A is defined only if A[7]\|G_F is reducible (previous row) | C | Redo for ρ̄_f from a_P(f) mod λ without transvections. An irreducible char poly with nonzero trace excludes the Borel and N(split Cartan). A split, non-scalar char poly with nonzero trace excludes N(nonsplit Cartan). An element of projective order > 5 excludes A₄/S₄/A₅. Some t²/det ∉ F₇ excludes subfield groups. Then: "im ρ̄_f ⊇ SL₂(F₄₉)". State σ_A facts only after the residual iso. |
| goal2_notes.md:26-30 | "not dihedral: tr = 0 at only 8/404 primes"; "transvection present (t²/ℓ = 4)" ⇒ "⊇ PSL₂(F₇)" | statistics + the flawed transvection test | C | as above |
| README.md:71; writeup.md:127-135 (§3.3 "[proved, empirical]"); goal2_notes.md:60-67 | "σ_A = ρ̄_f over F" | equal traces at 34 split (ℓ < 400) + 5 inert (ℓ < 45) primes | B (B ≈ 400) | "σ_A and ρ̄_f have equal traces at the 39 primes of F tested (split ℓ < 400, inert ℓ < 45)" |
| writeup.md:133-135; goal2_notes.md:89-93, 112-113 | Goursat case (2) "forces trace disagreement at density ≈ 48/49" and is excluded since "(1/49)³⁹ ≈ 10⁻⁶⁶"; "morally proved" | probabilistic heuristic. Frobenii up to 400 are not random samples | C | Keep the Goursat dichotomy (A). Call the exclusion of case (2) heuristic, and drop the probability as an argument. |
| goal2_notes.md:107-110 | "GRH-conditional effective Chebotarev gives a practical bound (~(log disc)²)" | here disc = disc(L), with [L:ℚ] ~ 10¹¹ | C | "Even under GRH + Artin holomorphy, effective Chebotarev for L needs ~10¹²–10¹⁵ (Bellaïche); not practical." |
| writeup.md:20-22 | "We prove A[7] ≅ Ind(ρ̄_f) under GRH, reducing modularity of A to a single automorphy-lifting step" | goal2_grh.m | B | "We verify tr A[7](Frob_ℓ) = tr Ind ρ̄_f(Frob_ℓ) at all 1225 good ℓ < 10⁴. Modularity of A follows from the isomorphism plus lifting, but the isomorphism is not proved: no available effective bound is ≤ 10⁴." |
| writeup.md:137-146 (§3.4) | "conductor-based … Rankin–Selberg / effective-Faltings–Serre bound O((log cond)²) ≈ 216 — independent of L" | uncited, category error | C | Delete. Replace with: "A mod-7 congruence is invisible to L-functions of the char-0 objects; the relevant bound is effective Chebotarev in L." |
| writeup.md:148-149; goal2_grh_out.txt | 1225 good ℓ < 10⁴ (614 split, 611 inert), 0 disagreements | computation | A | none (note it checks the 4-dim trace a_𝔭+a_𝔭', not the 2-dim traces over F) |
| writeup.md:151-152 | "**Theorem [GRH].** A[7] ≅ Ind(ρ̄_f); in particular A[7] is residually modular." | certificate | B | "**Proposition (computational).** tr A[7](Frob_ℓ) = tr Ind ρ̄_f(Frob_ℓ) for every good prime ℓ < 10⁴." |
| writeup.md:154-156 | caveat: "order 10³–10⁴. If a pinned constant exceeds 10⁴, extend … to 10⁵" | false premise | C | Delete. The requirement is ≳ 10¹², which no extension of the pass reaches. |
| writeup.md:160-161 | "Residual side settled (GRH)" | certificate | B | "Residual side: verified to ℓ < 10⁴, not proved." |
| writeup.md:4, 192 | status flag "[GRH]"; appendix "GRH-conditional certificate (1225 primes)" | naming | B | "[verified to B]"; "trace-agreement check to 10⁴" |
| writeup.md:171-172, 176-177 | open items "pin the explicit RS constant and extend the pass"; "portfolio of GRH-conditional results" | false premise | C | "Find an argument that does not go through effective Chebotarev (e.g. modularity of σ_A by other means)"; drop "portfolio of GRH-conditional results". |
| README.md:72 | "idx 33: A[7] ≅ Ind ρ̄_f (GRH)" | certificate | B | "idx 33: tr A[7] = tr Ind ρ̄_f at all good ℓ < 10⁴" |
| goal2_notes.md:38-42 | "the residual isomorphism as a THEOREM (open) … very strong numerical evidence" | — | A | none (this is the accurate framing; restore it) |
| goal2_notes.md:123-131, 137-142 (Step 4) | conductor-based bound "independent of the degree-10¹¹ splitting field"; "a citable technicality, not a new obstruction" | false | C | "Under GRH + Artin the bound is ~10¹²+; this is the obstruction, not a technicality." |
| goal2_notes.md:144-145 | "Conclusion (GRH). A[7] ≅ Ind ρ̄_f, so … residually modular; … yields modularity of A" | certificate | B | "Traces agree to 10⁴; modularity of A is conditional on the residual isomorphism." |
| goal2_notes.md:202-208 (Step 5) | "Goal 1 gives the explicit modular form (σ_A = ρ̄_f, orbit 10) … ⇒ A modular (GRH-conditional)" | certificate (and Goal 1 only matched at inert primes) | B | "⇒ A modular, conditional on A[7] ≅ Ind ρ̄_f (verified to 10⁴) and the F₄₉ point" |
| goal2_notes.md:187-188; modularity_idx33.tex:233-236 | Proj σ^τ ≇ Proj σ (t₂ ∉ {±t₁} at 31/37 split primes) | one witness prime suffices | A (given σ_A exists; or redo with a_𝔭(f), a_𝔭'(f)) | none |
| modularity_idx33.tex:43 (title), 50-60 (abstract), 95-100 (Thm 1) | "Modularity … assuming GRH"; "We prove, assuming GRH for the Rankin–Selberg L-functions, that A is modular" | Prop resiso | B | Title: "…via an induced mod 7 representation (conditional on a residual isomorphism)". Theorem: "Assume A[7]⊗F₄₉ ≅ Ind σ̄ (verified for all good ℓ < 10⁴), (H1)–(H2) and the input of Rem. F49. Then A is modular." |
| modularity_idx33.tex:150-153 (Prop resiso) | "Assume GRH. Then ρ̄_{A,7}⊗F₄₉ ≅ Ind σ̄" | — | B | Make it a hypothesis, plus a computational Proposition stating the agreement to 10⁴. |
| modularity_idx33.tex:156-160 | "ρ̄_{A,7} is absolutely irreducible (Step image shows its restriction to G_F already has image ⊇ SL₂(F₄₉))" | circular: the image step uses σ_A, which presupposes A[7]\|G_F = σ_A ⊕ σ_A^τ | C | Derive it from the iso: "Ind σ̄ is absolutely irreducible (σ̄ ≇ σ̄^τ); hence so is ρ̄_{A,7} under the hypothesis." |
| modularity_idx33.tex:165-183 | "isomorphic iff L(s, ρ̄_{A,7}⊗ρ̄^∨) has a pole at s=1 … B = O((log cond)²) … independent of the field" | category error (mod-7 reps have no such L-function detecting the congruence) | C | Delete. If any bound is quoted, quote Bellaïche Thm 3 / Prop 21 (~10¹²–10¹⁵ here). |
| modularity_idx33.tex:193-194 | "Since 10⁴ exceeds B, … ≅ ρ̄" | certificate | B | delete |
| modularity_idx33.tex:197-205 (Rem. constant) | "The only inexplicit point … whether 10⁴ (rather than, say, 10⁵) provably suffices … a finite, well-posed computation" | false | C | Delete, or replace with the honest gap. |
| modularity_idx33.tex:209-231 (Lemma image) | σ̄\|G_{F(ζ₇)} = SL₂(F₄₉); "a transvection occurs (… t² = 4Np that is non-central)" | uses **A's** L-polys to describe σ̄ = ρ̄_f (valid only after resiso); non-centrality is not checkable from char polys | C | Prove it from a_P(f) mod λ directly, by the transvection-free Dickson argument (see the §3.2 row). |
| modularity_idx33.tex:271-288 (Prop resmod) | ρ̄_{A,7} ordinarily modular | resiso (the last line), and (H2) is transferred to σ̄ only via resiso | B | "Under the residual-isomorphism hypothesis, …" |
| modularity_idx33.tex:308-318 (Rem. removing GRH) | "GRH enters only through Prop resiso … avoided if σ̄ is known to be modular over F" | σ̄ = ρ̄_f is modular **by construction**. What is missing is modularity of σ_A (the G_F-constituent of A[7]), and GRH does not in fact suffice | C | "The residual isomorphism is the only unproved input. It would follow if A[7]\|G_F were known to be σ_A ⊕ σ_A^τ with σ_A modular (Serre's conjecture over F); effective Chebotarev, even under GRH, is out of reach (~10¹²+)." |
| goal2_grh.m:1-10 (banner), 69-72 (printed; banked in goal2_grh_out.txt) | "GRH-conditional certificate … (log cond)² ~ 216 … => (under GRH) A[7] = Ind(rho_f), hence A[7] is residually modular." | false justification | B/C | Banner: "trace-agreement check of A[7] vs Ind ρ̄_f at all good ℓ < BOUND (not a proof of isomorphism)". Print: ">>> traces agree for all good l < BOUND". Regenerate or annotate the _out file. |
| goal2_step2.m:77-80 (printed) | "it drives σ_A = ρ̄_f, hence A[7] = Ind(rho_f)" | 39 primes | C | ">>> traces agree at all tested primes of F (evidence for σ_A ≅ ρ̄_f)" |

## Source 2c: mod-5 idx 5 (ℚ(√2), cond 2⁹·5⁵)

Same downgrade as idx 33. **One further problem: idx 5's modularity was never available even under GRH.** 5 divides cond(A), so A has bad reduction at p = 5, and the BCGP *ordinary* lifting used for idx 33 (good ordinary at p) does not apply.

| file:line | claim (short quote) | rests on | status | suggested wording |
|---|---|---|---|---|
| README.md:73 | "idx 5 (mod 5): trace certificate (GRH)" | certificate | B | "idx 5: tr A[5] = tr Ind ρ̄_f at all good ℓ < 12000" |
| goal2_mod5_notes.md:3-4 | "idx 33 gave a GRH-conditional modularity certificate" | certificate | B | "idx 33 gave a residual trace match to 10⁴" |
| goal2_mod5_notes.md:22-30; goal2_mod5_idx5.m:56, 75, 91-93 | "Induced: 155/155"; "order-5 transvection present … Dickson im(σ) ⊇ SL₂(F₂₅)"; "the transvection alone excludes the dihedral case" | finite inert check; same scalar-vs-transvection flaw (`t²/ℓ = 4`) | C | as in the idx-33 image rows; prove the image for ρ̄_f from Hecke data |
| goal2_mod5_notes.md:34-38 | "(log 1.6e6)² ≈ 205 … 10³–10⁴ suffices, independent of the splitting field" | false | C | delete |
| goal2_mod5_notes.md:40-43 | traces agree at all good ℓ < 12000 (1437 primes), 0 disagreements | computation | A | none |
| goal2_mod5_notes.md:45-47 | "Under GRH, A[5] ≅ Ind(ρ̄_f) … With GL₂/F lifting (as in idx 33) this yields GRH-conditional modularity of A" | certificate + a lifting route that needs good ordinary reduction at p | B + C | "Traces agree to ℓ < 12000. Even granting A[5] ≅ Ind ρ̄_f, the idx-33 lifting route does not apply: A is bad at 5." |
| examples/induced/HANDOFF_ES.md:133-135 | "**Standing result (unchanged, solid):** GRH-conditional modularity of the idx-5 (and idx-33) abelian surfaces is proven." | certificate; for idx 5 also the bad-at-5 gap | B + C | "Not proven. idx 33: modular conditional on A[7] ≅ Ind ρ̄_f (verified ℓ < 10⁴) and the F₄₉ input to BCGP. idx 5: traces verified ℓ < 12000; no lifting route identified (5 is bad)." |
| goal2_mod5_idx5.m:15-18, 97, 148-152; goal2_mod5_idx5_cert2.m:1, 14 | "STEP 4 GRH-conditional certificate"; printed "=> (GRH) A[5] = Ind(rho_f)" | certificate | B | as for goal2_grh.m |
| goal2_mod5_notes.md:73-82 | orbit 6 = LMFDB 2.2.8.1-5000.1-j | eigenvalue comparison within the finite list of forms at that level | A | none |
| goal2_mod5_notes.md:208-225 | "inner twist ⇒ End_Q̄(B_f) ⊋ ℤ[√3] … building block on the badlocus … provably cannot produce B_f" | **retracted** by geom_endo_Bf_notes.md:8-30 and HANDOFF_ES.md:14-16 | C | Mark it superseded in place. |
| goal2_mod5_notes.md:138-140 | "so no (a:b:c) has Jac(C_{a,b,c}) a quadratic twist of B_f" | assumes the model C_{a,b,c} has good reduction wherever its Jacobian does | C (minor, superseded) | "no family member with good model reduction at 7" |
| geom_endo_Bf_notes.md:27-30 | "End_Q̄⁰(B_f) = ℚ(√3)" | τ(a_P)/a_P not a root of unity (rigorous); non-CM from "a_P = 0 at 1/29 primes" (statistical) | C (minor) | non-CM: exhibit, for each CM field unramified outside 2·5, a prime inert in it with a_P ≠ 0 |

## Source 3: torsion, the 39 Nartz curves

The headline changes. "37 GRH-conditional modularity theorems σ ≅ ρ̄_f" becomes "**for 37 curves, an explicit (Deligne–Serre) newform f with tr σ(Frob_P) ≡ a_P(f) mod λ at every good P with N(P) ≤ B (B = 400/800/3000)**". The 39/39 matches stay (A) once "matched" is defined. "Not from an elliptic curve" was already over-stated, independent of GRH.

| file:line | claim (short quote) | rests on | status | suggested wording |
|---|---|---|---|---|
| README.md:76; results_torsion_hmf.md:73-74 | "A[ℓ]^ss = 1 + χ_ℓ + σ for all 39 \| validate.m" | Nartz's construction (rational ℓ-torsion point; not stored in torsion_data.m) + Weil pairing. validate.m checks the (T−1)(T−N P) factor at ≤ 8 primes | C (A for the finite check) | "Structure from the ℓ-torsion point of Nartz's construction; validate.m checks it at 8 good primes per curve." Or exhibit the torsion point. |
| README.md:77; results_torsion_hmf.md:29-40, 390-391, 422-423, 632 | "All 39 matched to Hilbert newforms" / "every curve in the dataset is matched to a Hilbert newform" | 1-dim survivor at the ~14 fingerprint primes + control + Deligne–Serre | A (define "matched") | Add once: "matched = there is a newform f (level \| N, weight [2,2]) and λ\|ℓ with a_P(f) ≡ −#C(F_P) mod λ at the fingerprint primes; the wrong-fingerprint control has no survivor." |
| results_torsion_hmf.md:26-28 | "a true match keeps agreement at all primes" | the thing being tested | C (minor) | "…at all tested primes" |
| results_torsion_hmf.md:41-46 | "Under GRH, each match upgrades to a theorem via … O((log cond)²) — a few-hundred-prime check … 37 GRH modularity certificates" | false bound | B + C | "For 37 curves we extend the agreement to every good P with N(P) ≤ B (400–3000), 0 disagreements. This does not prove σ ≅ ρ̄_f: even under GRH + Artin, effective Chebotarev needs N(P) ≲ 10⁷–10⁹." |
| results_torsion_hmf.md:55-59, 256-306 | Deligne–Serre lemma ⇒ char-0 newform, level dividing N; "not a modularity lifting theorem" | DS Lemme 6.11 + ℓ-integral lattice (verify_lattice.m). Survivor is an eigenvector at every tested Q (grh_kernel.m:84) | A | Wording only: "from the survivor to the word newform" (not "from the certificate"). |
| results_torsion_hmf.md:118-127, 139 (§4, §4a) | "a newform whose mod-λ reduction equals σ at all tested primes"; "a_P(f) ≡ −#C(F_P) at all 29 tested primes" | finite computation | A | none |
| results_torsion_hmf.md:173 (heading) | "4b. Modularity theorems (under GRH): 37 certificates" | — | B | "4b. Trace agreement to norm B: 37 curves" |
| results_torsion_hmf.md:177-186 | "upgrade the match to a theorem under GRH … conductor-based … bound ~(log cond)² ~ 200 (independent of the splitting field) … far beyond the bound" | false justification; the computation (428 primes, N(P) ≤ 3000) is fine | C (computation A) | Keep the computation; delete the bound sentence. |
| results_torsion_hmf.md:188-189 | "**Theorem [GRH].** σ = ρ_f; hence σ is modular. (First Serre-modularity theorem over ℚ(√2) …)" | certificate | B | "**Proposition.** tr σ(Frob_P) = a_P(f) mod λ for all 428 good P with N(P) ≤ 3000." Drop "first Serre-modularity theorem". |
| results_torsion_hmf.md:191-199 | "**Theorem [GRH].** For 881.1, σ = ρ_f …"; "both demonstrated matches are modularity theorems under GRH" | certificate | B | as above (427 primes) |
| results_torsion_hmf.md:201-217; grh_kernel_validate.m:1-11, 104 | c_P = a_P(f) mod λ = −#C(F_P) at all 428 P ≤ 3000 | finite computation (and c_P ≡ a_P is automatic from DS) | A | Rename "the quantity the GRH certificate gets" → "the trace check". |
| results_torsion_hmf.md:219-221 | "37 GRH certificates … both tiers far beyond the GRH effective Faltings–Serre bound ~(log cond)² ~ 200" | false bound | B + C | "37 curves checked to N(P) ≤ B (3000 for dim ≤ 9k, 800 above, 400 for 569399.3)" |
| results_torsion_hmf.md:223-247 (table) | per-curve BOUND, good primes, 0 disagreements | banked evidence | A | none (relabel the section only) |
| results_torsion_hmf.md:249-250 | "**Theorem [GRH].** For each of the 37 curves, σ ≅ ρ̄_{f,λ} for a Hilbert newform f … level dividing …; hence σ is modular." | certificate | B | "**Theorem.** For each of the 37 curves there are a Hilbert newform f of parallel weight [2,2] and level dividing N, and λ \| ℓ, with tr σ(Frob_P) ≡ a_P(f) (mod λ) for every good P with N(P) ≤ B. (Survivor + Deligne–Serre; unconditional.) We expect σ ≅ ρ̄_{f,λ}; this would follow from agreement at all P." |
| results_torsion_hmf.md:252-254 | "reproduce the char-0 theorems above" | — | B | "reproduce the char-0 trace checks" |
| results_torsion_hmf.md:310-314 | "GRH enters in exactly one place … GRH makes 'all' finite via effective Chebotarev, ~(log cond)² ≈ 200. Everything else … unconditional." | false bound | C (rest A) | "The one unproved step is agreement at *all* primes. GRH + Artin holomorphy make it finite (Bellaïche), but at ~10⁷–10⁹, far beyond B. Everything else is unconditional." |
| results_torsion_hmf.md:318-330 | unconditional Chebotarev not viable; a modular σ ⇒ Sturm bound; dihedral ⇒ theta series | standard | A | none |
| results_torsion_hmf.md:332-345; README.md:81; image_probe.m:1-11 | "**No example is dihedral.**"; "a few hundred primes settle it decisively" | trace-zero frequency over ~160 primes (statistical) | C | "No example behaves like a dihedral σ (trace-zero frequency 0.05–0.14 vs 0.5)." A proof needs, for each quadratic K/F unramified outside Nℓ∞, one prime inert in K with tr ≠ 0. This is finite and cheap, and now worth doing: a dihedral σ would be the only fully proved identification. |
| results_torsion_hmf.md:347-356; image_probe.m:86-88 | "So the GRH hypothesis stands"; "the GRH-conditional certificate stands as the statement" | — | C | "No unconditional route is available, and GRH does not close the gap at these bounds either; the statement is agreement to norm B." |
| results_torsion_hmf.md:358-361 | "All 39 matched and 37 are certified" | certificate | B | "37 checked to norm B" |
| results_torsion_hmf.md:368-373 | "BOUND should be the smallest value comfortably above the Faltings–Serre bound (~185)" | false target | C | Delete. No feasible BOUND meets a proven bound at these dimensions; choose BOUND by cost only. |
| results_torsion_hmf.md:510-528 (§4e) | "σ ≅ ρ̄_{f,λ} comes from an abelian variety of dimension 18 (resp. 5), **confirming these mod-ℓ representations do not arise from elliptic curves**" | (i) needs σ ≅ ρ̄_f (certificate); (ii) logic gap regardless of GRH: [E_f:ℚ] > 1 does not stop σ ≅ Ē[ℓ] for an elliptic curve E/F whose (modular, FLHS) form g ≡ f mod λ | B + C | "The newform f matched to σ has Hecke field of degree 18 (resp. 5), so **f** is not attached to an elliptic curve. Since dim G = 1 (881) / 5 = [E_f:ℚ] (14303) is accounted for by f alone, no other eigenform at level dividing N is congruent to f. So σ ≇ Ē[ℓ] for any elliptic curve E/F of conductor dividing N (unconditional, by FLHS modularity). Curves of other conductor are not excluded." |
| results_torsion_hmf.md:47-54, 600-604, 669-674 | "'Not from an elliptic curve' is established for 4 of the 39" | as above | B + C | "For 4 of the 39 the matched newform has Hecke field degree > 1, and no elliptic curve of conductor dividing N has Ē[ℓ] ≅ σ. Whether σ ≅ Ē[ℓ] for some elliptic curve is open for all 39." |
| README.md:82 | "Hecke fields have degree > 1 \| ladic_degree.m" | ladic_degree settles only 14303.x (dim G = 5); 881.x via the ℓ-adic fallback / hecke_cutters; 35 inconclusive (§4f) | C | "Hecke field degree 18 (881.x), 5 (14303.x) \| hecke_cutters.m, ladic_degree.m; inconclusive for the other 35" |
| results_torsion_hmf.md:538-543; ladic_degree.m:4-7 | "By multiplicity one … free of rank 1 over T_m … dim G = Σ [E_{f,λ}:ℚ_ℓ]" | freeness not proved, and the run is on the *full* space (oldforms recur with multiplicity) | C (minor) | "dim G = rank_{ℤ_ℓ} M_m = number of char-0 eigenvectors (counted with oldform multiplicity) congruent to m". No freeness needed. |
| results_torsion_hmf.md:620-626 | "The GRH Faltings–Serre argument … does not need that isolation … why §4b scales to 37 curves" | certificate | B | "The trace check does not need isolation…" |
| results_torsion_hmf.md:632-635 | "37 of the 39 carry a GRH-conditional modularity theorem … missing for want of machine access, not method" | certificate | B | "37 of 39 have agreement verified to norm B; the 785473 pair lacks even that, for want of machine access." |
| results_torsion_hmf.md:643-646 | "evidence holds 37 certificates; verify_evidence.sh checks disagree=0, not the prime bound" | — | B (naming; the caveat is A) | "37 trace-check records" |
| results_torsion_hmf.md:651-662 | "GRH does one job … GRH stays, and now we can say why" | false bound | C | as for :310-314 |
| results_torsion_hmf.md:666-668 | "Two certificates — purely an access problem" | — | B | "Two trace checks — an access problem; the isomorphism itself is not reachable by compute for any curve" |
| results_torsion_hmf.md:711, 713-716, 725 | "GRH modularity certificate for curve #idx"; "(GRH certificates … not blocked on this)" | naming | B | "trace check to BOUND" |
| README.md:78 | "σ ≅ ρ̄_f for 37 of 39 (GRH) \| grh_kernel.m" | certificate | B | "tr σ = tr ρ̄_f at all good P, N(P) ≤ B, for 37 of 39" |
| README.md:80; verify_lattice.m:1-12 | "Lifting hypothesis: Hecke matrices are ℓ-integral" | explicit check on 4 curves × ~10 T_P. Elsewhere implicit: `ChangeRing(…, GF(l))` (kernel_torsion.m:61, grh_kernel.m:63, 82) would fail on an ℓ-denominator | A | Say so explicitly. Rename "both the certificates AND the lifting argument" → "the trace checks and the lifting argument". |
| evidence/README.md:1, 14, 17, 26-27 | "GRH certificates"; "the GRH modularity certificate per curve"; "37/39 certified"; "GRH-KERNEL CERT <label>: MODULAR" | certificate | B | "trace-agreement checks (σ vs the survivor eigensystem, all good P with N(P) ≤ BOUND)"; "37/39 checked" |
| CLAUDE.md:47-48 | "matches, GRH certificates" | naming | B | "matches, trace-agreement checks" |
| grh_kernel.m:1-11 (banner), 116 (sentinel) | "GRH-conditional trace-agreement certificate σ = ρ_f … (>> the GRH Faltings-Serre bound ~(log cond)²)"; prints "GRH-KERNEL CERT <label>: MODULAR" | — | B + C | The sentinel prints **MODULAR for any BOUND**: run_tests.sh:101 gets it at BOUND=60. New sentinel: `TRACE-CHECK <label>: AGREE to N(P)<=<BOUND> (<n> primes, 0 disagreements, sigma irreducible)`. Change it together with verify_evidence.sh:53-55, run_tests.sh:101, run_grh_*.sh, watch_and_relaunch_grh.sh, or have verify_evidence.sh accept both strings for the banked files. |
| grh_14303.m:1-11, 101-103; grh_881.m:1-11, 101-103 (also banked grh_14303_out.txt, grh_881_out.txt) | "GRH-conditional certificate"; "Faltings-Serre/Chebotarev bound (order 10^2-10^3) is far below BOUND. => (under GRH) sigma = rho_f. Hence sigma is modular (Serre over Q(sqrt2))." | false bound | B + C | ">>> traces agree for every good P with N(P) <= 3000 (evidence for sigma = rho_f; not a proof)" |
| run_grh_giants.sh:2, 15, 21; run_grh_shards.sh:8, 14; watch_and_relaunch_grh.sh:3, 16 | "GRH certificates"; "BOUND=400 is already well above the GRH Faltings-Serre bound ~(log cond)^2 ~ 185" | false bound | B + C | "trace checks"; delete the bound sentence |
| verify_evidence.sh:47, 62, 86; run_tests.sh:83-86, 100-101 | "certificate MODULAR"; "GRH certificate from the survivor eigenvector: reproduce 14303.1 MODULAR (small bound)" | naming | B | "trace check AGREE" |

---

## Counts (rows above)

| status | Source 1 | Goal 1 | idx 33 | idx 5 | torsion | total |
|---|--:|--:|--:|--:|--:|--:|
| A only | 3 | 1 | 3 | 2 | 7 | **16** |
| B only | 0 | 0 | 12 | 3 | 15 | **30** |
| C only | 5 | 4 | 15 | 5 | 10 | **39** |
| B + C | 0 | 0 | 1 | 2 | 7 | **10** |
| rows | 8 | 5 | 31 | 12 | 39 | **95** |

Rows that pair an A computation with a C justification (e.g. torsion :177-186) are counted as C.

## Dependency summary

- **Rigorous regardless (A):** HM/GP constructions; Curve-A retraction; all banked finite computations (39/39 survivor = 1, control = 0; 0 disagreements to B; 1225 / 1437 primes for idx 33 / idx 5); the Deligne–Serre existence of a newform agreeing to B (because `grh_kernel.m` asserts the survivor is an eigenvector at every tested prime); ℓ-integrality; the explicit Hecke fields of 881.x (deg 18) and 14303.x (deg 5); Proj σ^τ ≇ Proj σ; Ind ρ̄_f irreducible from f's data.
- **Needs the certificate (B):** every "σ ≅ ρ̄_f", "A[p] ≅ Ind ρ̄_f", "σ modular", "residually modular", "A modular (GRH)", "37 certified". Also "σ comes from a dim-18/dim-5 abelian variety".
- **Does not touch the certificates:** Source 1 entirely; Goal 1 entirely (inert-prime agreement only, with stale counts 25 vs 54); the "not dihedral" probe; the ladic degree sweep; B_f construction work.
- **Wrong independently of GRH (C), the most important:**
  1. "Not from an elliptic curve" for the 4 explicit curves. Hecke-field degree does not exclude a congruent rational form. What is provable, unconditionally, is "no elliptic curve of conductor dividing N".
  2. idx 5 "GRH-conditional modularity is proven" (HANDOFF_ES.md:135). A is bad at 5, so the idx-33 ordinary lifting route never applied.
  3. The "transvection" test in goal2_step3.m / goal2_mod5_idx5.m (`tr² = 4det, tr ≠ 0`) cannot tell a transvection from a scalar. The SL₂(F₄₉) / SL₂(F₂₅) image claims labelled "[proved]" / "rigorous" are unproved as written, and for ρ̄_f only the trace field was computed. This is fixable by a transvection-free Dickson argument on f's Hecke data.
  4. Inducedness of A[7] and A[5] is only verified to finite bounds, yet it is labelled "[proved]". σ_A is not defined without it, and the tex's irreducibility argument for ρ̄_{A,7} is circular.
  5. The tex's "Remark on removing GRH" points at the wrong object: σ̄ = ρ̄_f is modular by construction; what is missing is modularity of σ_A.
  6. The test-gate sentinel prints "MODULAR" at BOUND = 60.
