#!/usr/bin/env bash
# run_tests.sh -- the project's test gate (for CI and local use).
#
# Magma NEVER sets a non-zero exit code -- not even on a runtime error -- so this
# script cannot rely on Magma's exit status. Instead each Magma gate must print a
# unique SUCCESS SENTINEL on the happy path; a gate is considered PASS iff its
# combined stdout+stderr contains that sentinel AND contains no Magma error marker.
#
# Usage:   ./run_tests.sh
# Env:     RUN_CHIMP_TESTS=0   skip the CHIMP-dependent full-pipeline test even if ../CHIMP exists
#          MAGMA=/path/to/magma   override the Magma binary
set -u
cd "$(dirname "$0")"

MAGMA="${MAGMA:-magma}"
LOGDIR="$(mktemp -d)"
FAILURES=0
RAN=0

# Magma error markers that must never appear in a passing run.
ERR_RE='Runtime error|error, line|>> *$|Segmentation fault|Internal error|Assertion|Aborted'

pass() { printf '  \033[32mPASS\033[0m  %s\n' "$1"; }
fail() { printf '  \033[31mFAIL\033[0m  %s\n' "$1"; FAILURES=$((FAILURES+1)); }
skip() { printf '  \033[33mSKIP\033[0m  %s\n' "$1"; }

# run_magma <label> <sentinel> <magma-args...>
run_magma() {
  local label="$1" sentinel="$2"; shift 2
  local log="$LOGDIR/$(echo "$label" | tr -c 'A-Za-z0-9' '_').log"
  RAN=$((RAN+1))
  # -b: batch mode (no banner/prompt); </dev/null: never block waiting on stdin.
  "$MAGMA" -b "$@" </dev/null >"$log" 2>&1
  if grep -qiE "$ERR_RE" "$log"; then
    fail "$label (Magma error)"; sed 's/^/      | /' "$log" | grep -iE "$ERR_RE" | head -3; return
  fi
  if ! grep -qF "$sentinel" "$log"; then
    fail "$label (missing sentinel: \"$sentinel\")"; tail -3 "$log" | sed 's/^/      | /'; return
  fi
  pass "$label"
}

echo "== Environment =="
if ! command -v "$MAGMA" >/dev/null 2>&1; then
  echo "  Magma not found (MAGMA=$MAGMA). Cannot run the Magma gate." >&2
  exit 2
fi
echo "  magma: $(command -v "$MAGMA")"
echo "  logs:  $LOGDIR"

echo
echo "== Python (compile only) =="
if command -v python3 >/dev/null 2>&1; then
  py_fail=0
  for f in $(git ls-files '*.py' 2>/dev/null); do
    [ -e "$f" ] || continue
    RAN=$((RAN+1))
    if python3 -m py_compile "$f" 2>"$LOGDIR/py.log"; then pass "py_compile $f"
    else fail "py_compile $f"; sed 's/^/      | /' "$LOGDIR/py.log"; py_fail=1; fi
  done
  [ "$py_fail" = 0 ] || true
else
  skip "python3 not found -- skipping py_compile"
fi

echo
echo "== Dataset transcription (no Magma) =="
# examples/torsion/torsion_data.m vs the source examples.json. Skips when the dataset is not present locally
# (it is collaborators' data and is not committed); everything downstream depends on this
# transcription being faithful, so check it whenever the file is available.
if [ -x ./examples/torsion/verify_transcription.py ] && command -v python3 >/dev/null 2>&1; then
  tr_out=$(./examples/torsion/verify_transcription.py 2>&1)
  case "$tr_out" in
    *"TRANSCRIPTION: ALL PASS"*) RAN=$((RAN+1)); pass "examples/torsion/verify_transcription.py ($(echo "$tr_out" | sed -n 's/^TRANSCRIPTION: ALL PASS (\(.*\))$/\1/p'))" ;;
    *"TRANSCRIPTION: SKIP"*)     skip "examples/torsion/verify_transcription.py -- examples.json not present" ;;
    *)                           RAN=$((RAN+1)); fail "examples/torsion/verify_transcription.py"; echo "$tr_out" | sed 's/^/      | /' ;;
  esac
else
  skip "examples/torsion/verify_transcription.py -- needs python3"
fi

echo
echo "== Banked evidence (no Magma) =="
# Checks evidence/ against examples/torsion/torsion_data.m: every match complete and correctly labelled, every
# certificate MODULAR with 0 disagreements. Guards against banking a stale header from a killed
# run, or transposing a curve with its conjugate. Text-only, well under a second.
RAN=$((RAN+1))
if ev_out=$(./verify_evidence.sh 2>&1) && echo "$ev_out" | grep -q "EVIDENCE: ALL PASS"; then
  pass "verify_evidence.sh ($(echo "$ev_out" | sed -n 's/^EVIDENCE: ALL PASS (\(.*\))$/\1/p'))"
else
  fail "verify_evidence.sh"; echo "$ev_out" | sed 's/^/      | /'
fi

echo
echo "== Magma: self-contained gate (no CHIMP) =="
# Dataset structure + conductor-norm validation over all 39 curves.
run_magma "examples/torsion/validate.m (dataset + 1+chi+sigma structure)" "VALIDATE: ALL PASS" examples/torsion/validate.m
# Kernel-intersection matcher: reproduce the known 14303.1 match (survivor=1, control=0).
run_magma "examples/torsion/test_kernel.m (kernel matcher: 14303.1 survivor/control)" "KERNEL TEST: PASS" examples/torsion/test_kernel.m
# GRH certificate from the survivor eigenvector: reproduce 14303.1 MODULAR (small bound).
run_magma "examples/torsion/grh_kernel.m (14303.1 GRH cert, BOUND=60)" "GRH-KERNEL CERT 14303.1: MODULAR" idx:=3 BOUND:=60 examples/torsion/grh_kernel.m
# Generalized-eigenspace degree bound (§4f): 14303.1 must give dim G = [E_lambda:Q_l] = 5. ~3 s.
run_magma "examples/torsion/ladic_degree.m (14303.1 dim G = 5)" "dimG=5 degree>=5 NOT-ELLIPTIC" idx:=3 examples/torsion/ladic_degree.m
# Hecke matrices must be l-INTEGRAL. This underwrites two things at once: the reduction
# T_P -> T_P mod l that every certificate depends on, and the Hecke-stable Z_(l)-lattice that
# lets Deligne-Serre lift the survivor to a characteristic-0 newform (§4b). ~35 s.
run_magma "examples/torsion/verify_lattice.m (Hecke matrices l-integral)" "LATTICE: ALL PASS" examples/torsion/verify_lattice.m
# Image probe (§4b): sigma must look large-image, not dihedral -- the check that rules out the
# easy unconditional (GRH-free) route. One curve at a small bound; instant.
run_magma "examples/torsion/image_probe.m (14303.1 not dihedral)" "IMAGE PROBE: DONE" idx:=3 BOUND:=200 examples/torsion/image_probe.m

# Unconditional large image (no GRH): sigma has image GL_2(F_l) for all 39 curves (~6 s).
run_magma "examples/torsion/large_image.m (image = GL_2(F_l), 39 curves)" "LARGE-IMAGE: ALL PASS (39/39)" examples/torsion/large_image.m
# Its premise: an explicit F-rational point of order l on each Jacobian (<1 s).
run_magma "examples/torsion/torsion_points.m (rational l-torsion point, 39 curves)" "TORSION-POINTS: ALL PASS (39/39)" examples/torsion/torsion_points.m

# Induced examples (idx 33 mod 7, idx 5 mod 5): rhobar_{f,lambda} has image containing SL_2(F_{p^2}),
# and Proj sigma^tau != Proj sigma, from exact Hecke eigenvalues of f; no GRH (~30 s).
run_magma "examples/induced/induced_image.m (rhobar_f image contains SL_2(F_49), SL_2(F_25))" "INDUCED-IMAGE: ALL PASS (2/2)" examples/induced/induced_image.m
# Conditional theorem (*) of examples/torsion/serre_conditional_notes.md: IF sigma is modular, then
# sigma ~ rhobar_f. Re-proves N(sigma) | L for all 39 curves live (discriminant + minimal regular
# model at p2) and checks the banked uniqueness evidence at that L (evidence/serre, evidence/matches).
run_magma "examples/torsion/serre_gate.m (level bound + unique eigensystem, 39 curves)" "SERRE-UNIQUE: ALL PASS (39/39)" examples/torsion/serre_gate.m
# One live uniqueness run: 881.1 at L = p2^4*P881, absorbing the e=3 old forms (dim 881, ~35 s).
run_magma "examples/torsion/serre_unique.m (881.1 live at L = p2^4*881)" "SERRE-UNIQUE 881.1: PASS" idx:=1 examples/torsion/serre_unique.m
# Curve A (Q(sqrt5), (1,11)): A_true[11]^ss = chi_{-1} + chi_{-1}chi_11 + rho, and rho ~ rhobar_g (x) chi_{-1}
# for the level-p newform g at 146 primes; from banked data, no curve reconstruction (~2 min).
run_magma "examples/siegel/curveA_structure.m (Curve A mod-11 structure)" "CURVEA-STRUCTURE: PASS" examples/siegel/curveA_structure.m
# Curve A twisted by chi_{-1} (A'): conductor exactly P (norm 66179), good at 2 and 11 (exact minimisation);
# image of sigma' = GL_2(F_11) and its eigensystem unique in S_2(P) (~2 min together).
run_magma "examples/siegel/curveA_level.m (A' conductor P)" "CURVEA-LEVEL: PASS" examples/siegel/curveA_level.m
run_magma "examples/siegel/curveA_torsion_point.m (A'(K) has a point of order 11)" "CURVEA-TORSION: VERIFIED" examples/siegel/curveA_torsion_point.m
run_magma "examples/siegel/curveA_serre.m (sigma' image + uniqueness in S_2(P))" "CURVEA-SERRE: PASS" examples/siegel/curveA_serre.m

echo
echo "== Magma: full-pipeline gate (needs CHIMP) =="
if [ "${RUN_CHIMP_TESTS:-1}" != "1" ]; then
  skip "RUN_CHIMP_TESTS=0 -- full-pipeline test disabled"
elif [ -f "../CHIMP/CHIMP.spec" ]; then
  # tests/test.m imports Genus2Curve from src/; it prints "PASS: ..." and errors otherwise.
  run_magma "tests/test.m (x in P^3 -> genus-2 curve, 5-isogeny)" "PASS: Jac(C) admits a rational cyclic 5-isogeny" tests/test.m
  run_magma "tests/test_ms7.m ((1,7) pipeline: t in P^3 -> genus-2 curve, 1+chi_7 shape)" "PASS: MS7 pipeline" tests/test_ms7.m
else
  skip "../CHIMP/CHIMP.spec not found -- full-pipeline test needs CHIMP as a sibling checkout"
fi

echo
echo "== Summary =="
echo "  ran $RAN gate(s), $FAILURES failure(s)"
if [ "$FAILURES" -ne 0 ]; then
  echo "  RESULT: FAIL"; exit 1
fi
echo "  RESULT: PASS"; exit 0
