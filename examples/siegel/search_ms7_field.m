// search_ms7_field.m -- the (1,7) Manolache-Schreyer pipeline over a totally real field K.
//
// Every t in P^3(K) with t1 t2 t3 != 0 gives a (1,7) surface A_t over K (src/MS7.m); unlike the
// (1,11) D_2 search there is no root to find.  The genus-2 curve C recovered from tau has a
// quadratic twist with Jac[7]^ss = 1 + chi_7 + sigma, sigma 2-dimensional with det chi_7.  Over
// a totally real K of degree >= 3 in which 7 is unramified, a curve that does not descend to a
// proper subfield and is potentially good above 7 gives a mod-7 representation sigma over K for
// which Serre's conjecture is open.  (7 is RAMIFIED in Q(zeta_7)^+, so use cubic9 there.)
//
// Stage 1: enumerate t = (t0:t1:t2:1), t_i in a small set S of integers of K, keeping points not
// defined over a proper subfield.  Stage 2: invert at each real embedding until one converges,
// recognize the Igusa invariants in K, keep curves that (a) do not descend to a proper subfield,
// (b) are potentially good at every prime above 7, (c) are geometrically simple.
//
// Run from the repo root:
//   magma -b FIELD:=biquad25 examples/siegel/search_ms7_field.m      K = Q(sqrt2, sqrt5)
//   magma -b FIELD:=cubic9   examples/siegel/search_ms7_field.m      K = Q(zeta_9)^+
//   magma -b FIELD:=quad5    examples/siegel/search_ms7_field.m      K = Q(sqrt5) (sanity check)
// Options: COEF:=1 (S = integral-basis combinations with coefficients in [-COEF, COEF]),
//          MAXPTS:=400 (stage-2 budget), PREC:=200, TRIALS:=150, OUT:=<file>, STAGE1ONLY:=1.
AttachSpec("../CHIMP/CHIMP.spec");
import "src/InversionMS7.m": InvertMS7Fast;
import "src/Genus2Curve.m": IgusaInvariantsInK, GeometricEndomorphismDimension;
import "src/Reduction.m": PrimesAbove;
SetColumns(0);

if not assigned FIELD  then FIELD := "biquad25"; end if;
if not assigned COEF   then COEF := 1; else COEF := StringToInteger(COEF); end if;
if not assigned MAXPTS then MAXPTS := 400; else MAXPTS := StringToInteger(MAXPTS); end if;
if not assigned PREC   then PREC := 200; else PREC := StringToInteger(PREC); end if;
if not assigned TRIALS then TRIALS := 150; else TRIALS := StringToInteger(TRIALS); end if;
if not assigned OUT    then OUT := "ms7_" cat FIELD cat "_survivors.m"; end if;

Qx<X> := PolynomialRing(Rationals());
case FIELD:
    when "biquad25": pol := X^4 - 14*X^2 + 9;            // sqrt2 + sqrt5
    when "biquad213": pol := X^4 - 30*X^2 + 121;         // sqrt2 + sqrt13
    when "biquad513": pol := X^4 - 36*X^2 + 64;          // sqrt5 + sqrt13
    when "cubic7":   pol := X^3 + X^2 - 2*X - 1;         // Q(zeta_7)^+, disc 49
    when "cubic9":   pol := X^3 - 3*X + 1;               // Q(zeta_9)^+, disc 81
    when "quad5":    pol := X^2 - 5;
    else error "unknown FIELD", FIELD;
end case;
K := OptimizedRepresentation(NumberField(pol));
OK := Integers(K); B := Basis(OK);
assert Signature(K) eq Degree(K);
printf "K = %o, disc %o, class number %o\n", DefiningPolynomial(K), Discriminant(OK), ClassNumber(K);
assert forall{t : t in Factorization(7*OK) | t[2] eq 1};       // 7 unramified in K
// Do the elements generate a proper subfield of K?  The degree of Q(elts) is the degree of a
// random integer combination (a primitive element with overwhelming probability); the max over
// three draws is used.  (Testing e in L for the fields returned by Subfields is not reliable.)
function InProperSubfield(elts)
    nz := [e : e in elts | e ne 0];
    if #nz eq 0 then return true; end if;
    d := Max([ Degree(MinimalPolynomial(&+[ Random(-1000, 1000)*e : e in nz ])) : i in [1..3] ]);
    return d lt Degree(K);
end function;

S := [K!&+[c[i]*B[i] : i in [1..#B]] : c in CartesianPower([-COEF..COEF], #B)];
S := Setseq(Set(S));
printf "S has %o elements; stage 1 over %o affine points\n", #S, #S^3;

// ---- stage 1: points t = (t0:t1:t2:1) of P^3(K) off {t1 t2 t3 = 0} ----
pts := [];
for a in S, b in S, c in S do
    P := [K| a, b, c, 1];
    if b eq 0 or c eq 0 then continue; end if;                 // t1 t2 t3 != 0 (t3 = 1)
    if InProperSubfield(P) then continue; end if;
    H := &*[Max([Abs(Conjugates(z)[j]) : z in P]) : j in [1..Degree(K)]];
    Append(~pts, <P, H>);
end for;
Sort(~pts, func<x, y | x[2] - y[2]>);
printf "stage 1: %o genuine points of P^3(K)\n", #pts;
if assigned STAGE1ONLY then quit; end if;

// ---- stage 2: invert, recognize, filter ----
function PotGood7(QI)
    wts := [2,4,6,8,10];
    for p in PrimesAbove(K, 7) do
        if QI[5] eq 0 then return false; end if;
        base := Valuation(QI[5], p) / 10;
        if exists{i : i in [1..4] | QI[i] ne 0 and Valuation(QI[i], p)/wts[i] lt base} then return false; end if;
    end for;
    return true;
end function;
// Odd conductor proxy: product of N(p) over p | ell <= 100, ell not in {2, 7}, at which the Igusa
// valuation criterion fails (ConductorProxy11 in src/Reduction.m skips 11 instead of 7).
function ConductorProxy7(QI : Bound := 100)
    wts := [2,4,6,8,10]; bad := []; sz := 1;
    for ell in PrimesUpTo(Bound) do
        if ell in {2, 7} then continue; end if;
        for p in PrimesAbove(K, ell) do
            if QI[5] eq 0 then continue; end if;
            base := Valuation(QI[5], p) / 10;
            if exists{i : i in [1..4] | QI[i] ne 0 and Valuation(QI[i], p)/wts[i] lt base} then
                Append(~bad, p); sz *:= Norm(p);
            end if;
        end for;
    end for;
    return sz, bad;
end function;
CC := ComplexFieldExtra(PREC);
embs := [hom<K -> CC | CC!Conjugates(K.1 : Precision := PREC)[j]> : j in [1..Degree(K)]];
PrintFile(OUT, Sprintf("// %o: (1,7) survivors <t, Igusa invariants, height, conductor proxy>", FIELD) : Overwrite := true);
nsurv := 0;
for i in [1..Min(MAXPTS, #pts)] do
    P := pts[i][1];
    printf "[%o/%o] H=%o ", i, Min(MAXPTS, #pts), RealField(6)!pts[i][2];
    QI := []; got := false;
    for emb in embs do
        try
            tau, nr := InvertMS7Fast([emb(z) : z in P], CC : trials := TRIALS);
            if nr gt 1e-30 then error "no basin"; end if;
            QI := IgusaInvariantsInK(tau, K, emb); got := true; break;
        catch e; end try;
    end for;
    if not got then print "no embedding converged/recognized"; continue; end if;
    if InProperSubfield(QI) then print "descends to a proper subfield"; continue; end if;
    if not PotGood7(QI) then print "potentially bad at 7"; continue; end if;
    ed := -1; try ed := GeometricEndomorphismDimension(tau); catch e; end try;
    if ed ne 1 then printf "End-dim %o\n", ed; continue; end if;
    sz, bad := ConductorProxy7(QI);
    nsurv +:= 1;
    printf "SURVIVOR, conductor proxy %o\n", sz;
    PrintFile(OUT, Sprintf("<%o, %o, %o, %o>,", P, QI, RealField(6)!pts[i][2], sz));
end for;
printf "MS7-FIELD: %o survivors over %o -> %o\n", nsurv, FIELD, OUT;
quit;
