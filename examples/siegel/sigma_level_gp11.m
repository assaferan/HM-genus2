// sigma_level_gp11.m -- is sigma ramified at the odd bad primes of a (1,11) survivor?
//
// For each survivor (D_2 point, absolute Igusa invariants in K) of search_gp11_field.m:
//   1. model-free: minimal Igusa-Clebsch invariants, odd potentially bad primes P with
//      v_P(I10);  primes with 11 | v_P(I10) need no test;
//   2. with a model (Mestre on the minimal invariants, ~20 min over a cubic field): the
//      quadratic twist making A[11]^ss = 1 + chi_11 + sigma exact (checked: sign +1 at every
//      good prime used), local minimization, and the a_P(E_P) test of src/GP11Level.m.
// sigma has a small (2-power) Serre level only if every odd P is "good", "11 | v(Disc)" or
// "UNRAMIFIED".
//
// Run from the repo root:
//   magma -b examples/siegel/sigma_level_gp11.m                 (survivors_cubic7_gp11.m)
//   magma -b SURV:=<file> LIST:=survivors_cubic7_gp11 IDX:=1 MODEL:=<cache file> examples/siegel/sigma_level_gp11.m
// The survivors file must define K and the list named by LIST.
AttachSpec("../CHIMP/CHIMP.spec");
import "src/GP11Level.m": MinimalIC, SigmaOddBadPrimes, SignAt, TwistDelta, SigmaAt;
SetColumns(0);
if not assigned SURV then SURV := "examples/siegel/survivors_cubic7_gp11.m"; end if;
if not assigned LIST then LIST := "survivors_cubic7_gp11"; end if;
if not assigned IDX then IDX := 1; else IDX := StringToInteger(IDX); end if;
// load needs a literal path, so read the file and evaluate it, returning K and the list
tmp := eval (Read(SURV) cat "\nreturn <K, " cat LIST cat ">;");
K := tmp[1]; surv := tmp[2];
OK := Integers(K); Px<x> := PolynomialRing(K);
s := surv[IDX];
QI := [K!c : c in s[2]];
bad, unf := SigmaOddBadPrimes(QI, K);
printf "survivor %o, P = %o\n", IDX, s[1];
printf "odd potentially bad primes (N(P), v(I10)): %o%o\n", [<b[2], b[3]> : b in bad],
       #unf gt 0 select Sprintf("; UNFACTORED cofactor %o", unf) else "";
totest := [b : b in bad | b[3] mod 11 ne 0];
if #totest eq 0 then
    print "every odd bad prime has 11 | v(I10): sigma unramified outside 2 and 11";
else
    // MODEL:=<file> caches the Mestre model (written on the first run, read afterwards)
    if assigned MODEL and System("test -s " cat MODEL) eq 0 then
        fco := eval (Read(MODEL) cat "\nreturn fco;");
        f := Px![K!c : c in fco];
    else
        t0 := Cputime();
        C := HyperellipticCurveFromIgusaClebsch([K!c : c in MinimalIC(QI, K)]);
        printf "Mestre model in %os\n", Cputime(t0);
        f, h := HyperellipticPolynomials(C); assert h eq 0;
        if assigned MODEL then
            PrintFile(MODEL, "fco := " cat Sprint([Eltseq(K!c) : c in Coefficients(f)]) cat ";" : Overwrite := true);
        end if;
    end if;
    m := LCM([Denominator(c) : c in Coefficients(f)]);
    f := Px![OK!c : c in Coefficients(m^2*f)];
    ok, delta, nd := TwistDelta(f, K);
    error if not ok, "no quadratic twist matches the Frobenius signs";
    ft := Px![OK!c : c in Coefficients(delta*f)];
    Dt := OK!Discriminant(ft); signs := [];
    for p in PrimesUpTo(400) do
        if p eq 11 then continue; end if;
        for Q in Decomposition(OK, p) do
            if Norm(Q[1]) le 400 and Valuation(Dt, Q[1]) eq 0 then Append(~signs, SignAt(ft, Q[1])); end if;
        end for;
    end for;
    printf "twist from %o sign constraints; twisted model: %o primes with sign +1, %o with -1\n",
           nd, #[e : e in signs | e eq 1], #[e : e in signs | e eq -1];
    error if -1 in signs, "twisted model still has sign -1 somewhere";
    for b in totest do
        verdict := SigmaAt(ft, b[1]);
        printf "  N(P) = %o, v(I10) = %o: %o\n", b[2], b[3], verdict;
    end for;
end if;
print "SIGMA-LEVEL: DONE";
quit;
