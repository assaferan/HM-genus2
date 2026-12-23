// curveA_structure.m -- the mod-11 structure of Curve A over K = Q(sqrt5), from banked data.
//
// Checks, with no curve reconstruction (so it is reproducible):
//  (1) On the model behind mod11_frobdata.txt: at every prime the Frobenius characteristic
//      polynomial mod 11 is (x - s)(x - s N(P)) * (quadratic) for some s = +-1.
//  (2) On A_true (curveA_true_model.m, the model of cfe_ingredients.m): s = chi_{-1}(P), the
//      character of K(i)/K, at every prime. So A_true[11]^ss = chi_{-1} + chi_{-1} chi_11 + rho,
//      i.e. A_true (x) chi_{-1} has constituents 1 and chi_11; rho is irreducible over F_11 at
//      the primes where its quadratic factor is irreducible.
//  (3) The level-p newform g (p of norm 66179, Hecke field of degree 5, 11 totally ramified)
//      satisfies a_P(g) = chi_{-1}(P) tr rho(Frob_P) mod the prime above 11 at every prime
//      tested, and is NOT congruent to an Eisenstein series (or its chi_{-1} twist).
// Prints CURVEA-STRUCTURE: PASS on success.  Run from the repo root (~1 min).
SetColumns(0);
load "examples/siegel/mod11_frobdata.txt";
load "examples/siegel/curveA_true_model.m";
K<s5> := QuadraticField(5); OK := Integers(K); PK<X> := PolynomialRing(K);
F := GF(11); R<x> := PolynomialRing(F);
Fprim := PK![K!c : c in FprimSeq];

function PrimeFromTag(p, rid)
    if rid eq -1 then return ideal<OK | p>; end if;
    return ideal<OK | p, s5 - rid>;
end function;
function ChiM1(P) k, red := ResidueClassField(P); return IsSquare(red(OK!-1)) select 1 else -1; end function;
// trace of Frobenius of y^2 = ff at P (after a shift / flip so the reduction is a sextic)
function TraceAt(ff, P)
    k, red := ResidueClassField(P); Rk := PolynomialRing(k); n := Degree(ff); RR := Parent(ff);
    for flip in [0, 1] do
        f0 := flip eq 0 select ff else RR![Coefficient(ff, n-i) : i in [0..n]];
        for sh in [0..20] do
            fp := Rk![red(OK!c) : c in Coefficients(Evaluate(f0, RR.1 + sh))];
            if Degree(fp) eq n and Discriminant(fp) ne 0 then
                return true, #k + 1 - #HyperellipticCurve(fp);
            end if;
        end for;
    end for;
    return false, 0;
end function;

fail := false;
// ---- (1) pair structure on the frobdata model ----
n1 := 0;
for r in frobdata do
    c := r[4]; h := R![c[5], c[4], c[3], c[2], c[1]]; N := F!r[1];
    if exists{s : s in [F!1, F!-1] | h mod ((x - s)*(x - s*N)) eq 0} then n1 +:= 1; end if;
end for;
printf "(1) (x-s)(x-sN) | charpoly, s = +-1: %o / %o primes\n", n1, #frobdata;
if n1 ne #frobdata then fail := true; end if;

// ---- (2) A_true: the sign is chi_{-1} ----
n2 := 0; tot2 := 0; irr := 0; detok := 0; rhotr := [* *];
for r in frobdata do
    P := PrimeFromTag(r[2], r[3]); c := r[4];
    ok, a := TraceAt(Fprim, P); af := -c[2];
    if not ok or af eq 0 then continue; end if;          // delta undetermined
    error if Abs(a) ne Abs(af), "A_true trace differs from frobdata beyond sign at", r[1];
    d := a eq af select 1 else -1;                          // A_true = frobdata model twisted by delta
    ht := R![c[5]*d^4, c[4]*d^3, c[3]*d^2, c[2]*d, c[1]];   // roots multiplied by d
    N := F!r[1]; s := F!ChiM1(P); tot2 +:= 1;
    q, rem := Quotrem(ht, (x - s)*(x - s*N));
    if rem eq 0 then
        n2 +:= 1;
        if ConstantCoefficient(q) eq N then detok +:= 1; end if;
        if IsIrreducible(q) then irr +:= 1; end if;
        Append(~rhotr, <P, -Coefficient(q, 1), s>);
    end if;
end for;
printf "(2) A_true: (x-chi(P))(x-chi(P)N) | charpoly with chi = chi_{-1}: %o / %o; det rho = N at %o; rho irreducible mod P at %o\n",
    n2, tot2, detok, irr;
if n2 ne tot2 or detok ne tot2 or irr eq 0 then fail := true; end if;

// ---- (3) the level-p newform g ----
Pbad := [a[1] : a in Factorization(66179*OK) | Norm(a[1]) eq 66179];
Pbad := [Q : Q in Pbad | Valuation(Discriminant(Fprim), Q) gt 0][1];
M := HilbertCuspForms(K, Pbad, [2, 2]);
D := [d : d in NewformDecomposition(NewSubspace(M)) | Dimension(d) eq 5];
error if #D ne 1, "expected one 5-dimensional newform orbit at level p";
e := Eigenform(D[1]);
a0 := HeckeEigenvalue(e, rhotr[1][1]); E := Parent(a0); OE := Integers(E);
fac := Factorization(11*OE);
error if #fac ne 1 or fac[1][2] ne 5, "11 is not totally ramified in the Hecke field";
k11, red := ResidueClassField(fac[1][1]);
m := 0; eis := 0; tot3 := 0;
for t in rhotr do
    P := t[1]; if Norm(P) gt 1000 or Norm(P + Pbad) ne 1 then continue; end if;
    aP := F!(Integers()!red(OE!HeckeEigenvalue(e, P))); N := F!Norm(P); tot3 +:= 1;
    if aP eq t[3]*t[2] then m +:= 1; end if;
    if aP in {1 + N, t[3]*(1 + N)} then eis +:= 1; end if;
end for;
printf "(3) a_P(g) = chi_{-1}(P) tr rho(Frob_P) at %o / %o primes; Eisenstein-type a_P at %o\n", m, tot3, eis;
if m ne tot3 or eis gt tot3 div 4 then fail := true; end if;

if not fail then print "CURVEA-STRUCTURE: PASS"; end if;
quit;
