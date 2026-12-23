// curveA_level.m -- the conductor of A' = A_true (x) chi_{-1} (Curve A over K = Q(sqrt5)).
//
// A' : y^2 = -Fprim(x), Fprim from curveA_true_model.m.  For every prime Q dividing the
// discriminant of that model we find, by exact Moebius moves x -> (a x + b)/(c x + d) and
// y-rescaling (a "zoom" minimiser), a model that is integral at Q with small v_Q(Disc):
//   * v_Q(Disc) = 0  : A' has good reduction at Q;
//   * v_Q(Disc) = 1  : n_Q(A') <= v_Q(Disc) = 1 (Saito; see examples/torsion/serre_level.m).
// At Q = (2) the y^2 = f form cannot reach v = 0; there we look for h with f = h^2 mod 4 and use
// the model y^2 + h y = (f - h^2)/4, whose discriminant (Liu's normalisation, Magma's
// Discriminant) is 2^-12 disc(f).
// Expected: good at every Q except P of norm 66179, where v = 1.  Hence, for the 2-dimensional
// piece sigma' of A'[11]^ss = 1 + chi_11 + sigma' (curveA_structure.m), N(sigma') | P.
// Also checks good reduction at both primes above 11.
// Prints CURVEA-LEVEL: PASS (N(sigma') | P, norm 66179).  Run from the repo root.
SetColumns(0);
load "examples/siegel/curveA_true_model.m";
K<s5> := QuadraticField(5); OK := Integers(K); PK<x> := PolynomialRing(K);
Fprim := PK![K!c : c in FprimSeq];
F := -Fprim;

function Hom6(f, a, b, c, d)   // (c x + d)^6 f((a x + b)/(c x + d))
    return &+[ Coefficient(f, i) * (a*x + b)^i * (c*x + d)^(6 - i) : i in [0..6] ];
end function;

// minimise y^2 = f at the prime Q (uniformiser pi, a Q-adic unit elsewhere is not needed:
// we only read v_Q).  Moves: x -> pi x + r, x -> 1/(pi x) (flip), then f -> f / pi^(2k).
function MinimiseAt(f, Q)
    _, pi := IsPrincipal(Q);
    k, red := ResidueClassField(Q); Rk := PolynomialRing(k);
    v := func< c | c eq 0 select 10^6 else Valuation(c, Q) >;
    // zoom centres: the multiple roots of f mod Q (all of k when k is tiny)
    function Centres(g)
        if #k le 9 then return [K!(r @@ red) : r in k]; end if;
        gb := Rk![red(OK!c) : c in Coefficients(g)];
        if gb eq 0 then return [K!0]; end if;
        return [K!(r[1] @@ red) : r in Roots(GCD(gb, Derivative(gb)))];
    end function;
    function Clean(g)
        m := Min([v(c) : c in Coefficients(g)]);
        return PK![c / pi^(2*(m div 2)) : c in Coefficients(g)];
    end function;
    vd := func< g | Degree(g) eq 6 select Valuation(Discriminant(g), Q) else 10^6 >;
    f := Clean(f);
    repeat
        improved := false;
        cands := [Clean(Hom6(f, pi, r, 0, 1)) : r in Centres(f)] cat [Clean(Hom6(f, 0, 1, pi, 0))];
        for g in cands do
            if vd(g) lt vd(f) then f := g; improved := true; break; end if;
        end for;
    until not improved;
    return f, vd(f);
end function;

D := Discriminant(HyperellipticCurve(F));
bad := [t[1] : t in Factorization(D*OK)];
P := [Q : Q in bad | Norm(Q) eq 66179];
error if #P ne 1, "expected one prime of norm 66179";
P := P[1];
ok := true;
for Q in bad do
    f, vf := MinimiseAt(F, Q);
    if Norm(Q) mod 2 eq 0 then
        // y^2 + h y = g with h^2 = f mod 4
        k, red := ResidueClassField(Q);
        reps := [K!(r @@ red) : r in k];
        best := 10^6;
        for cs in CartesianPower(reps, 4) do
            h := PK![c : c in cs]; G := f - h^2;
            if forall{c : c in Coefficients(G) | c eq 0 or Valuation(c, Q) ge 2} then
                vh := Valuation(Discriminant(HyperellipticCurve(G/4, h)), Q);
                best := Min(best, vh);
            end if;
        end for;
        vQ := best;
    else
        vQ := Valuation(Discriminant(HyperellipticCurve(f)), Q);
    end if;
    want := Q eq P select 1 else 0;
    printf "  N(Q) = %o : v_Q(Disc) %o -> %o (want %o)\n", Norm(Q), Valuation(D, Q), vQ, want;
    if vQ ne want then ok := false; end if;
end for;
// good at 11: no prime above 11 divides the discriminant
good11 := forall{t : t in Factorization(11*OK) | Valuation(D, t[1]) eq 0};
printf "  good reduction at both primes above 11: %o\n", good11;
if ok and good11 then print "CURVEA-LEVEL: PASS (N(sigma') | P, norm 66179)"; end if;
quit;
