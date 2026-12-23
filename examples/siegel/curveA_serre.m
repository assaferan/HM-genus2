// curveA_serre.m -- Curve A (K = Q(sqrt5), l = 11) in the conditional theorem (*) of
// examples/torsion/serre_conditional_notes.md.
//
// A' := A_true (x) chi_{-1}, the curve y^2 = -Fprim(x) (curveA_true_model.m).  By
// curveA_torsion_point.m, A'(K) has a point of order 11, so A'[11]^ss = 1 + chi_11 + sigma'; by curveA_level.m, A' has conductor P
// (N(P) = 66179) and good reduction at 2 and at both primes above 11, so N(sigma') | P and
// sigma' has Serre weight 2 (as for the torsion curves, notes section "Weight").
//
// This script proves, from Frobenius witnesses only (no GRH):
//   (I)  the image of sigma' contains SL_2(F_11)  [steps IRR, DIH, EXC of large_image.m], and
//   (U)  the mod-11 eigensystem of sigma' is UNIQUE in S_2(P): the common eigenspace of the
//        fingerprint T_Q's, on Magma's Hecke-stable coordinate lattice, has dimension 1, and
//        S_2(1) = 0 so there are no old forms (criterion of serre_unique.m).
// Hence: IF sigma' is modular (Serre's conjecture over Q(sqrt5)), THEN sigma' ~ rhobar_g for the
// level-P newform g (curveA_structure.m checks that g has these eigenvalues at 146 primes).
//
// Good primes: P not dividing 2*11*Disc(y^2 = Fprim); there the model is smooth, so A_true and
// A' (an unramified twist at odd P) have good reduction.  tr sigma'(Frob_Q) = a_Q(A') - 1 - N(Q)
// with a_Q(A') = chi_{-1}(Q) a_Q(A_true).
// Prints CURVEA-SERRE: PASS on success.  Run from the repo root (~1 min).
SetColumns(0);
load "examples/siegel/curveA_true_model.m";
K<s5> := QuadraticField(5); OK := Integers(K); PK<X> := PolynomialRing(K);
F := -PK![K!c : c in FprimSeq];                   // A'
l := 11; Fl := GF(l); RT<T> := PolynomialRing(Fl);
Disc := Discriminant(HyperellipticCurve(F));
P := [t[1] : t in Factorization(66179*OK) | Valuation(Disc, t[1]) gt 0];
error if #P ne 1, "expected one bad prime of norm 66179"; P := P[1];

projorder := function(t, n)
    F2 := GF(l, 2); S := PolynomialRing(F2);
    rts := [r[1] : r in Roots(S![F2!n, -F2!t, 1])];
    return Order(rts[1]/rts[2]);
end function;
pname := function(Q) _, g := IsPrincipal(Q); return Sprintf("(%o) N=%o", K!g, Norm(Q)); end function;

// ---- good primes and sigma' data ----
data := [];                                        // <Q, t_Q, N(Q) mod l>
structok := true;
for pp in PrimesUpTo(2500) do
    if pp in {2, l} then continue; end if;
    for tup in Factorization(pp*OK) do
        Q := tup[1];
        if Norm(Q) gt 2500 or Valuation(Disc, Q) gt 0 then continue; end if;
        k, red := ResidueClassField(Q); Rk := PolynomialRing(k);
        Ck := HyperellipticCurve(Rk![red(OK!c) : c in Coefficients(F)]);
        Lp := LPolynomial(Ck); aQ := -Coefficient(Lp, 1);
        n := Fl!Norm(Q); t := Fl!(aQ - 1 - Norm(Q));
        cp := RT![Coefficient(Lp, 4 - j) : j in [0..4]];
        if cp ne (T - 1)*(T - n)*(T^2 - t*T + n) then structok := false; end if;
        Append(~data, <Q, t, n>);
    end for;
end for;
Sort(~data, func<a, b | Norm(a[1]) - Norm(b[1])>);
printf "good primes up to norm 2500: %o;  1 + chi_11 + sigma' shape at all: %o\n", #data, structok;

// ---- (I) large image ----
m := (2*OK)^3 * P * &*[t[1] : t in Factorization(l*OK)];   // sigma' unramified outside P, 11
Gm, mp := RayClassGroup(m, [1, 2]);
Qg, q := quo<Gm | 2*Gm>; r := #Invariants(Qg);
chars := [v : v in CartesianPower([0,1], r) | &or[v[j] eq 1 : j in [1..r]]];
left := {1..#chars}; irr := ""; exc := ""; detw := "";
for d in data do
    Q, t, n := Explode(d);
    if irr eq "" and not IsSquare(t^2 - 4*n) then irr := Sprintf("%o t=%o", pname(Q), t); end if;
    if exc eq "" and t^2 ne 4*n and projorder(t, n) ge 6 then
        exc := Sprintf("%o t=%o projective order %o", pname(Q), t, projorder(t, n)); end if;
    if detw eq "" and Order(n) eq l - 1 then detw := pname(Q); end if;
    if t ne 0 and Norm(Q + m) eq 1 then
        w := [Integers()!c mod 2 : c in Eltseq(q(Q @@ mp))];
        for j in left do
            if (&+[chars[j][k]*w[k] : k in [1..r]]) mod 2 eq 1 then Exclude(~left, j); end if;
        end for;
    end if;
end for;
printf "(I) IRR %o\n    DIH %o/%o quadratic characters of conductor | (2)^3 P (11) oo excluded\n    EXC %o\n    DET %o\n",
    irr, #chars - #left, #chars, exc, detw;
imageok := irr ne "" and exc ne "" and #left eq 0 and structok;

// ---- (U) uniqueness at level P ----
fp := [d : d in data | Norm(d[1]) le 200][1..14];
M := HilbertCuspForms(K, P, [2, 2]); dm := Dimension(M);
M1 := HilbertCuspForms(K, 1*OK, [2, 2]);
function Survivor(tw)
    V := VectorSpace(Fl, dm); cur := V; I := IdentityMatrix(Fl, dm);
    for d in fp do
        cur := cur meet Kernel(ChangeRing(Matrix(HeckeOperator(M, d[1])), Fl) - (d[2] + tw)*I);
        if Dimension(cur) eq 0 then break; end if;
    end for;
    return Dimension(cur);
end function;
s := Survivor(0); c := Survivor(1);
// the lattice data exist once a Hecke operator has been computed
ip := M`InnerProductBig; masses := [Integers()| ip[i,i] : i in [1..Nrows(ip)]];
latt := forall{w : w in masses | w mod l ne 0} and
        forall{x : x in Eltseq(M`basis_matrix) cat Eltseq(M`basis_matrix_inv) | Denominator(x) mod l ne 0};
printf "(U) dim S_2(P) = %o, dim S_2(1) = %o; survivor = %o (control %o); lattice = %o (max mass %o)\n",
    dm, Dimension(M1), s, c, latt, Max(masses);
uniqok := s eq 1 and Dimension(M1) eq 0 and latt;

if imageok and uniqok then
    print "CURVEA-SERRE: PASS (image of sigma' contains SL_2(F_11); unique eigensystem in S_2(P), N(P) = 66179)";
end if;
quit;
