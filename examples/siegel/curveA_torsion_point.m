// curveA_torsion_point.m -- A' = A_true (x) chi_{-1} (Curve A over K = Q(sqrt5)) has a K-rational
// point of exact order 11.  This is the premise A'[11]^ss = 1 + chi_11 + sigma' of curveA_serre.m:
// Z/11 = <D> is a G_K-stable line with trivial action, and the Weil pairing gives chi_11 on the
// quotient by its orthogonal (as in examples/torsion/large_image_notes.md, "Premise (H)").
//
// The quintic model y^2 = g(x) below was obtained from y^2 = -Fprim (curveA_true_model.m) by K-linear
// changes of variables (local minimisation, reduction, moving the rational Weierstrass point
// x = 1/2 to infinity); the script re-checks that the two curves are isomorphic over K, then
// checks D != 0 and 11*D = 0 by exact Cantor arithmetic in J(K).  The point D was found by
// inverting the analytic Jacobian at the real 11-torsion points in both real embeddings and
// recognising the Mumford coefficients in K (search not included; the check is exact).
// Prints CURVEA-TORSION: VERIFIED on success.  Run from the repo root (a few seconds).
SetColumns(0);
load "examples/siegel/curveA_true_model.m";
gseq := [
[ 7441992, -3328160 ],
[ 42687772, -19090552 ],
[ 121499732, -54336332 ],
[ 196151492, -87721614 ],
[ 374189049/2, -83671215 ],
[ 299537289/4, -33489287 ]
];
K<s5> := QuadraticField(5); PK<x> := PolynomialRing(K);
g := PK![K!c : c in gseq];
C := HyperellipticCurve(g);
Cprime := HyperellipticCurve(-PK![K!c : c in FprimSeq]);
iso := IsIsomorphic(C, Cprime);
printf "y^2 = g is K-isomorphic to y^2 = -Fprim: %o\n", iso;
J := Jacobian(C);
u := x^2 + (-14*s5 - 30)*x - 4*s5 - 8;
v := (-1830*s5 + 4092)*x - 1220*s5 + 2728;
oncurve := IsDivisibleBy(v^2 - g, u);
D := J![u, v];
ord11 := D ne J!0 and 11*D eq J!0;
printf "D = [%o, %o]: on the curve %o, D != 0 and 11*D = 0: %o\n", u, v, oncurve, ord11;
if iso and oncurve and ord11 then print "CURVEA-TORSION: VERIFIED (A'(K) has a point of order 11)"; end if;
quit;
