// tests/test_ms7.m -- the (1,7) Manolache-Schreyer pipeline (src/MS7.m, src/InversionMS7.m,
// src/MS7Curve.m) on t = (1:2:3:5) over Q.  Checks:
//  1. the 21 cubics cut out a nonsingular surface of degree 14, Hilbert polynomial 7n^2
//     (mod 10007), and the rows of Psi(t) are isotropic for eta_klein (MS (4.10));
//  2. the theta inversion converges and the recovered genus-2 curve C has, at every good
//     prime p <= 400 (p != 7), (x - s)(x - s p) | charpoly(Frob_p) mod 7 with s = +-1, i.e.
//     Jac(C)[7]^ss = 1 + chi_7 + sigma up to a quadratic twist.
// Sentinel: "PASS: MS7 pipeline".  Needs ../CHIMP; about 2 minutes.
AttachSpec("../CHIMP/CHIMP.spec");
import "src/MS7.m": MSCubics, MSPsi;
import "src/MS7Curve.m": MS7Curve;
SetColumns(0); SetSeed(1);
t := [1, 2, 3, 5];

// 1. algebra
R<y0,y1,y2,t0,t1,t2,t3> := PolynomialRing(Rationals(), 7);
eta := Matrix(R, 7, 7, [0,0,0,0,0,-y1,y0, 0,0,0,0,-y2,0,y1, 0,0,0,-y0,0,0,y2, 0,0,y0,0,y1,-y2,0,
                        0,y2,0,-y1,0,y0,0, y1,0,0,y2,-y0,0,0, -y0,-y1,-y2,0,0,0,0]);
P := MSPsi([t0,t1,t2,t3]);
iso := forall{<i,j> : i, j in [1..3] | (P[i]*eta*Transpose(Matrix(P[j])))[1] eq 0};
F := GF(10007); Rp := PolynomialRing(F, 7, "grevlex");
I := ideal< Rp | MSCubics([F!c : c in t], [Rp.i : i in [1..7]]) >;
S := Scheme(ProjectiveSpace(Rp), I);
Rn<n> := PolynomialRing(Rationals());
alg := iso and Dimension(S) eq 2 and Degree(S) eq 14 and HilbertPolynomial(I) eq 7*n^2 and IsNonsingular(S);
printf "algebra: isotropic %o, dim %o, degree %o, HP %o, smooth %o\n", iso, Dimension(S), Degree(S),
    HilbertPolynomial(I), IsNonsingular(S);

// 2. inversion and the 7-torsion shape
K := Rationals(); CC := ComplexFieldExtra(150);
C, QI, tau, nr := MS7Curve(t, K, hom<K -> CC | >, CC : Trials := 200);
printf "inversion residual %o\n", RealField(6)!nr;
Cm := C; try Cm := ReducedMinimalWeierstrassModel(C); catch e; end try;
Dsc := Integers()!Discriminant(Cm);
good := 0; tot := 0;
for p in PrimesInInterval(3, 400) do
    if p eq 7 or Dsc mod p eq 0 then continue; end if;
    cp7 := ChangeRing(ReciprocalPolynomial(LPolynomial(ChangeRing(Cm, GF(p)))), GF(7));
    tot +:= 1;
    if exists{s : s in [1, -1] | Evaluate(cp7, s) eq 0 and Evaluate(cp7, s*p) eq 0} then good +:= 1; end if;
end for;
printf "1 + chi_7 shape at %o/%o good primes\n", good, tot;
if alg and nr lt 1e-100 and tot gt 50 and good eq tot then
    print "PASS: MS7 pipeline (21 cubics, inversion, Jac[7]^ss = 1 + chi_7 + sigma up to twist)";
end if;
quit;
