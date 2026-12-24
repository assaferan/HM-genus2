// (1,7) analogue of the Horrocks-Mumford and Gross-Popescu pipelines, from
//   N. Manolache, F.-O. Schreyer, "Moduli of (1,7)-polarized abelian surfaces via syzygies",
//   Math. Nachr. 226 (2001) 177-203, arXiv math/9812121.
// The moduli space of (1,7)-polarized abelian surfaces with canonical level structure is
// birational to the Fano threefold V22 of polar hexagons of the Klein quartic, and the
// birational map from P^3 is defined over Q (MS, abstract and (4.10)).  Pipeline:
//   t in P^3(K)  -->  (1,7) surface A_t in P^6, cut out by 21 cubics  -->  period tau
//   -->  principally polarized [tau|I] (7-isogenous to A_t)  -->  genus-2 curve over K.
//
// Formulas, transcribed from the TeX source of arXiv math/9812121:
//  * H_7 on V = C^7 (basis e_j, coordinates x_j, j in Z/7): sigma(x_j) = x_{j-1},
//    tau(x_j) = eps^{-j} x_j (eps = exp(2 pi i/7)); iota(e_j) = -e_{-j}.
//  * Psi(t), the 3x7 matrix of (4.10): its row space is the point psi(t) of G(3,V,eta_klein);
//    psi is biregular on P^3 - {t1 t2 t3 = 0}.
//  * D, the 7 tau-invariant cubics before (4.12).  The source prints the 4th entry as
//    x_2^2x_3 + x_4x_5^5, a typo: the appendix (A5) gives f_4e_0 = x_2^2x_3 + x_5^2x_4.
//  * (4.12): (g_1, g_2, g_3) = D * Psi^t, and the H_7-invariant space of cubics they generate
//    cuts out the surface; by (A5), "all f_j e_k [come] via cyclic permutation, in other words
//    via the action of sigma".  So I_A(3) is spanned by the 21 cubics sigma^k(g_i).
//
// Rationality.  Psi and D have integer coefficients and sigma is a coordinate shift, so for
// t in P^3(K) the 21 cubics have coefficients in K.  The surface carries the Q-rational
// Heisenberg action (shift: a K-rational translation of order 7; diagonal: a mu_7-action), so
// Ker(lambda) contains Z/7 and mu_7 over K, and the principally polarized quotient B has
// B[7]^ss = 1 + chi_7 + sigma_B, up to the quadratic twist lost in the Igusa reconstruction.

D7 := 7;

// The 3x7 matrix Psi(t) of MS (4.10); t = [t0,t1,t2,t3].
function MSPsi(t)
    t0, t1, t2, t3 := Explode(t); R := Universe(t); z := R!0;
    return Matrix(R, 3, 7, [
        -t0*t3, t0*t1 + t2^2, -t3^2, z, t1*t3, -t2*t3, z,
        t1^2 + t0*t3, -t2^2, -t0*t2, -t1*t2, z, t2*t3, z,
        t0*t1^2 + t1*t2^2 + t0^2*t3, t2*t3^2, t1^2*t3 + t0*t3^2, z, z, t0*t2*t3, t1*t2*t3 ]);
end function;

// The vector D of 7 tau-invariant cubics (MS before (4.12), 4th entry corrected from (A5)).
function MSD(X)     // X = [x0..x6]
    x0, x1, x2, x3, x4, x5, x6 := Explode(X);
    return [ x0*x3*x4, x0*x1*x6, x0*x2*x5, x2^2*x3 + x5^2*x4, x1^2*x5 + x6^2*x2,
             x4^2*x6 + x3^2*x1, x1*x2*x4 + x3*x5*x6 - x0^3 ];
end function;

// sigma^k applied to a polynomial in x0..x6: x_j -> x_{j-k}.
function SigmaShift(f, k, X)
    return Evaluate(f, [ X[((j - k) mod D7) + 1] : j in [0..D7-1] ]);
end function;

// The three tau-invariant cubics (g1,g2,g3) = D * Psi^t (MS 4.12).
function MSG(t, X)
    Dv := MSD(X); P := MSPsi([Universe(X)!c : c in t]);
    return [ &+[ P[i][j] * Dv[j] : j in [1..7] ] : i in [1..3] ];
end function;

// The 21 cubics sigma^k(g_i) cutting out A_t in P^6; X = [x0..x6] in a polynomial ring over a
// field containing the t_i.
function MSCubics(t, X)
    G := MSG(t, X);
    return [ SigmaShift(g, k, X) : k in [0..D7-1], g in G ];
end function;

// The Klein quartic in P(V^+) (MS 4.6), basis v1 = e1-e6, v2 = e4-e3, v3 = e2-e5.
function KleinQuartic(v)
    v1, v2, v3 := Explode(v);
    return v1^3*v2 + v2^3*v3 + v3^3*v1;
end function;

// ---- self-test: a K-point gives a smooth surface of degree 14 with Hilbert polynomial 7n^2 ---
procedure MS7SelfTest(: t := [1, 2, 3, 5], p := 10007)
    for F in [* Rationals(), GF(p) *] do
        R := PolynomialRing(F, 7, "grevlex"); X := [R.i : i in [1..7]];
        cs := MSCubics([F!c : c in t], X);
        V := VectorSpace(F, 84);
        mons := MonomialsOfDegree(R, 3);
        M := Matrix(F, [ [ MonomialCoefficient(c, m) : m in mons ] : c in cs ]);
        printf "[%o] 21 cubics, rank %o (expected 21)\n", F, Rank(M);
        I := ideal< R | cs >;
        S := Scheme(ProjectiveSpace(R), I);
        printf "[%o] dimension %o (2), degree %o (14)\n", F, Dimension(S), Degree(S);
        HP := HilbertPolynomial(I);
        printf "[%o] Hilbert polynomial %o (7*n^2)\n", F, HP;
        // tau-invariance of the g_i: every monomial x_a x_b x_c has a + b + c = 0 mod 7
        G := MSG([F!c : c in t], X);
        printf "[%o] g_i tau-invariant: %o\n", F,
            forall{ m : m in Monomials(g), g in G | (&+[ (i-1)*Degree(m, i) : i in [1..7] ]) mod 7 eq 0 };
        if Type(F) eq FldFin then
            printf "[%o] nonsingular: %o\n", F, IsNonsingular(S);
        end if;
    end for;
end procedure;
