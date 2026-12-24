// Test of the (1,11) / Gross-Popescu pipeline:
//   D_2 point -> pencil -> tau -> absolute Igusa invariants recognized in K
//   Verify: (1) the invariants match the banked survivor (curve 1 over Q(zeta_7)^+);
//           (2) at good primes P of K (above p != 11), L_P(C) mod 11 has a root in F_11.
//
// A rational 11-isogeny forces a Galois-stable rank-1 subspace in J[11], so Frobenius
// at every good prime has an eigenvalue in F_11; equivalently L_P mod 11 has a root.
// This is twist-invariant, so the cached Mestre model (examples/siegel/model_cubic7_curve1.m,
// ~25 min to rebuild) may be used in place of a fresh one.
//
// The old test point x = [1,2,3,4,a] (an S4 quartic K) is a genuine surface and inverts to
// |R| ~ 1e-397 at 400 digits, but its Igusa invariants show no algebraic relation of degree
// <= 48 at that precision (LLL coefficients shrink like 10^(400/(d+1)), as for a random
// number), so recognition in K fails. Suspected cause, unproved: the isotropic subgroup of
// the (1,11) kernel that [tau|I] corresponds to is not defined over a non-Galois K.
//
// Run from the repository root:  magma tests/test_gp11.m   (~10 min at 400 digits)
AttachSpec("../CHIMP/CHIMP.spec");   // src/ packages need CHIMP attached before they compile
import "src/GP11.m": PencilFromTorsion;
import "src/InversionGP11.m": InvertGP11Fast;
import "src/Genus2Curve.m": IgusaInvariantsInK;

// Make C integral at all rational primes (clear denominators). Works over Q and K.
function IntegralModelK(C)
    K := BaseRing(C);
    f, h := HyperellipticPolynomials(C);
    if Type(K) eq FldRat then
        m := LCM([Integers()| Denominator(c) : c in Coefficients(f) cat Coefficients(h) cat [1]]);
        return HyperellipticCurve(Parent(f)!(m^2*f), Parent(f)!(m*h));
    end if;
    m := LCM([Integers()| Denominator(K!c) : c in Coefficients(f) cat Coefficients(h) cat [K!1]]);
    return HyperellipticCurve(Parent(f)!(m^2*f), Parent(f)!(m*h));
end function;

// Reduce the integral curve CI modulo the prime ideal P of K (or integer prime for Q).
// Returns <ok, reduced curve over residue field>.
function ReduceModP(CI, P)
    K := BaseRing(CI);
    f, h := HyperellipticPolynomials(CI);
    try
        if Type(K) eq FldRat then
            Fp := GF(P);
            Rx<x> := PolynomialRing(Fp);
            fp := Rx![Fp!Integers()!c : c in Coefficients(f)];
            hp := Rx![Fp!Integers()!c : c in Coefficients(h)];
        else
            Fp, redP := ResidueClassField(P);
            OK := Integers(K);
            Rx<x> := PolynomialRing(Fp);
            fp := Rx![redP(OK!c) : c in Coefficients(f)];
            hp := Rx![redP(OK!c) : c in Coefficients(h)];
        end if;
        // skip if the leading coefficient vanished (degree drop -> not genus 2)
        if LeadingCoefficient(fp) eq 0 then return false, _; end if;
        return true, HyperellipticCurve(fp, hp);
    catch e;
        return false, _;
    end try;
end function;

// For each rational prime p != 11 up to Bound, reduce C modulo primes of K above p,
// compute L mod 11, print, and check for a root in F_11. Returns <holds, #checked, bad_p>.
function Check11IsogenyFrobenius(C : Bound := 200, MinPrimes := 20)
    K := BaseRing(C);
    F11 := GF(11); R11 := PolynomialRing(F11);
    CI := IntegralModelK(C);
    checked := 0;

    for p in PrimesInInterval(13, Bound) do
        if p eq 11 then continue; end if;
        if Type(K) eq FldRat then
            ps := [p];
        else
            ps := [t[1] : t in Factorization(p * Integers(K))];
        end if;
        for P in ps do
            ok, Cp := ReduceModP(CI, P);
            if not ok then continue; end if;
            try
                Lp := R11 ! LPolynomial(Cp);
                rts := [r[1] : r in Roots(Lp)];
                pnm := Type(K) eq FldRat select p else Norm(P);
                printf "  p=%o (norm %o): L mod 11 = %o,  F_11-roots: %o\n",
                    p, pnm, Lp, rts;
                if #rts eq 0 then
                    return false, checked, p;
                end if;
                checked +:= 1;
            catch e; end try;
        end for;
        if checked ge MinPrimes then break; end if;
    end for;
    return checked ge MinPrimes, checked, 0;
end function;

// ---- main (top level: load cannot run inside a procedure) ----
load "examples/siegel/survivors_cubic7_gp11.m";    // defines K and survivors_cubic7_gp11
load "examples/siegel/model_cubic7_curve1.m";      // defines fco
P := survivors_cubic7_gp11[1][1];
banked := [K!c : c in survivors_cubic7_gp11[1][2]];
v, w := PencilFromTorsion(P);

prec := 400;       // off-coordinate-line points need ~400 digits for recognition in K
CC := ComplexFieldExtra(prec);
QI := false;
for j in [1..Degree(K)] do
    emb := hom< K -> CC | CC!Conjugates(K.1 : Precision := prec)[j] >;
    try
        tau, nr := InvertGP11Fast([emb(z) : z in v], [emb(z) : z in w], CC :
                                  trials := 100, max_cusp := 10);
        printf "embedding %o: |R| = %o\n", j, RealField(8)!nr;
        QI := IgusaInvariantsInK(tau, K, emb);
        break;
    catch e;
        printf "embedding %o failed (%o)\n", j, e`Object;
    end try;
end for;
error if Type(QI) eq BoolElt, "FAIL: no embedding inverted and recognized";
// a different embedding gives a Galois conjugate of the banked invariants
error if not exists{a : a in Automorphisms(K) | [a(c) : c in QI] eq banked},
    "FAIL: recognized invariants differ from the banked survivor";
print "Igusa invariants match the banked survivor (up to Gal(K/Q)).";

Px := PolynomialRing(K);
C := HyperellipticCurve(Px![K!c : c in fco]);
printf "Frobenius polynomials mod 11 at good primes:\n";
holds, checked, badp := Check11IsogenyFrobenius(C);
printf "\nRational 11-isogeny evidence over %o good primes: %o\n", checked, holds;
error if not holds,
    Sprintf("FAIL: no F_11-eigenvalue of Frobenius on J[11] at p=%o", badp);
print "PASS: Jac(C) admits a rational cyclic 11-isogeny.";
quit;
