// Driver for the (1,7) / Manolache-Schreyer pipeline:
//   t in P^3(K) (with an embedding emb: K -> CC)  ->  21 cubics  ->  tau
//   ->  genus-2 curve C over K whose Jacobian is 7-isogenous to A_t.
// Some quadratic twist of C has Jac[7]^ss = 1 + chi_7 + sigma (see src/MS7.m).
//
// Usage:
//   K := Rationals(); CC := ComplexFieldExtra(150);
//   C, QI, tau := MS7Curve([1,2,3,5], K, hom<K -> CC | >, CC);
// For a number field K pass emb := hom<K -> CC | CC!r> with r a REAL root of the defining
// polynomial (the residual is then real-analytic in the base point, as in the (1,11) driver).
AttachSpec("../CHIMP/CHIMP.spec");
import "InversionMS7.m": InvertMS7Fast;
import "Genus2Curve.m": Genus2CurveFromTau;

function MS7Curve(t, K, emb, CC : Trials := 100, Verbose := false)
    error if #t ne 4, "MS7Curve: t must be a point of P^3";
    tCC := [emb(K!c) : c in t];
    tau, nr := InvertMS7Fast(tCC, CC : trials := Trials, verbose := Verbose);
    if Verbose then printf "InvertMS7Fast: |R| = %o\n", RealField(8)!nr; end if;
    C, QI := Genus2CurveFromTau(tau, K, emb);
    return C, QI, tau, nr;
end function;
