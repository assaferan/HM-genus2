// screen_induced_F.m -- find genus-2 curves C over a real quadratic field F = Q(sqrt d) whose
// mod-p representation A[p] (A = Jac C) is INDUCED from a quadratic extension K/F:
//     A[p] ~ Ind_{G_K}^{G_F} sigma,   sigma : G_K -> GL_2(Fbar_p).
// When K is totally real and sigma does not descend to a proper subfield, sigma is a 2-dimensional
// representation over a quartic field (e.g. Q(sqrt2, sqrt3)), where Serre's conjecture is open.
//
// Signature.  If A[p] ~ Ind sigma and eps is the quadratic character of K/F, then for every good
// prime P of F not above p with eps(P) = -1, Frob_P swaps the two summands, so
//     a_P(A) = tr A[p](Frob_P) = 0  (mod p).
// K/F is unramified wherever A[p] is (inertia acts trivially on Ind sigma, hence on K), so eps has
// conductor dividing  m = prod_{v|2} v^(2e+1) * prod_{v | p Disc, v odd} v * oo_1 oo_2.
// We test every nontrivial quadratic character of the ray class group mod m: eps survives if
// a_P = 0 mod p at all of its >= MINWIT witness primes (eps(P) = -1, P good, N(P) <= BOUND).
// A survivor is a candidate, not a proof: the induced structure itself is proved later (as in
// examples/induced/goal2_image.m), and so is the irreducibility / large image of sigma.
//
// For each survivor we report K = F(sqrt alpha): whether K is totally real (so Hilbert forms over K
// apply), whether K/Q is biquadratic, cyclic or non-Galois, and whether C is a base change from Q
// (then sigma tends to descend, and the example is not new).
//
// Usage (from the repo root):
//   magma -b examples/induced/screen_induced_F.m                 control run (gate)
//   magma -b DATA:=path/to/file.m examples/induced/screen_induced_F.m
// where the file defines  screen_data := [* <d, label, fcoeffs, hcoeffs>, ... *]  with coefficients
// [u,v] = u + v*sqrt(d), constant term first (curve y^2 + h y = f).
// Options: PS:="[3,5,7,11,13]", BOUND:=2000, MINWIT:=30.
// Control run sentinel: SCREEN-INDUCED-F: CONTROL PASS.
SetColumns(0);
if not assigned PS then PS := [3, 5, 7, 11, 13]; else PS := eval PS; end if;
if not assigned BOUND then BOUND := 2000; else BOUND := StringToInteger(BOUND); end if;
if not assigned MINWIT then MINWIT := 30; else MINWIT := StringToInteger(MINWIT); end if;

// --- the screen for one curve: returns a list of records <p, alpha, #witnesses, K-type, totally real>
function ScreenCurve(d, fc, hc)
    K<a> := QuadraticField(d); OK := Integers(K); R<x> := PolynomialRing(K);
    el := func< c | K!(c[1] + c[2]*a) >;
    f := R![el(c) : c in fc]; h := R![el(c) : c in hc];
    C := HyperellipticCurve(f, h);
    Disc := Discriminant(C);
    sig := Automorphisms(K)[2];
    // Frobenius traces at good primes
    tr := [];                                   // <P, a_P>
    for q in PrimesUpTo(BOUND) do
        if q eq 2 then continue; end if;
        for t in Factorization(q*OK) do
            P := t[1];
            if Norm(P) gt BOUND or Valuation(Disc, P) ne 0 then continue; end if;
            k, red := ResidueClassField(P); Rk := PolynomialRing(k);
            Ck := HyperellipticCurve(Rk![red(OK!c) : c in Coefficients(f)], Rk![red(OK!c) : c in Coefficients(h)]);
            Append(~tr, <P, Norm(P) + 1 - #Ck>);
        end for;
    end for;
    // is C a base change from Q (Igusa invariants rational)?
    I := G2Invariants(C);
    bc := forall{z : z in I | z eq sig(z)};
    out := [];
    for p in PS do
        // modulus
        m := 1*OK;
        for t in Factorization(2*OK) do m := m * t[1]^(2*t[2] + 1); end for;
        for t in Factorization((p*OK) * (Disc*OK)) do
            if Norm(t[1]) mod 2 ne 0 then m := m * t[1]; end if;
        end for;
        G, mp := RayClassGroup(m, [1, 2]);
        Q, qq := quo<G | 2*G>; r := #Invariants(Q);
        if r eq 0 then continue; end if;
        S := [t[1] : t in Factorization(m)];
        U, mU := SUnitGroup(S);
        sgens := [K!mU(U.i) : i in [1..Ngens(U)]];
        cls := [];                               // classes in Q of the usable primes, with a_P mod p
        for t in tr do
            if Norm(t[1] + m) ne 1 then continue; end if;
            Append(~cls, <[Integers()!c mod 2 : c in Eltseq(qq(t[1] @@ mp))], t[2] mod p eq 0, t[1]>);
        end for;
        for v in CartesianPower([0, 1], r) do
            if forall{j : j in [1..r] | v[j] eq 0} then continue; end if;
            wit := [c : c in cls | (&+[v[j]*c[1][j] : j in [1..r]]) mod 2 eq 1];
            if #wit lt MINWIT or not forall{c : c in wit | c[2]} then continue; end if;
            // identify alpha: an S-unit (S = primes of m) with (alpha/P) = eps(P) on the usable primes
            eps := func< c | (&+[v[j]*c[1][j] : j in [1..r]]) mod 2 >;     // 1 means eps(P) = -1
            alpha := 0;
            for e in CartesianPower([0, 1], #sgens) do
                al := &*[K| sgens[i]^e[i] : i in [1..#sgens]];
                if IsSquare(al) then continue; end if;
                al := al * Denominator(al)^2;                              // same square class, integral
                good := true;
                for c in cls[1..Min(#cls, 80)] do
                    if Valuation(al, c[3]) ne 0 then continue; end if;
                    k, red := ResidueClassField(c[3]);
                    if (IsSquare(red(OK!al)) select 0 else 1) ne eps(c) then good := false; break; end if;
                end for;
                if good then alpha := al; break; end if;
            end for;
            if alpha eq 0 then
                Append(~out, <p, K!0, #wit, "alpha not identified", false, bc>); continue;
            end if;
            totreal := forall{e : e in RealEmbeddings(alpha) | e gt 0};
            // K/Q Galois iff alpha^sig / alpha is a square in F; biquadratic iff alpha * q is a square for some q in Q
            galois := IsSquare(sig(alpha)/alpha);
            ktype := "non-Galois quartic";
            if galois then
                ktype := "cyclic quartic";
                for q in [-1,1,2,3,5,6,7,10,11,13,14,15,-2,-3,-5,-6,-7,-10,-11,-13,-14,-15] do
                    if IsSquare(alpha*q) then ktype := Sprintf("biquadratic, F(sqrt %o)", q); break; end if;
                end for;
                if ktype eq "cyclic quartic" then
                    // rational square class of alpha * N(alpha)-type: test q from the norm's square-free part
                    nq := Squarefree(Integers()!Numerator(Norm(alpha))*Denominator(Norm(alpha)));
                    for q in [nq, -nq] cat [s*t : s in [1,-1,2,-2,3,-3,5,-5], t in PrimeDivisors(Integers()!Norm(m))] do
                        if q ne 0 and IsSquare(alpha*q) then ktype := Sprintf("biquadratic, F(sqrt %o)", q); break; end if;
                    end for;
                end if;
            end if;
            Append(~out, <p, alpha, #wit, ktype, totreal, bc>);
        end for;
    end for;
    return out, #tr;
end function;

procedure Report(label, d, res, ntr)
    printf "%o  (F = Q(sqrt %o), %o good primes)\n", label, d, ntr;
    if #res eq 0 then print "    no induced candidate"; end if;
    for t in res do
        printf "    p = %o: induced from K = F(sqrt(%o)), %o witnesses; %o; totally real %o; base change from Q %o\n",
            t[1], t[2], t[3], t[4], t[5], t[6];
    end for;
end procedure;

load "examples/induced/screen_F_control.m";
load "examples/torsion/torsion_data.m";
if not assigned DATA then
    // ---- control run ----
    ok := true;
    for row in screen_control do
        d, lab, fc, hc, exp := Explode(row);
        res, ntr := ScreenCurve(d, fc, hc); Report(lab, d, res, ntr);
        K<a> := QuadraticField(d);
        hit := exists{t : t in res | t[1] eq exp[1] and t[2] ne 0 and IsSquare(t[2]/exp[2])};
        if not hit then ok := false; printf "    ** expected p = %o, K = F(sqrt %o) not found\n", exp[1], exp[2]; end if;
    end for;
    for i in [1, 3, 28] do                       // negatives: torsion curves (A[l]^ss = 1 + chi + sigma)
        row := torsion_data[i];
        res, ntr := ScreenCurve(row[1], row[4], row[5]); Report(row[3], row[1], res, ntr);
        if #res gt 0 then ok := false; print "    ** unexpected candidate on a negative control"; end if;
    end for;
    if ok then print "SCREEN-INDUCED-F: CONTROL PASS"; end if;
else
    screen_data := eval (Read(DATA) cat "\nreturn screen_data;");
    for row in screen_data do
        res, ntr := ScreenCurve(row[1], row[3], row[4]); Report(row[2], row[1], res, ntr);
    end for;
    print "SCREEN-INDUCED-F: DONE";
end if;
quit;
