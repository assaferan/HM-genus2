// GP11Level.m -- where is sigma ramified?  For a (1,11) survivor C over a number field K with
// A = Jac(C) and A[11]^ss = psi + psi*chi_11 + sigma (psi quadratic), decide at each odd bad
// prime P whether sigma is ramified at P.
//
// Local argument.  At a prime P of toric rank 1 (one node in the special fibre, v_P(Disc)
// not divisible by 11), the semisimplified D_P-representation A[11]^ss is
//   chi_11 + E_P[11] + 1,
// with E_P the genus-1 normalization of the special fibre, and the unipotent (ramified) part
// of inertia links the chi_11 and 1 pieces.  Globally A[11]^ss = 1 + chi_11 + sigma after the
// twist by psi.  If a_P(E_P) is NOT congruent to 1 + N(P) mod 11, then E_P[11] shares no
// constituent with 1 + chi_11, so sigma|D_P = E_P[11] and sigma is UNRAMIFIED at P.  If
// a_P(E_P) = 1 + N(P) mod 11 the test does not decide; in practice (Q(zeta_7)^+ survivor,
// five primes) this pattern means the toric piece sits in sigma, i.e. sigma is ramified.
// When 11 | v_P(Disc), A[11] itself is unramified at P and nothing needs testing.
//
// Two layers, as in Reduction.m:
//   SigmaOddBadPrimes(QI, K) -- model-free: minimal Igusa-Clebsch invariants and the odd
//       potentially bad primes with v_P(I10); cheap, used to rank survivors.
//   SigmaLevelTest(f, K, bad)  -- needs a model y^2 = f (e.g. from Mestre): finds the
//       quadratic twist making the 1 + chi_11 part exact, minimizes at each P in bad, and
//       applies the a_P(E_P) test.  Mestre over a cubic field takes ~20 min on minimized
//       invariants, so this is run offline on survivors (examples/siegel/sigma_level_gp11.m).

// Minimal (weighted-scaled, integral) Igusa-Clebsch invariants [I2, I4, I6, I10] from the
// absolute Igusa invariants QI = [J2, J4, J6, J8, J10] (any weighted representative).
// Needs class number 1 (scales by generators of prime ideals).
function MinimalIC(QI, K)
    OK := Integers(K);
    J2, J4, J6, J8, J10 := Explode([K!x : x in QI]);
    IC := [8*J2, 4*J2^2 - 96*J4, 8*J2^3 - 160*J2*J4 - 576*J6, 4096*J10];
    w := [1, 2, 3, 5];
    d := LCM([Denominator(c) : c in IC]);
    I := [OK!(IC[i]*d^w[i]) : i in [1..4]];
    g := GCD([Integers()!Norm(c) : c in I | c ne 0]);
    for pr in Factorization(g) do
        for Q in Decomposition(OK, pr[1]) do
            P := Q[1];
            e := Min([Floor(Valuation(I[i], P)/w[i]) : i in [1..4] | I[i] ne 0]);
            if e gt 0 then
                ok, pi := IsPrincipal(P);
                error if not ok, "MinimalIC: class number > 1 not supported";
                I := [OK!(I[i]/pi^(e*w[i])) : i in [1..4]];
            end if;
        end for;
    end for;
    return I;
end function;

// Odd potentially bad primes of the curve with invariants QI, as <P, Norm(P), v_P(I10)>.
// The factorization of Norm(I10) is done with Magma's default (ECM/MPQS); a composite
// cofactor that cannot be split is returned as the second value (so callers can treat it
// as unknown, i.e. reject).
function SigmaOddBadPrimes(QI, K)
    OK := Integers(K);
    I := MinimalIC(QI, K);
    fac, _, unf := Factorization(Integers()!Norm(I[4]) : ECMLimit := 5000, MPQSLimit := 60);
    res := [];
    for pr in fac do
        if pr[1] eq 2 then continue; end if;
        for Q in Decomposition(OK, pr[1]) do
            P := Q[1];
            v10 := Valuation(I[4], P);
            if v10 gt 0 and exists{i : i in [1..3] | Valuation(I[i], P)/[1, 2, 3][i] lt v10/5} then
                Append(~res, <P, Norm(P), v10>);
            end if;
        end for;
    end for;
    return res, (assigned unf) select unf else [];
end function;

// Sign e(P) in {+1,-1} with L_P(C) mod 11 vanishing at e and e/N(P) (psi(Frob_P) = e), or 0
// when undetermined.  f integral over O_K, P good for f.
function SignAt(f, P)
    OK := Integers(BaseRing(Parent(f)));
    k, red := ResidueClassField(P);
    L := LPolynomial(HyperellipticCurve(PolynomialRing(k)![red(OK!c) : c in Coefficients(f)]));
    F11 := GF(11);
    Lb := PolynomialRing(F11)!ChangeRing(L, Integers()); q := F11!Norm(P);
    es := [e : e in [F11 | 1, -1] | Evaluate(Lb, e) eq 0 and Evaluate(Lb, e/q) eq 0];
    if #es ne 1 then return 0; end if;
    return es[1] eq 1 select 1 else -1;
end function;

// The twist: find delta in the S-units (S = primes of the model's discriminant below a bound,
// plus those above 2, 7 and 11 -- Mestre's model is the curve up to an arbitrary quadratic
// twist, which can be ramified at primes of the model's discriminant) whose quadratic
// character matches the signs e(P).  Returns ok, delta, number of sign constraints.
function TwistDelta(f, K : Bound := 1200, Extra := [2, 7, 11])
    OK := Integers(K);
    D := OK!Discriminant(f);
    // A Mestre model can have a discriminant of thousands of digits: factor its norm with
    // bounded effort. Each composite cofactor c left over contributes the generator of
    // gcd(D, c) as one extra generator (exact unless delta is divisible by only some of
    // the primes of c); the caller's sign check catches a wrong twist.
    fac, _, unf := Factorization(Integers()!Abs(Norm(D)) : ECMLimit := 5000, MPQSLimit := 60, Proof := false);
    S := &join([{Q[1] : Q in Decomposition(OK, t[1]) | Valuation(D, Q[1]) gt 0} : t in fac] cat [{}])
         join &join[{Q[1] : Q in Decomposition(OK, p)} : p in Extra];
    S := Setseq(S);
    extra := [];
    for c in (assigned unf select unf else []) do
        ok, g := IsPrincipal(D*OK + c*OK);
        if ok then Append(~extra, K!g); end if;
    end for;
    data := [];
    for p in PrimesUpTo(Bound) do
        if p eq 11 then continue; end if;
        for Q in Decomposition(OK, p) do
            P := Q[1];
            if Norm(P) gt Bound or P in S or exists{g : g in extra | Valuation(g, P) ne 0} then continue; end if;
            e := SignAt(f, P);
            if e ne 0 then Append(~data, <P, e>); end if;
        end for;
    end for;
    U, mU := SUnitGroup(S);
    gens := [K!mU(U.i) : i in [1..Ngens(U)]] cat extra;
    function sym(a, P)
        k, red := ResidueClassField(P);
        return IsSquare(red(OK!(a*Denominator(a)^2))) select 0 else 1;
    end function;
    M := Matrix(GF(2), [[sym(g, d[1]) : d in data] : g in gens]);
    tgt := Vector(GF(2), [d[2] eq 1 select 0 else 1 : d in data]);
    ok, sol := IsConsistent(M, tgt);
    if not ok then return false, K!1, #data; end if;
    delta := &*[K | gens[i]^(Integers()!sol[i]) : i in [1..#gens]];
    return true, delta*Denominator(delta)^2, #data;
end function;

// Local minimization at P: translate a root of high multiplicity (or infinity) by pi and
// rescale by even powers of pi while v_P(Disc) drops.
function LocalMinimalModel(g, P)
    OK := Integers(BaseRing(Parent(g))); Px := Parent(g);
    ok, pi := IsPrincipal(P); k, red := ResidueClassField(P);
    VD := func<h | Valuation(OK!Discriminant(h), P)>;
    function Scale(h)
        mm := Min([Valuation(OK!c, P) : c in Coefficients(h) | c ne 0]);
        b := mm div 2;
        return b gt 0 select Px![OK!(c/pi^(2*b)) : c in Coefficients(h)] else h;
    end function;
    for iter in [1..60] do
        v0 := VD(g); best := g; bv := v0;
        m := Min([Valuation(OK!c, P) : c in Coefficients(g) | c ne 0]);
        if m ge 2 then g := Scale(g); continue; end if;
        // candidate centres: roots of the reduction of g/pi^m of high multiplicity (>= 3 when
        // m = 0; when m = 1 every multiple root is a candidate)
        gb := PolynomialRing(k)![red(OK!(c/pi^m)) : c in Coefficients(g)];
        rts := [r[1] : r in Roots(gb) | r[2] ge (m eq 0 select 3 else 2)];
        for r in rts do
            h := Scale(Evaluate(g, (red^-1)(r) + pi*Px.1));
            if VD(h) lt bv then best := h; bv := VD(h); end if;
        end for;
        gr := Px!Reverse([Coefficient(g, j) : j in [0..6]]);
        h := Scale(Evaluate(gr, pi*Px.1));
        if VD(h) lt bv then best := h; bv := VD(h); end if;
        if bv eq v0 then return g, v0; end if;
        g := best;
    end for;
    return g, VD(g);
end function;

// Verdict at P for an integral, correctly twisted model f: "good", "11 | v(Disc)",
// "UNRAMIFIED", "ramified?" (a_P(E_P) = 1 + N(P) mod 11) or "other reduction".
function SigmaAt(f, P)
    g, v := LocalMinimalModel(f, P);
    if v eq 0 then return "good", g; end if;
    if v mod 11 eq 0 then return "11 | v(Disc)", g; end if;
    OK := Integers(BaseRing(Parent(g)));
    k, red := ResidueClassField(P);
    gb := PolynomialRing(k)![red(OK!c) : c in Coefficients(g)];
    fac := Factorization(gb);
    rep := [t : t in fac | t[2] ge 2];
    if not (#rep eq 1 and Degree(rep[1][1]) eq 1 and rep[1][2] eq 2 and Degree(gb) ge 5) then
        return "other reduction", g;
    end if;
    E := HyperellipticCurve(gb div rep[1][1]^2);
    ap := #k + 1 - #E;
    F11 := GF(11);
    return F11!ap eq F11!(1 + Norm(P)) select "ramified?" else "UNRAMIFIED", g;
end function;
