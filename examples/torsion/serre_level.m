// serre_level.m -- shared by serre_unique.m and serre_gate.m (load it; it defines functions only).
//
// SerreLevel(row) proves an upper bound for the Artin conductor N(sigma) (prime to l) of the
// 2-dimensional piece sigma of A[l]^ss = 1 + chi_l + sigma, A = Jac(C), using only the given
// Weierstrass model and, at the prime p2 | 2 when the model is bad there, Magma's regular model.
// See serre_conditional_notes.md, section "Level".
//
//   n_P(sigma) <= n_P(A[l]) <= n_P(A)                    (subquotient / reduction; P not over l)
//   n_P(A)     <= v_P(Disc_min) - m_P + 1 <= v_P(Disc) - m_P + 1        (Saito + Liu)
//
// where Disc is the genus-2 discriminant of the integral model (Magma's Discriminant(C), the
// normalisation 2^-12 disc(4f+h^2) used by Liu) and m_P is the number of geometric components of
// the special fibre of the MINIMAL regular model.  We only use m_P = 1 (always valid: the bound
// n_P(A) <= v_P(Disc)) except at p2 for the two curves that are bad at 2 (881.x, 4057.x), where
// we take m_P from Magma's RegularModel after checking that it is minimal.
//
// Returns a record with: ok (bool), why (string on failure), the field data, the curve, the
// odd base ideal used by kernel_torsion.m, p2, the provable 2-exponent e2, Disc.

SerreRec := recformat< ok, why, d, l, lab, K, OK, C, f, h, Disc, base, p2, e2, info >;

function SerreLevel(row)
    d := row[1]; l := row[2]; lab := row[3]; fc := row[4]; hc := row[5]; cc := row[7];
    K<a> := QuadraticField(d); OK := Integers(K); R<x> := PolynomialRing(K);
    f := R![K| c[1]+c[2]*a : c in fc]; hh := R![K| c[1]+c[2]*a : c in hc];
    C := HyperellipticCurve(f, hh);
    r := rec< SerreRec | ok := false, why := "", d := d, l := l, lab := lab, K := K, OK := OK,
                         C := C, f := f, h := hh >;
    // the model must be integral for the discriminant bound to apply
    if not forall{c : c in Coefficients(f) cat Coefficients(hh) | IsIntegral(c)} then
        r`why := "model not integral"; return r;
    end if;
    Disc := Discriminant(C); r`Disc := Disc;
    DI := Disc*OK;
    p2 := Factorization(2*OK)[1][1]; r`p2 := p2;
    if Factorization(2*OK) ne [<p2, 2>] then r`why := "2 not ramified as p2^2"; return r; end if;
    // l unramified in F and l prime to Disc (so A has good reduction at every v | l)
    if exists{t : t in Factorization(l*OK) | t[2] gt 1} then r`why := "l ramified in F"; return r; end if;
    if exists{t : t in Factorization(l*OK) | Valuation(DI, t[1]) gt 0} then
        r`why := "A may be bad at a prime above l"; return r;
    end if;
    // odd part of the discriminant bound
    Lodd := 1*OK;
    for t in Factorization(DI) do
        if t[1] ne p2 then Lodd := Lodd * t[1]^t[2]; end if;
    end for;
    // the base ideal kernel_torsion.m used (Hugo's ideal over Q(sqrt2); odd part of Conductor(C) over Q(sqrt3))
    if d eq 2 then
        base := ideal<OK | cc[1]+cc[2]*a>;
    else
        base := 1*OK;
        for pe in Factorization(Conductor(C)) do
            if pe[1] ne p2 then base := base * pe[1]^pe[2]; end if;
        end for;
    end if;
    r`base := base;
    if Lodd ne base then
        r`why := Sprintf("odd discriminant bound (norm %o) differs from the matched base (norm %o)",
                         Norm(Lodd), Norm(base));
        return r;
    end if;
    // 2-part
    v2 := Valuation(DI, p2);
    if v2 eq 0 then
        r`e2 := 0; r`info := "good at p2 (v_p2(Disc)=0)";
    else
        RM := RegularModel(C, p2);
        IM := IntersectionMatrix(RM);
        m := Nrows(IM);
        // Magma's Conductor(C,p2) is v_p2(Disc) - (sum of geometric splitting degrees) + 1 on this
        // same regular model; equality with v2 - m + 1 forces every splitting degree to be 1, i.e.
        // every component is geometrically irreducible with constant field F_2.
        cMagma := Conductor(C, p2);
        if cMagma ne v2 - m + 1 then
            r`why := Sprintf("components not all geometrically irreducible (Conductor %o, v2 %o, m %o)", cMagma, v2, m);
            return r;
        end if;
        // minimality: with constant field F_2, a component is exceptional iff it is P^1 with E^2 = -1.
        if exists{i : i in [1..m] | IM[i,i] ge -1} then
            r`why := "regular model may not be minimal (a component has self-intersection >= -1)";
            return r;
        end if;
        r`e2 := v2 - m + 1;
        r`info := Sprintf("v_p2(Disc)=%o, minimal regular model has m=%o components (all self-int <= -2, mults %o), Phi=%o",
                          v2, m, Multiplicities(RM), Invariants(ComponentGroup(RM)));
    end if;
    r`ok := true;
    return r;
end function;

// Fingerprint t_P = -#C(F_P) mod l at good primes: P not over 2 or l, and P prime to Disc
// (so the model reduces to a smooth genus-2 curve and A has good reduction at P).
// Same ordering as kernel_torsion.m.
function SerreFingerprint(r, NCOND, PBOUND)
    fp := []; Fl := GF(r`l); DI := r`Disc * r`OK;
    for pp in PrimesUpTo(PBOUND) do
        if #fp ge NCOND then break; end if;
        if pp eq 2 or pp eq r`l then continue; end if;
        for tup in Factorization(pp*r`OK) do
            P := tup[1];
            if Valuation(DI, P) ne 0 then continue; end if;
            k, red := ResidueClassField(P); Rk := PolynomialRing(k);
            Ck := HyperellipticCurve(Rk![red(c) : c in Coefficients(r`f)], Rk![red(c) : c in Coefficients(r`h)]);
            assert Genus(Ck) eq 2;
            Append(~fp, <P, Fl!(-#Ck)>);
            if #fp ge NCOND then break; end if;
        end for;
    end for;
    return fp;
end function;

// Number of ideal divisors of an ideal.
function NumDivisors(I)
    return &*[Integers()| t[2] + 1 : t in Factorization(I)];
end function;
