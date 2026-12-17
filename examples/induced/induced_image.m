// induced_image.m -- UNCONDITIONAL proof (no GRH, no transvections) that the residual
// representation sigma = rhobar_{f,lambda} : G_F -> GL_2(k_lambda) of the Hilbert newform f used
// for the induced examples has image containing SL_2(k_lambda), and that
// Proj sigma^tau is not isomorphic to Proj sigma (tau = the generator of Gal(F/Q)).
//
//   idx 33 : F = Q(sqrt10), p = 7, f = orbit 10 of S_(2,2)(P2^2 P3 P5^3)  (norm 1500), k = F_49
//   idx 5  : F = Q(sqrt2),  p = 5, f = orbit 6  of S_(2,2)(P2^3 P5^2)     (norm 5000), k = F_25
//
// The argument is in examples/induced/induced_image_notes.md.  In short:
//  * Traces come from f, not from the curve: for a prime P of F with P not dividing p*level,
//    sigma is unramified at P and char poly sigma(Frob_P) = x^2 - (a_P(f) mod lambda) x + N(P),
//    with a_P(f) the EXACT Hecke eigenvalue in the Hecke field E (an algebraic integer), reduced
//    modulo the prime lambda | p of E.
//  * det sigma = chi_p (arithmetic Frobenius; the .tex writes eps^{-1} with geometric Frobenius,
//    see the notes) has values in F_p^*, and F_p^* consists of squares in k (k = F_{p^2}).
//    So for g in G = sigma(G_F), s = g / sqrt(det g) lies in SL_2(k), and Gt := (scalars*G) cap
//    SL_2(k) contains, for each good P, an element with tr(s)^2 = u_P := a_P^2 / N(P).
//  * (MAX) For every conjugacy class of maximal subgroups M of SL_2(k) (Magma's
//    MaximalSubgroups), a good P with u_P not of the form tr(m)^2, m in M.  So Gt lies in no
//    maximal subgroup: Gt = SL_2(k).  Hence scalars*G contains SL_2(k), and
//    G contains [G,G] = [scalars*G, scalars*G] contains [SL_2(k),SL_2(k)] = SL_2(k).
//    This needs no citation of Dickson; the Dickson-style witnesses (IRR, SPL, EXC, SUB) are
//    printed as well, as the human-readable form of the same exclusion.
//  * (DET) a good P with N(P) generating F_p^*: det G = F_p^*, so G = {g : det g in F_p^*}
//    and sigma(G_{F(zeta_p)}) = G cap SL_2(k) = SL_2(k).
//  * (TAU) a rational prime l = P P' split in F, P, P' good, with a_P'(f) not in {+-a_P(f)} mod
//    lambda.  Then Proj sigma^tau is not Proj sigma (else sigma^tau = sigma (x) chi with chi^2 = 1,
//    chi unramified at P, and a_P' = chi(Frob_P) a_P).  In particular sigma^tau is not sigma, so
//    Ind_F^Q sigma is absolutely irreducible.
//  * (LAM) which lambda: the script runs the proof for every prime lambda | p of E and reports,
//    for each, whether a_P + a_P' = a_l(A) mod lambda at the split l < 400 (this identifies the
//    lambda used by goal2_grh.m / goal2_mod5_idx5.m; it is NOT part of the image proof).
//
// Usage:  magma examples/induced/induced_image.m
// Sentinels: "INDUCED-IMAGE <label> lambda=<i>: PROVEN ..." per (form, lambda),
//            "INDUCED-IMAGE: ALL PASS (k/k)" at the end (k = number of examples whose
//            A-matching lambda was proven).
SetColumns(0);

if not assigned BOUND then BOUND := 400; end if;
BOUND := StringToInteger(Sprintf("%o", BOUND));

// description of a maximal subgroup of SL_2(F_q) by its order (q odd, q = p^2 here)
descr := function(ord, q, p)
    if ord eq q*(q-1) then return "Borel";
    elif ord eq 2*(q-1) then return "N(split Cartan)";
    elif ord eq 2*(q+1) then return "N(nonsplit Cartan)";
    elif ord eq 2*p*(p^2-1) then return Sprintf("SL_2(F_%o).2 (subfield)", p);
    elif ord eq p*(p^2-1) then return Sprintf("SL_2(F_%o) (subfield)", p);
    elif ord eq 24 then return "2.A_4";
    elif ord eq 48 then return "2.S_4";
    elif ord eq 120 then return "2.A_5";
    else return "?"; end if;
end function;

pname := function(P, K)
    ok, g := IsPrincipal(P);
    if ok then return Sprintf("(%o) N=%o", K!g, Norm(P)); end if;
    a, b := TwoElement(P);
    return Sprintf("(%o, %o) N=%o", a, K!b, Norm(P));
end function;

// the whole proof for one example; returns <#lambda proven, matching lambda proven?>
ProveExample := function(lab, d, p, levfun, orb, hdeg, fc, badA)
    printf "==================== %o ====================\n", lab;
    F<w> := QuadraticField(d); OF := Integers(F);
    lev := levfun(OF);
    printf "F = Q(sqrt %o), p = %o, orbit %o, level norm %o = %o\n", d, p, orb, Norm(lev),
           [<pname(pe[1], F), pe[2]> : pe in Factorization(lev)];
    t0 := Cputime();
    M := HilbertCuspForms(F, lev, [2,2]);
    D := NewformDecomposition(NewSubspace(M));
    V := D[orb]; ef := Eigenform(V); E := HeckeEigenvalueField(V); OE := Integers(E);
    printf "  newform space: %o orbits; orbit %o has Hecke field E of degree %o (%.1o s)\n",
           #D, orb, Degree(E), Cputime(t0);
    printf "  E = Q(e), e a root of %o\n", DefiningPolynomial(E);
    assert Degree(E) eq hdeg;

    // good primes of F: P not dividing p * level
    bad := p*lev;
    goodP := [P : P in PrimesUpTo(BOUND, F) | Valuation(bad, P) eq 0];
    aP := AssociativeArray();
    for P in goodP do aP[P] := OE ! HeckeEigenvalue(ef, P); end for;   // exact, integral
    printf "  exact Hecke eigenvalues at %o good primes of norm <= %o (%.1o s)\n",
           #goodP, BOUND, Cputime(t0);

    // curve, for identifying lambda only
    Px<x> := PolynomialRing(Rationals());
    C := HyperellipticCurve(&+[fc[i]*x^(i-1) : i in [1..#fc]]);
    aA := AssociativeArray();
    for l in PrimesInInterval(3, BOUND) do
        if l in badA then continue; end if;
        aA[l] := l + 1 - #ChangeRing(C, GF(l));
    end for;

    lams := [pe[1] : pe in Factorization(p*OE)];
    printf "  primes lambda | %o of E: %o, residue degrees %o\n", p, #lams,
           [Degree(ResidueClassField(L)) : L in lams];
    nproven := 0; matchproven := false; nmatch := 0;
    for il in [1..#lams] do
        lam := lams[il];
        k, red := ResidueClassField(lam); q := #k; Fp := GF(p);
        la, lb := TwoElement(lam);
        printf "\n  --- lambda #%o = (%o, %o) (residue field F_%o) ---\n", il, E!la, E!lb, q;
        if q le p^2 then printf "  k = F_%o = F_%o[k.1], k.1 a root of %o\n", q, p, DefiningPolynomial(k); end if;
        // (LAM) does this lambda match A?  (not part of the proof)
        nsp := 0; nag := 0;
        for l in Keys(aA) do
            fl := Factorization(l*OF);
            if #fl ne 2 then continue; end if;
            if not &and[IsDefined(aP, pe[1]) : pe in fl] then continue; end if;
            nsp +:= 1;
            if red(aP[fl[1][1]]) + red(aP[fl[2][1]]) eq k!aA[l] then nag +:= 1; end if;
        end for;
        matches := (nsp gt 0 and nag eq nsp);
        if matches then nmatch +:= 1; end if;
        printf "  (LAM) a_P + a_P' = a_l(A) mod lambda at %o/%o split l <= %o: %o\n",
               nag, nsp, BOUND, matches select "this is the lambda matching A" else "not the A-lambda";

        if q ne p^2 then
            printf "  residue field is not F_%o: not the representation of the write-ups; skipped\n", p^2;
            continue;
        end if;

        // witness data: for each good P, t = a_P mod lambda, n = N(P) mod p, u = t^2/n
        wit := [];
        for P in goodP do
            t := red(aP[P]); n := k!Norm(P);
            Append(~wit, <P, t, n, t^2/n>);
        end for;

        // (MAX) every maximal subgroup class of SL_2(k) misses some u_P
        S := SL(2, k);
        Ms := MaximalSubgroups(S);
        maxok := true;
        printf "  (MAX) SL_2(F_%o) has %o classes of maximal subgroups:\n", q, #Ms;
        for Mx in Ms do
            UM := {Trace(c[3])^2 : c in Classes(Mx`subgroup)};
            j := 0;
            for i in [1..#wit] do
                if wit[i][4] notin UM then j := i; break; end if;
            end for;
            if j eq 0 then
                maxok := false;
                printf "        order %6o  %-26o ** NO WITNESS **\n", Mx`order, descr(Mx`order, q, p);
            else
                e := wit[j];
                printf "        order %6o  %-26o excluded by P=%o: t=%o, u=t^2/N=%o not a tr^2 in M\n",
                       Mx`order, descr(Mx`order, q, p), pname(e[1], F), e[2], e[4];
            end if;
        end for;

        // Dickson-style witnesses (human-readable form of the same exclusion)
        irr := ""; spl := ""; exc := ""; sub := ""; detw := "";
        for e in wit do
            P := e[1]; t := e[2]; n := e[3]; u := e[4]; disc := t^2 - 4*n;
            if irr eq "" and t ne 0 and not IsSquare(disc) then
                irr := Sprintf("P=%o: t=%o, t^2-4N=%o non-square in F_%o", pname(P, F), t, disc, q);
            end if;
            if spl eq "" and t ne 0 and disc ne 0 and IsSquare(disc) then
                spl := Sprintf("P=%o: t=%o, t^2-4N=%o nonzero square", pname(P, F), t, disc);
            end if;
            if exc eq "" and disc ne 0 then
                K2 := ext<k | 2>; R2 := PolynomialRing(K2);
                rts := [r[1] : r in Roots(R2![K2!n, -K2!t, 1])];
                o := Order(rts[1]/rts[2]);
                if o ge 6 then
                    exc := Sprintf("P=%o: u=%o, projective order %o", pname(P, F), u, o);
                end if;
            end if;
            if sub eq "" and u notin sub<k | 1> then
                sub := Sprintf("P=%o: u=t^2/N=%o not in F_%o", pname(P, F), u, p);
            end if;
            if detw eq "" and Order(Fp!Norm(P)) eq p - 1 then
                detw := Sprintf("P=%o: N(P)=%o generates F_%o^*", pname(P, F), Norm(P) mod p, p);
            end if;
        end for;
        printf "  Dickson-style witnesses:\n";
        printf "    IRR (no Borel, no N(split Cartan))   %o\n", irr eq "" select "** none **" else irr;
        printf "    SPL (no N(nonsplit Cartan))          %o\n", spl eq "" select "** none **" else spl;
        printf "    EXC (no 2.A_4, 2.S_4, 2.A_5)         %o\n", exc eq "" select "** none **" else exc;
        printf "    SUB (not in scalars*GL_2(F_%o))       %o\n", p, sub eq "" select "** none **" else sub;
        printf "  (DET) %o\n", detw eq "" select "** NO WITNESS **" else detw;

        // (TAU) Proj sigma^tau != Proj sigma
        tauw := "";
        for l in PrimesUpTo(BOUND) do
            fl := Factorization(l*OF);
            if #fl ne 2 then continue; end if;
            P1 := fl[1][1]; P2 := fl[2][1];
            if not (IsDefined(aP, P1) and IsDefined(aP, P2)) then continue; end if;
            a1 := red(aP[P1]); a2 := red(aP[P2]);
            if a2 ne a1 and a2 ne -a1 then
                tauw := Sprintf("l=%o: a_P=%o, a_P'=%o, a_P' not +-a_P", l, a1, a2);
                break;
            end if;
        end for;
        printf "  (TAU) %o\n", tauw eq "" select "** NO WITNESS **" else tauw;

        if maxok and detw ne "" and tauw ne "" then
            nproven +:= 1;
            if matches then matchproven := true; end if;
            printf "INDUCED-IMAGE %o lambda=%o: PROVEN (im sigma contains SL_2(F_%o), equals {g : det g in F_%o^*}; sigma(G_F(zeta_%o)) = SL_2(F_%o); Proj sigma^tau != Proj sigma)%o\n",
                   lab, il, q, p, p, q, matches select " [A-matching lambda]" else "";
        else
            printf "INDUCED-IMAGE %o lambda=%o: FAIL\n", lab, il;
        end if;
    end for;
    printf "\n  %o: %o lambda(s) of residue degree 2 proven; %o lambda(s) match A; A-matching lambda proven: %o (%.1o s)\n\n",
           lab, nproven, nmatch, matchproven, Cputime(t0);
    return matchproven and nmatch eq 1;
end function;

lev33 := function(OF)
    P2 := Factorization(2*OF)[1][1]; P5 := Factorization(5*OF)[1][1]; P3a := Factorization(3*OF)[1][1];
    return P2^2*P3a*P5^3;
end function;
lev5 := function(OF)
    P2 := Factorization(2*OF)[1][1]; P5 := Factorization(5*OF)[1][1];
    return P2^3*P5^2;
end function;

T0 := Cputime();
res := [];
Append(~res, ProveExample("idx5", 2, 5, lev5, 6, 2, [5,-10,10,0,5,2], {2,5}));
Append(~res, ProveExample("idx33", 10, 7, lev33, 10, 18, [9,60,10,-30,15,-10], {2,3,5,7}));
printf "time: %.1o s\n", Cputime(T0);
npass := #[r : r in res | r];
if npass eq #res then
    printf "INDUCED-IMAGE: ALL PASS (%o/%o)\n", npass, #res;
else
    printf "INDUCED-IMAGE: FAIL (%o/%o)\n", npass, #res;
end if;
quit;
