// large_image.m -- UNCONDITIONAL proof that the image of sigma contains SL_2(F_l), for each of
// the 39 torsion curves.  No GRH: every step is a finite list of Frobenius witnesses plus a cited
// group-theoretic or class-field-theoretic fact.  The argument is written out in
// examples/torsion/large_image_notes.md; the step numbers below refer to it.
//
// Setting.  A = Jac(C) over F = Q(sqrt d), A[l]^ss = 1 + chi_l + sigma, det sigma = chi_l, and for
// a prime P of good reduction with P not above l,
//     tr sigma(Frob_P) = t_P := a_P - 1 - N(P) = -#C(F_P)   (mod l),   det sigma(Frob_P) = N(P).
// G := sigma(G_F) in GL_2(F_l).
//
// Good primes.  We call P "good" if P does not divide 2*l*Disc(C).  Then the given model has smooth
// reduction at P, so A has good reduction at P and sigma is unramified at P (Neron-Ogg-Shafarevich).
// This uses only the model discriminant -- no conductor computation is trusted.
//
//  (1) IRR   a good P with x^2 - t_P x + N(P) irreducible over F_l     => G is in no Borel of GL_2(F_l)
//            + complex conjugation (det = -1, order 2)                  => G is in no non-split Cartan
//            together                                                    => sigma absolutely irreducible
//  (2) DIH   for every nontrivial quadratic character eps of F unramified outside
//            m = prod_{P|2} P^(2e+1) * prod_{P | l*Disc, P odd} P * (both real places),
//            a good P with eps(Frob_P) = -1 and t_P != 0                => G is in no Cartan normaliser,
//            and sigma is not isomorphic to any quadratic twist sigma (x) eps
//  (3) EXC   a good P with t_P^2 != 4N(P) whose projective order (order of the eigenvalue ratio)
//            is >= 6                                                     => H = PG is not A4, S4, A5
//  (4) Serre 1972 Prop. 15 + 16 (Dickson)                               => G contains SL_2(F_l)
//  (+) DET   a good P with N(P) a generator of F_l^*                     => det G = F_l^*, so G = GL_2(F_l)
//
// Usage:  magma examples/torsion/large_image.m                 (all 39 curves)
//         magma idx:=3 BOUND:=5000 examples/torsion/large_image.m
// Sentinels: "LARGE-IMAGE <label>: PROVEN" per curve, "LARGE-IMAGE: ALL PASS (n/n)" at the end.
SetColumns(0);
load "examples/torsion/torsion_data.m";

if not assigned BOUND then BOUND := 5000; end if;
BOUND := StringToInteger(Sprintf("%o", BOUND));
if assigned idx then
    IDXS := [StringToInteger(Sprintf("%o", idx))];
else
    IDXS := [1..#torsion_data];
end if;

// a short printable name for a principal prime (both fields have class number 1)
pname := function(P, K)
    ok, g := IsPrincipal(P);
    return Sprintf("(%o) N=%o", K!g, Norm(P));
end function;

// projective order of an element of GL_2(F_l) with char poly x^2 - t x + n, t^2 != 4n
projorder := function(l, t, n)
    F2 := GF(l, 2); S := PolynomialRing(F2);
    rts := [r[1] : r in Roots(S![F2!n, -F2!t, 1])];
    assert #rts eq 2;
    return Order(rts[1]/rts[2]);
end function;

npass := 0; failed := [];
t0 := Cputime();
for i in IDXS do
    row := torsion_data[i];
    d := row[1]; l := row[2]; lab := row[3]; fc := row[4]; hc := row[5];
    K<a> := NumberField(Polynomial([-d, 0, 1])); OK := MaximalOrder(K);
    R<x> := PolynomialRing(K); Fl := GF(l); RT<T> := PolynomialRing(Fl);
    f := R![K| c[1]+c[2]*a : c in fc]; hh := R![K| c[1]+c[2]*a : c in hc];
    C := HyperellipticCurve(f, hh);
    Disc := Discriminant(C);

    // --- the modulus m: every quadratic character of G_F unramified wherever sigma is unramified
    //     has conductor dividing m (notes, Lemma B).
    m := 1*OK; Sodd := [];
    for pe in Factorization(2*OK) do
        P := pe[1]; e := pe[2];                       // e = e(P/2)
        m := m * P^(2*e + 1);
    end for;
    for pe in Factorization(ideal<OK | l> * ideal<OK | Disc>) do
        if Norm(pe[1]) mod 2 eq 0 then continue; end if;
        m := m * pe[1]; Append(~Sodd, Norm(pe[1]));
    end for;
    Gm, mp := RayClassGroup(m, [1, 2]);
    Q, q := quo<Gm | 2*Gm>;
    r := #Invariants(Q);
    assert &and[iv eq 2 : iv in Invariants(Q)];
    chars := [v : v in CartesianPower([0,1], r) | &or[v[j] eq 1 : j in [1..r]]];
    nchar := #chars;
    // eps_v(P) = (-1)^<v, class of P in Cl_m/2>
    dihw := AssociativeArray();                       // index j in [1..nchar] -> witness string
    left := {1..nchar};

    printf "=== %o  (F = Q(sqrt %o), l = %o)\n", lab, d, l;
    printf "  odd primes allowed to ramify (norms): %o;  2-part P^(2e+1);  both real places\n", Sodd;
    printf "  Cl_m / 2 = (Z/2)^%o  ->  %o nontrivial quadratic characters to exclude\n", r, nchar;

    irr := ""; exc := ""; detw := ""; nprimes := 0; structok := true;
    done := false;
    for pp in PrimesUpTo(BOUND) do
        if pp eq 2 or pp eq l then continue; end if;
        for tup in Factorization(ideal<OK | pp>) do
            P := tup[1];
            if Norm(P) gt BOUND then continue; end if;
            if Valuation(Disc, P) gt 0 then continue; end if;     // keep only good P
            kk, red := ResidueClassField(P); Rk := PolynomialRing(kk);
            Ck := HyperellipticCurve(Rk![red(c) : c in Coefficients(f)],
                                     Rk![red(c) : c in Coefficients(hh)]);
            assert Genus(Ck) eq 2;
            L := LPolynomial(Ck);                     // 1 - a_P X + ...
            aP := -Coefficient(L, 1);
            n := Fl!Norm(P); t := Fl!(aP - 1 - Norm(P));
            nprimes +:= 1;
            // sanity: the 1 + chi + sigma shape of the Frobenius quartic at this P
            cp := RT![Coefficient(L, 4-j) : j in [0..4]];
            if cp ne (T - 1)*(T - n)*(T^2 - t*T + n) then structok := false; end if;

            // (1) irreducible characteristic polynomial over F_l
            if irr eq "" and not IsSquare(t^2 - 4*n) then
                irr := Sprintf("P=%o: t=%o, disc=%o non-square", pname(P, K), t, t^2 - 4*n);
            end if;
            // (3) projective order >= 6
            if exc eq "" and t^2 ne 4*n then
                o := projorder(l, t, n);
                if o ge 6 then
                    exc := Sprintf("P=%o: t=%o, u=t^2/N=%o, projective order %o", pname(P, K), t, t^2/n, o);
                end if;
            end if;
            // (+) N(P) generates F_l^*
            if detw eq "" and Order(n) eq l - 1 then
                detw := Sprintf("P=%o: N(P)=%o mod %o has order %o", pname(P, K), n, l, l - 1);
            end if;
            // (2) dihedral / twist witnesses
            if t ne 0 and #left gt 0 then
                w := [Integers()!c mod 2 : c in Eltseq(q(P @@ mp))];
                for j in left do
                    if (&+[chars[j][k]*w[k] : k in [1..r]]) mod 2 eq 1 then
                        dihw[j] := Sprintf("P=%o (t=%o)", pname(P, K), t);
                        Exclude(~left, j);
                    end if;
                end for;
            end if;
            if irr ne "" and exc ne "" and detw ne "" and #left eq 0 then done := true; break; end if;
        end for;
        if done then break; end if;
    end for;

    printf "  (1) IRR  %o\n", irr eq "" select "** NO WITNESS **" else irr;
    printf "      + complex conjugation: sigma(c)^2 = 1, det sigma(c) = chi_l(c) = -1\n";
    printf "  (2) DIH  %o/%o quadratic characters excluded\n", nchar - #left, nchar;
    for j in [1..nchar] do
        if IsDefined(dihw, j) then
            printf "        eps=%o : %o\n", chars[j], dihw[j];
        end if;
    end for;
    printf "  (3) EXC  %o\n", exc eq "" select "** NO WITNESS **" else exc;
    printf "  (+) DET  %o\n", detw eq "" select "** NO WITNESS **" else detw;
    printf "  good primes used: %o;  1+chi+sigma shape at all of them: %o\n", nprimes, structok;

    if irr ne "" and exc ne "" and #left eq 0 and structok then
        npass +:= 1;
        printf "LARGE-IMAGE %o: PROVEN (image of sigma contains SL_2(F_%o)%o)\n", lab, l,
               detw ne "" select Sprintf("; equals GL_2(F_%o)", l) else "";
    else
        Append(~failed, lab);
        printf "LARGE-IMAGE %o: FAIL\n", lab;
    end if;
    printf "\n";
end for;

printf "time: %o s\n", Cputime(t0);
if #failed eq 0 then
    printf "LARGE-IMAGE: ALL PASS (%o/%o)\n", npass, #IDXS;
else
    printf "LARGE-IMAGE: FAIL (%o/%o; failed %o)\n", npass, #IDXS, failed;
end if;
quit;
