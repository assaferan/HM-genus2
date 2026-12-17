// torsion_points.m -- proves premise (H) of large_image_notes.md: for each of the 39 torsion curves
// C/F, A = Jac(C) has an F-rational point of exact order l.  The point is an explicit divisor class D
// recorded in examples/torsion/torsion_points_data.m (found by find_torsion_points.m); this script
// rebuilds D from the recorded data and checks, by exact arithmetic in J(F) (Cantor's algorithm over
// the number field F, no floating point and no reduction mod primes):
//     the recorded points lie on C  (resp. u | v^2 + h v - f for a Mumford pair),
//     D != 0  and  l*D = 0.
// Since l is prime, D then has exact order l, so Z/l = <D> is a G_F-stable subgroup of A[l] with
// trivial action.  The deduction A[l]^ss = 1 + chi_l + sigma, det sigma = chi_l, is in
// large_image_notes.md ("Premise (H)").
//
// Usage:  magma examples/torsion/torsion_points.m
// Sentinels: "TORSION-POINT <label>: VERIFIED" per curve, "TORSION-POINTS: ALL PASS (n/39)" at the end.
SetColumns(0);
load "examples/torsion/torsion_data.m";
load "examples/torsion/torsion_points_data.m";
assert #torsion_points eq #torsion_data;

npass := 0; failed := [];
t0 := Cputime();
for i in [1..#torsion_data] do
    row := torsion_data[i];
    d := row[1]; l := row[2]; lab := row[3]; fc := row[4]; hc := row[5];
    K<a> := QuadraticField(d); R<x> := PolynomialRing(K);
    el := func< c | K!(c[1] + c[2]*a) >;
    f := R![el(c) : c in fc]; hh := R![el(c) : c in hc];
    C := HyperellipticCurve(f, hh); J := Jacobian(C);
    tp := torsion_points[i];
    ok := tp[1] eq lab;                                  // data in the same order as torsion_data
    desc := "";
    if ok and tp[2] eq "pts" then
        P := C![el(c) : c in tp[3][1]]; Q := C![el(c) : c in tp[3][2]];   // errors if not on C
        D := J![P, Q];                                   // the class of P - Q
        desc := Sprintf("D = [P - Q], P = %o, Q = %o", P, Q);
    elif ok and tp[2] eq "mumford" then
        u := R![el(c) : c in tp[3][1]]; v := R![el(c) : c in tp[3][2]];
        ok := IsDivisibleBy(v^2 + hh*v - f, u) and #Factorization(u) eq 1;
        D := J![u, v];
        desc := Sprintf("D = [E - D_inf], E: u = %o, y = %o", u, v);
    else
        ok := false;
    end if;
    if ok then
        ok := (D ne J!0) and (l*D eq J!0);
    end if;
    printf "%-10o l=%o  %o\n", lab, l, desc;
    if ok then
        printf "           Mumford rep of D: %o\n", D;
        printf "TORSION-POINT %o: VERIFIED (D != 0, %o*D = 0 in J(Q(sqrt %o)))\n", lab, l, d;
        npass +:= 1;
    else
        printf "TORSION-POINT %o: FAIL\n", lab; Append(~failed, lab);
    end if;
end for;
printf "time: %o s\n", Cputime(t0);
if #failed eq 0 then
    printf "TORSION-POINTS: ALL PASS (%o/%o)\n", npass, #torsion_data;
else
    printf "TORSION-POINTS: FAIL (%o/%o; failed %o)\n", npass, #torsion_data, failed;
end if;
quit;
