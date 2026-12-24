// search_gp11_field.m -- the Curve A pipeline over a totally real field K of degree > 2.
//
// Curve A came from a K-point of the sextic D_2 in P^4 (odd 2-torsion points of the
// Gross-Popescu (1,11) family): P -> pencil <v,w> -> (1,11) surface A_P -> numerical period
// tau -> principally polarized [tau|I] -> Igusa invariants recognized in K.  The resulting
// Jacobian is 11-isogenous to A_P, and some twist has A[11]^ss = 1 + chi_11 + sigma with sigma
// 2-dimensional, det sigma = chi_11.  Over a totally real K of degree >= 3 (a Galois cubic, a
// biquadratic field), sigma is a 2-dimensional mod-11 representation for which Serre's
// conjecture is open, provided the curve does not descend to a proper subfield.
//
// Stage 1 (cheap): enumerate x = (x1:x2:x3:1) with x_i in a small set S of integers of K, find
// the K-roots t0 of the quartic Pf(S)(x1,x2,x3,1,t), keep points not defined over a proper
// subfield.  Stage 2: invert each point at every real embedding until one converges, recognize
// the Igusa invariants in K, and keep curves that are (a) not defined over a proper subfield,
// (b) potentially good at every prime above 11, (c) geometrically simple.
//
// Run from the repo root:
//   magma -b FIELD:=biquad25 examples/siegel/search_gp11_field.m      K = Q(sqrt2, sqrt5)
//   magma -b FIELD:=cubic7   examples/siegel/search_gp11_field.m      K = Q(zeta_7)^+
// Options: COEF:=1 (S = integral-basis combinations with coefficients in [-COEF, COEF]),
//          MAXPTS:=400 (stage-2 budget), PREC:=200, TRIALS:=150, OUT:=<file>, STAGE1ONLY:=1,
//          MAXCUSP:=10 (give up on an embedding after this many cusp hits; 0 = never),
//          START:=1, STEP:=1 (stage 2 on points START, START+STEP, ...: split a run over processes),
//          COEFV:="[2,1,1,1]" (per-basis-element bounds), PTSOUT:=<file> / PTSIN:=<file> (save / reload
//          the stage-1 points).
AttachSpec("../CHIMP/CHIMP.spec");
import "src/GP11.m": IntertwiningMatrix, PencilFromTorsion, SurfaceQuadrics;
import "src/InversionGP11.m": InvertGP11Fast;
import "src/Genus2Curve.m": IgusaInvariantsInK, GeometricEndomorphismDimension;
import "src/Reduction.m": PrimesAbove, ConductorProxy11;
import "src/GP11Level.m": SigmaOddBadPrimes;
SetColumns(0);

if not assigned FIELD  then FIELD := "biquad25"; end if;
if not assigned COEF   then COEF := 1; else COEF := StringToInteger(COEF); end if;
if not assigned MAXPTS then MAXPTS := 400; else MAXPTS := StringToInteger(MAXPTS); end if;
if not assigned PREC   then PREC := 200; else PREC := StringToInteger(PREC); end if;
if not assigned TRIALS then TRIALS := 150; else TRIALS := StringToInteger(TRIALS); end if;
if not assigned MAXCUSP then MAXCUSP := 10; else MAXCUSP := StringToInteger(MAXCUSP); end if;
if not assigned START  then START := 1; else START := StringToInteger(START); end if;
if not assigned STEP   then STEP := 1; else STEP := StringToInteger(STEP); end if;
if not assigned OUT    then OUT := "gp11_" cat FIELD cat "_survivors.m"; end if;

Qx<X> := PolynomialRing(Rationals());
case FIELD:
    when "biquad25": pol := X^4 - 14*X^2 + 9;            // sqrt2 + sqrt5
    when "biquad213": pol := X^4 - 30*X^2 + 121;         // sqrt2 + sqrt13
    when "biquad513": pol := X^4 - 36*X^2 + 64;          // sqrt5 + sqrt13
    when "cubic7":   pol := X^3 + X^2 - 2*X - 1;         // Q(zeta_7)^+, disc 49
    when "cubic9":   pol := X^3 - 3*X + 1;               // Q(zeta_9)^+, disc 81
    else error "unknown FIELD", FIELD;
end case;
K := OptimizedRepresentation(NumberField(pol));
OK := Integers(K); B := Basis(OK);
assert Signature(K) eq Degree(K);
printf "K = %o, disc %o, class number %o\n", DefiningPolynomial(K), Discriminant(OK), ClassNumber(K);
// Do the elements generate a proper subfield of K?  The degree of Q(elts) is the degree of a
// random integer combination (a primitive element with overwhelming probability); the max over
// three draws is used.  (Testing e in L for the fields returned by Subfields is not reliable.)
function InProperSubfield(elts)
    nz := [e : e in elts | e ne 0];
    if #nz eq 0 then return true; end if;
    d := Max([ Degree(MinimalPolynomial(&+[ Random(-1000, 1000)*e : e in nz ])) : i in [1..3] ]);
    return d lt Degree(K);
end function;

// COEFV (optional) gives a bound per integral-basis element, e.g. COEFV:="[2,1,1,1]".
CB := assigned COEFV select eval COEFV else [COEF : i in [1..#B]];
S := [K!&+[c[i]*B[i] : i in [1..#B]] : c in CartesianProduct([[-CB[i]..CB[i]] : i in [1..#B]])];
S := Setseq(Set(S));
printf "S has %o elements; stage 1 over %o points of P^3\n", #S, #S^3 + #S^2 + #S + 1;

// ---- stage 1: D_2 points over K ----
// PTSIN:=<file> reloads points saved by an earlier PTSOUT:=<file> run instead of enumerating.
Kt<t> := PolynomialRing(K);
pts := []; seen := {};
if assigned PTSIN then
    coords := eval Read(PTSIN);   // [ [ Eltseq(x_i) : i in [1..5] ], ... ]
    for c in coords do Append(~pts, <[K!ci : ci in c], 0>); end for;
else
    // All charts of P^3 for (x1:x2:x3:x4), last nonzero coordinate 1: x4 = 0 is not negligible
    // (the Q(sqrt5) points of Curve A's search have x4 = 0).  The x4 = 1 chart is iterated
    // lazily: with COEFV boxes it has ~10^7 points.
    procedure AddRoots(x, ~pts, ~seen)
        g := Pfaffian(IntertwiningMatrix([Kt| x[1], x[2], x[3], x[4], t]));
        if g eq 0 then return; end if;
        for r in Roots(g) do
            P := [K| x[1], x[2], x[3], x[4], r[1]];
            if InProperSubfield(P) then continue; end if;
            // Each of the 10 coordinate lines {x_i = x_j = x_k = 0} lies in D_2, and points on
            // them give no abelian surface: every such point tried over Q(zeta_7)^+ and
            // Q(sqrt2, sqrt5) was cusp-only or a 3-fold.  Small boxes are dominated by them.
            if #[z : z in P | z eq 0] ge 3 then continue; end if;
            if P in seen then continue; end if; Include(~seen, P);
            Append(~pts, <P, 0>);
        end for;
    end procedure;
    for tup in CartesianPower(S, 3) do AddRoots([K| tup[1], tup[2], tup[3], 1], ~pts, ~seen); end for;
    for x in [[K| a, b, 1, 0] : a in S, b in S] cat [[K| a, 1, 0, 0] : a in S] cat [[K| 1, 0, 0, 0]] do
        AddRoots(x, ~pts, ~seen);
    end for;
end if;
pts := [ <p[1], &*[Max([Abs(Conjugates(z)[j]) : z in p[1]]) : j in [1..Degree(K)]]> : p in pts ];
Sort(~pts, func<x, y | x[2] - y[2]>);
if assigned PTSOUT then
    PrintFile(PTSOUT, Sprint([ [ Eltseq(z) : z in p[1] ] : p in pts ]) : Overwrite := true);
end if;
printf "stage 1: %o genuine D_2 points over K\n", #pts;
if assigned STAGE1ONLY then quit; end if;

// ---- stage 2: invert, recognize, filter ----
function PotGood11(QI)
    wts := [2,4,6,8,10];
    for p in PrimesAbove(K, 11) do
        if QI[5] eq 0 then return false; end if;
        base := Valuation(QI[5], p) / 10;
        if exists{i : i in [1..4] | QI[i] ne 0 and Valuation(QI[i], p)/wts[i] lt base} then return false; end if;
    end for;
    return true;
end function;
// Surface filter.  Some D_2 points give a pencil whose 22 quadrics cut out a 3-fold (of
// degree 11) rather than a (1,11) surface; no tau exists for them.  Reduce mod a degree-1
// prime p ~ 1000 of K (not above 2 or 11) and require Hilbert polynomial 11 n^2.  Over F_p this
// takes milliseconds; a point that does not reduce (p in a denominator) is kept.
pfilt := NextPrime(1000);
while not exists{Q : Q in Decomposition(OK, pfilt) | Norm(Q[1]) eq pfilt} do pfilt := NextPrime(pfilt); end while;
Pfilt := [Q[1] : Q in Decomposition(OK, pfilt) | Norm(Q[1]) eq pfilt][1];
Ffilt, redfilt := ResidueClassField(Pfilt);
R10filt := PolynomialRing(Ffilt, 11);
Rn<n> := PolynomialRing(Rationals());
function IsSurfaceModP(P)
    ok := true;
    try Pp := [redfilt(c) : c in P]; catch e; ok := false; end try;
    if not ok then return true; end if;
    ok := true;
    try qs := SurfaceQuadrics(Pp, R10filt); catch e; ok := false; end try;
    if not ok then return true; end if;        // ker S jumps mod p: inconclusive, keep
    return Rn!HilbertPolynomial(ideal<R10filt | qs>) eq 11*n^2;
end function;
CC := ComplexFieldExtra(PREC);
embs := [hom<K -> CC | CC!Conjugates(K.1 : Precision := PREC)[j]> : j in [1..Degree(K)]];
PrintFile(OUT, Sprintf("// %o: survivors <P, Igusa invariants, height, conductor proxy>", FIELD) : Overwrite := true);
nsurv := 0;
for i in [START..Min(MAXPTS, #pts) by STEP] do
    P := pts[i][1];
    printf "[%o/%o] H=%o ", i, Min(MAXPTS, #pts), RealField(6)!pts[i][2];
    ok := true;
    try v, w := PencilFromTorsion(P); catch e; ok := false; end try;
    if not ok then print "degenerate"; continue; end if;
    if not IsSurfaceModP(P) then print "3-fold, not a surface (mod p)"; continue; end if;
    QI := []; got := false; why := [];
    for emb in embs do
        try
            tau, nr := InvertGP11Fast([emb(z) : z in v], [emb(z) : z in w], CC : trials := TRIALS,
                                      max_cusp := MAXCUSP);
            if nr gt 10^(-PREC div 2) then Append(~why, "no-basin"); continue; end if;
            QI := IgusaInvariantsInK(tau, K, emb); got := true; break;
        catch e;
            Append(~why, Position(e`Object, "CUSP-ONLY") gt 0 select "cusp-only"
                         else Position(e`Object, "not recognized") gt 0 select "unrecognized"
                         else "error: " cat e`Object[1..Min(#e`Object, 120)]);
        end try;
        // Degeneracy (a boundary point) is algebraic, so it holds at every conjugate embedding:
        // after one cusp-only embedding, skip the rest.
        if #why gt 0 and why[#why] eq "cusp-only" then break; end if;
    end for;
    if not got then printf "no embedding worked %o\n", why; continue; end if;
    if InProperSubfield(QI) then print "descends to a proper subfield"; continue; end if;
    if not PotGood11(QI) then print "potentially bad at 11"; continue; end if;
    ed := -1; try ed := GeometricEndomorphismDimension(tau); catch e; end try;
    if ed ne 1 then printf "End-dim %o\n", ed; continue; end if;
    sz, bad := ConductorProxy11(QI, K);
    nsurv +:= 1;
    printf "SURVIVOR, conductor proxy %o\n", sz;
    // odd bad primes with 11 not dividing v(I10): sigma may be ramified there (test them with
    // sigma_level_gp11.m); none means sigma is unramified outside 2 and 11.
    sb, unf := SigmaOddBadPrimes(QI, K);
    printf "    odd bad primes (N(P), v(I10)): %o; to test: %o%o\n", [<b[2], b[3]> : b in sb],
           [b[2] : b in sb | b[3] mod 11 ne 0], #unf gt 0 select " (unfactored cofactor)" else "";
    PrintFile(OUT, Sprintf("<%o, %o, %o, %o>,", P, QI, RealField(6)!pts[i][2], sz));
end for;
printf "GP11-FIELD: %o survivors over %o -> %o\n", nsurv, FIELD, OUT;
quit;
