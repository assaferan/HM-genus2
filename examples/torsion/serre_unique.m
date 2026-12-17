// serre_unique.m -- the computational half of the conditional theorem (*) of
// serre_conditional_notes.md, for one curve:
//
//   (*) if sigma is modular (Serre's conjecture over F), then sigma ~ rhobar_{f,lambda} for the
//       Hilbert eigenform f matched by kernel_torsion.m.
//
// It checks, at a level L for which N(sigma) | L is PROVED (serre_level.m), that the mod-l
// eigensystem cut out by the fingerprint is UNIQUE in S_2(L), i.e. no second eigensystem of the
// anemic Hecke algebra T(L) = Z_l[T_Q : Q prime to L*l] agrees with sigma at the fingerprint primes.
//
// Criterion (proved in the notes, section "Uniqueness"):
//   E(L) := the common F_l-eigenspace of T_P (P in the fingerprint set S) with eigenvalues t_P,
//           computed on Magma's coordinate lattice, which is stable under ALL Hecke operators;
//   L'   := the least level base*p2^e' (e' <= e2) with E(L') != 0.
//   PASS iff dim E(L') = 1 and dim E(L) = #{ideal divisors of L/L'}.
// Then every maximal ideal of T(L) with T_P -> t_P (P in S) is the one of the survivor, so any
// eigenform g of level dividing L with rhobar_g ~ sigma has the survivor's eigenvalues mod lambda at
// every Q prime to L*l.  No Sturm bound is needed.
//
// Usage (from the repo root):   magma -b idx:=1 examples/torsion/serre_unique.m
// Options: NCOND:=14 (fingerprint size), PBOUND:=200.
// Sentinel on success:   SERRE-UNIQUE <label>: PASS ...
// Cost: that of building HilbertCuspForms at L plus #S Hecke operators -- the same as
// kernel_torsion.m at L.  Seconds for 881.x (dim 881), minutes for dim <= 8k, ~1.5 h at dim 22719;
// the Q(sqrt3) spaces of dim 31774-76606 take 3.4-38 h and up to ~400 GB, so for those the banked
// kernel_torsion.m output is used instead (serre_gate.m).

SetColumns(0);
load "examples/torsion/torsion_data.m";
load "examples/torsion/serre_level.m";
idx := StringToInteger(Sprintf("%o", idx));
if not assigned NCOND then NCOND := 14; end if; NCOND := StringToInteger(Sprintf("%o", NCOND));
if not assigned PBOUND then PBOUND := 200; end if; PBOUND := StringToInteger(Sprintf("%o", PBOUND));

row := torsion_data[idx];
r := SerreLevel(row);
lab := r`lab; l := r`l; Fl := GF(l);
printf "# serre_unique idx=%o %o (d=%o, l=%o)\n", idx, lab, r`d, l;
if not r`ok then
    printf "SERRE-UNIQUE %o: FAIL (level: %o)\n", lab, r`why;
    quit;
end if;
printf "  level bound: N(sigma) | base * p2^%o, base norm %o; at p2: %o\n", r`e2, Norm(r`base), r`info;

fp := SerreFingerprint(r, NCOND, PBOUND);
printf "  %o fingerprint primes (norms): %o\n", #fp, [Norm(t[1]) : t in fp];

// Magma's coordinates on the cusp space: rows of bm (in the "big" space of functions on the
// finite quaternionic set, where every Hecke operator is an integer matrix of neighbour counts),
// with right inverse bmi.  If both are l-integral, Magma's coordinate lattice is
// (cusp subspace) meet Z_(l)^n, which is stable under every Hecke operator.  bm has entries
// 1 and -w_i/g with w Magma's masses (ulcm div #stabiliser_i, over their GCD; g a mass), so it
// suffices that l divides no mass.
function LatticeOK(M, l)
    ip := M`InnerProductBig;                         // diagonal masses (sparse)
    masses := [Integers()| ip[i,i] : i in [1..Nrows(ip)]];
    ok := forall{w : w in masses | w mod l ne 0};
    if Dimension(M) le 3000 then                     // direct check where cheap
        bm := M`basis_matrix; bmi := M`basis_matrix_inv;
        ok := ok and forall{x : x in Eltseq(bm) cat Eltseq(bmi) | Denominator(x) mod l ne 0};
    end if;
    return ok, Max(masses);
end function;

function Survivor(M, dm, fp, Fl, tw)
    V := VectorSpace(Fl, dm); cur := V; I := IdentityMatrix(Fl, dm);
    for pr in fp do
        Tp := ChangeRing(Matrix(HeckeOperator(M, pr[1])), Fl);   // errors if l divides a denominator
        cur := cur meet Kernel(Tp - (pr[2]+tw)*I);
        if Dimension(cur) eq 0 then break; end if;
    end for;
    return Dimension(cur);
end function;

surv := [];  eprime := -1; dmL := 0; ctrlL := -1; latt := true;
for e in [0..r`e2] do
    Lev := r`base * r`p2^e;
    t0 := Cputime();
    M := HilbertCuspForms(r`K, Lev, [2,2]);
    dm := Dimension(M);
    if dm eq 0 then
        Append(~surv, 0);
        printf "  e=%o Lnorm=%o dim=0\n", e, Norm(Lev);
        continue;
    end if;
    s := Survivor(M, dm, fp, Fl, 0);
    lok, mmax := LatticeOK(M, l);
    latt := latt and lok;
    Append(~surv, s);
    if s gt 0 and eprime lt 0 then eprime := e; end if;
    c := -1;
    if e eq r`e2 then c := Survivor(M, dm, fp, Fl, 1); ctrlL := c; dmL := dm; end if;
    printf "  e=%o Lnorm=%o dim=%o survivor=%o%o lattice=%o (max mass %o)  [%.1os]\n",
           e, Norm(Lev), dm, s, c ge 0 select Sprintf(" control=%o", c) else "", lok, mmax, Cputime(t0);
end for;

L := r`base * r`p2^r`e2;
if eprime lt 0 then
    printf "SERRE-UNIQUE %o: FAIL (no survivor at any level base*p2^e, e <= %o)\n", lab, r`e2;
    quit;
end if;
expected := NumDivisors(r`p2^(r`e2 - eprime));
sL := surv[r`e2 + 1]; sLp := surv[eprime + 1];
pass := latt and sLp eq 1 and sL eq expected;
printf "SERRE-UNIQUE %o: %o  idx=%o l=%o Lnorm=%o e2=%o eprime=%o surv(Lprime)=%o surv(L)=%o expected=%o dim(L)=%o control(L)=%o lattice=%o\n",
       lab, pass select "PASS" else "FAIL", idx, l, Norm(L), r`e2, eprime, sLp, sL, expected, dmL, ctrlL, latt;
quit;
