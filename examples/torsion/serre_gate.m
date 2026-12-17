// serre_gate.m -- fast gate for the conditional theorem (*) of serre_conditional_notes.md, over
// all 39 curves.  For each curve it
//   (1) re-proves the level bound N(sigma) | L live (serre_level.m: discriminant, and at p2 for
//       the two curves bad at 2 a minimal regular model).  A few seconds in total;
//   (2) checks banked Hecke evidence for the uniqueness criterion at that same L:
//         e2 = 0 : surv(L) = 1 at L = base, from evidence/serre/serre_<i>.out (serre_unique.m) if
//                  present, else from evidence/matches/kernel_<i>.out (kernel_torsion.m, which
//                  computed exactly this survivor at exactly this level);
//         e2 > 0 : evidence/serre/serre_<i>.out must be a PASS of serre_unique.m at this L.
// No Hecke operator is computed here; serre_unique.m is the live computation.
//
// Sentinel:  SERRE-UNIQUE: ALL PASS (39/39)     (or SERRE-UNIQUE: FAIL ... listing the curves)

SetColumns(0);
load "examples/torsion/torsion_data.m";
load "examples/torsion/serre_level.m";

function Lines(fn)
    try s := Read(fn); catch e; return false, []; end try;
    return true, Split(s, "\n");
end function;

function FirstToken(s)
    t := Split(s, " ");
    return #t gt 0 select t[1] else "";
end function;

function Has(s, sub) return Position(s, sub) gt 0; end function;

npass := 0; failed := []; nlive := 0; nbank := 0;
for i in [1..#torsion_data] do
    row := torsion_data[i];
    r := SerreLevel(row);
    lab := r`lab;
    if not r`ok then
        printf "%-10o FAIL level: %o\n", lab, r`why; Append(~failed, lab); continue;
    end if;
    L := r`base * r`p2^r`e2; nL := Norm(L);
    src := ""; ok := false;
    // (a) live serre_unique.m output
    have, ls := Lines(Sprintf("evidence/serre/serre_%o.out", i));
    if have then
        pl := [x : x in ls | Has(x, "SERRE-UNIQUE " cat lab cat ": PASS")];
        if #pl eq 1 and Has(pl[1], Sprintf(" idx=%o ", i)) and Has(pl[1], Sprintf(" Lnorm=%o ", nL))
                     and Has(pl[1], Sprintf(" e2=%o ", r`e2)) and Has(pl[1], "lattice=true") then
            ok := true; src := "serre_unique.m (live run, banked)"; nlive +:= 1;
        else
            printf "%-10o FAIL: evidence/serre/serre_%o.out present but not a PASS at Lnorm=%o e2=%o\n", lab, i, nL, r`e2;
            Append(~failed, lab); continue;
        end if;
    elif r`e2 eq 0 then
        // (b) kernel_torsion.m output at e=0: the same survivor at the same level
        have, ls := Lines(Sprintf("evidence/matches/kernel_%o.out", i));
        if have and exists{x : x in ls | Has(x, Sprintf("KERNEL SHARD %o DONE", i))} then
            ml := [x : x in ls | FirstToken(x) eq lab and Has(x, "MATCH (e=0)")];
            if #ml eq 1 and Has(ml[1], Sprintf(" levelN=%o ", nL)) and Has(ml[1], "survivor=1 control=0") then
                ok := true; src := "kernel_torsion.m survivor=1 at e=0 (banked)"; nbank +:= 1;
            end if;
        end if;
    end if;
    if ok then
        npass +:= 1;
        printf "%-10o l=%o  N(sigma) | L, N(L)=%o (2-part e<=%o; %o)  uniqueness: %o  COVERED\n",
               lab, r`l, nL, r`e2, r`info, src;
    else
        printf "%-10o l=%o  N(sigma) | L, N(L)=%o (e2=%o)  NOT COVERED: no uniqueness evidence at this level\n",
               lab, r`l, nL, r`e2;
        Append(~failed, lab);
    end if;
end for;
printf "covered %o/%o (live serre_unique.m: %o, banked kernel_torsion.m survivor: %o)\n",
       npass, #torsion_data, nlive, nbank;
if npass eq #torsion_data then
    printf "SERRE-UNIQUE: ALL PASS (%o/%o)\n", npass, #torsion_data;
else
    printf "SERRE-UNIQUE: FAIL (%o/%o covered; not covered: %o)\n", npass, #torsion_data, failed;
end if;
quit;
