SetColumns(0);
load "examples/torsion/torsion_data.m";
for idx in [39] do
 row := torsion_data[idx]; d:=row[1]; l:=row[2]; lab:=row[3];
 K<a> := QuadraticField(d); OK := Integers(K); R<x> := PolynomialRing(K);
 f := R![K| c[1]+c[2]*a : c in row[4]]; hh := R![K| c[1]+c[2]*a : c in row[5]];
 C := HyperellipticCurve(f, hh);
 t0:=Cputime();
 N := Conductor(C);
 printf "%o idx %o d=%o l=%o NormCond=%o fact=%o primes:%o (%.1o s)\n", lab, idx, d, l, Norm(N), Factorization(Norm(N)), [<Norm(p[1]),p[2]> : p in Factorization(N)], Cputime(t0);
end for;
print Factorization(14303), Factorization(785473), Factorization(7048), Factorization(2400000);
exit;
