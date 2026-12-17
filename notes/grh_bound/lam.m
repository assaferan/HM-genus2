SetColumns(0);
for q in [11,13] do
  t0:=Cputime();
  G := GL(2, GF(q)); X := CharacterTable(G); cl := Classes(G); nG := #G;
  // group classes by (tr,det)
  keys := {@ <Trace(c[3]), Determinant(c[3])> : c in cl @};
  // coefficient <1_{C_td}, chi> = (1/|G|) sum_{g in C_td} conj chi(g)
  coef := [ [ ComplexField(30)!0 : k in keys ] : chi in X ];
  N := [ 0 : k in keys ];
  for j in [1..#cl] do
    k := Index(keys, <Trace(cl[j][3]), Determinant(cl[j][3])>);
    N[k] +:= cl[j][2];
    for i in [1..#X] do coef[i][k] +:= cl[j][2]*ComplexConjugate(ComplexField(30)!X[i][j])/nG; end for;
  end for;
  Aprime := &+[ n^2 : n in N ];            // |A'| = #{(g1,g2): same tr, same det}
  nH := nG * (nG div (q-1));               // |H| = |GL2|*|SL2|
  muAp := Aprime / nH;
  // lambda_{GxG}(F), F = sum_k c_k (x) c_k
  dims := [ Degree(chi) : chi in X ];
  lamF := 0.0;
  for i in [1..#X] do for j in [1..#X] do
     s := &+[ coef[i][k]*coef[j][k] : k in [1..#keys] ];
     lamF +:= Abs(s)*dims[i]*dims[j];
  end for; end for;
  cs := Sqrt(Aprime/(q-1));
  lamAp := Min(lamF, cs);
  lamA := 1 + lamAp - 2*muAp;
  printf "q=%o |GL2|=%o |H|=%o |A'|=%o mu(A')=%.5o mu(A)=%.5o  lam_GxG(F)=%.6o  CS sqrt(|A'|/(q-1))=%.6o  => lam(A)<=%.6o phi<=%.6o  Bellaiche-Prop21 8(1+sqrt(q^4(q^2+q)/(q-1)))=%.6o (%.1o s)\n",
     q, nG, nH, Aprime, muAp, 1-muAp, lamF, cs, lamA, lamA/(1-muAp), 8*(1+Sqrt(q^4*(q^2+q)/(q-1))), Cputime(t0);
end for;
exit;
