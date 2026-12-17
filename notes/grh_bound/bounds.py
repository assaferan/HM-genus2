import math
def solve(pred, lo=10.0):
    # smallest x (to 2 sig digits on log scale) with pred(x) true; pred monotone
    x=lo
    while not pred(x): x*=1.05
    return x
def E(x,Q,nF):  # GM-shaped per-unit-dimension error coefficient
    L=math.log(x); return (L/(2*math.pi)+2)*Q + (L*L/(8*math.pi)+2)*nF
def bellaiche_explicit(phi,Q,nF,nS):
    # need mu*x > sqrt(x)*lam*E + nF*1.5*sqrt(x) + nS*log x ; divide by mu: phi=lam/mu, assume mu>=0.4 for correction terms
    return solve(lambda x: math.sqrt(x) > phi*E(x,Q,nF) + (nF*1.5*math.sqrt(x)+nS*math.log(x))/0.4/math.sqrt(x))
def gm_eRH(logDelta,nL):
    return solve(lambda x: math.sqrt(x) > (math.log(x)/(2*math.pi)+2)*logDelta + (math.log(x)**2/(8*math.pi)+2)*nL + 3)
def bs(logDelta,nL): return (4*logDelta+2.5*nL+5)**2
cases = {}
def gl2(q): return (q*q-1)*(q*q-q)
import sys
L=math.log
cases = [
 # name, phi, Q, nF, nS, |H|, BOUND
 ("14303.1 (Q(sqrt2), l=11)", 243.45, L(8)+L(14303)+1.1*L(121), 2, 2, 13200*1320, 3000),
 ("881.1 (Q(sqrt2), l=13)",   339.54, L(8)+4*L(2)+L(881)+(13/12)*L(169), 2, 3, 26208*2184, 3000),
 ("785473.12/.5 (Q(sqrt3), l=11)", 243.45, L(12)+L(785473)+2*1.1*L(11), 2, 6, 13200*1320, 400),
 ("idx33 A[7] vs Ind (Q, l=7), phi lo", 5.0e4, 8*L(2)+L(3)+5*L(5)+(7/6)*L(7), 1, 4, 2*117600**2*6, 10000),
 ("idx33 A[7] vs Ind (Q, l=7), phi hi", 2.07e5, 8*L(2)+L(3)+5*L(5)+(7/6)*L(7), 1, 4, 2*117600**2*6, 10000),
]
print("%-38s %7s %7s %10s %10s %10s %10s %9s"%("case","phi","Q","Bell-expl","GM(ERH)","BS(ERH)","Oest70","BOUND"))
for name,phi,Q,nF,nS,H,B in cases:
    nL = nF*H if nF>1 else H   # for idx33 H already includes the factor 2 over Q
    logD = (H if nF>1 else H)*Q  # log Delta_L <= [L:F]*Q  (Q includes log d_F)
    xb = bellaiche_explicit(phi,Q,nF,nS)
    xg = gm_eRH(logD,nL)
    print("%-38s %7.0f %7.2f %10.2e %10.2e %10.2e %10.2e %9d"%(name,phi,Q,xb,xg,bs(logD,nL),70*logD**2,B))
# sensitivity: what phi would make 3000 suffice in the GM-shaped explicit formula?
for Q,nF in [(16.92,2),(21.33,2)]:
    x=3000.0; print("phi needed for x=3000, Q=%.2f: %.3f"%(Q, math.sqrt(x)/E(x,Q,nF)))
    x=800.0; print("phi needed for x=800,  Q=%.2f: %.3f"%(Q, math.sqrt(x)/E(x,Q,nF)))
# Even the pure (log q)^2-type heuristic with phi=1:
for Q,nF in [(16.92,2),(17.19,2),(21.33,2),(16.96,1)]:
    print("phi=1 threshold Q=%.2f: %.3g"%(Q, bellaiche_explicit(1.0,Q,nF,3)))
