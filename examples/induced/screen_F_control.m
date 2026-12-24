// Control set for screen_induced_F.m: base changes of induced curves over Q (positives) and
// torsion curves (negatives). Entry: < d, label, fcoeffs, hcoeffs, expected > with coefficients
// [u,v] = u + v*sqrt(d), constant term first; expected = <p, D> means A[p] induced from
// F(sqrt D) with D rational (D = 0: no induced structure expected).
screen_control := [* *];
Append(~screen_control, <2, "bc-Q3-p5-cond2700000", [[-11, 0], [2, 0], [0, 0], [5, 0], [-9, 0], [9, 0], [-3, 0]], [[0, 0], [0, 0], [1, 0]], <5, 3>>);
Append(~screen_control, <3, "bc-Q2-p5-cond1600000", [[5, 0], [-10, 0], [10, 0], [0, 0], [5, 0], [2, 0]], [[0, 0]], <5, 2>>);
Append(~screen_control, <2, "bc-Q10-p7-cond2400000", [[9, 0], [60, 0], [10, 0], [-30, 0], [15, 0], [-10, 0]], [[0, 0]], <7, 10>>);
