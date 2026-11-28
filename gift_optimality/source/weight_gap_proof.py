#!/usr/bin/env python3
"""Exact finite multiplicity proof that a 1e-6 decision cutoff loses no stricter winners.

Within the 5R GIFT-64 projected S-box model, the nontrivial active S-box
multiplicity is in {2,3,4,5,6}, and an inactive identity cell has weight 0.
An active cell has probability count/16; reference c2 probability = 3/2**18.
Any strictly better trail has <=11 active cells since (6/16)**12 < 3/2**18.
Enumerate an overapproximation: every 1..11 cell's count may be ANY of
2,3,4,5,6, disregarding placement and propagation. The near-threshold gap
is therefore a valid lower bound for real feasible trails.
"""
import json,math
from fractions import Fraction
from pathlib import Path
R=Path(__file__).resolve().parents[1]
reference=Fraction(3,2**18)
assert Fraction(6,16)**12<reference
states={(0,1)}
for i in range(11):
 states |= {(a+1,p*c) for a,p in list(states) if a<11 for c in (2,3,4,5,6)}
better=[]
for a,product in states:
 if a:
  ratio=Fraction(product,16**a)/reference
  if ratio>1:better.append((ratio,a,product))
minratio,a,prod=min(better)
gap=math.log2(float(minratio))
assert minratio==Fraction(32805,32768),(minratio,a,prod)
assert gap>0.0016>0.000001
assert -math.log2(float(reference))>16
out={'reference_probability_fraction':str(reference), 'reference_weight':-math.log2(float(reference)),
 'active_multiplicity_superset':[2,3,4,5,6], 'max_active_cells_for_strict_improvement':11,
 'candidate_probability_products_enumerated':len(states),
 'closest_better_probability_ratio_fraction':str(minratio),
 'minimum_possible_strict_weight_improvement_bits':gap,
 'interpretation':'strict improvement is separated from incumbent by at least 0.001628 bits in this local-product model; cutoff epsilon=1e-6 is safe given exact arithmetic and reliable numerical MILP tolerances'}
(R/'reference/weight_gap_proof.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS exact count-product superset proof',out)
