#!/usr/bin/env python3
"""Independent Python verification of full GL(4,2) local S-box survey.

No imports from C++ or previous GIFT MILP code. All 65536 binary row matrices
are examined, 20160 are bijective. Output profiles checked against C++ CSV.
"""
import csv, math, ast
from collections import Counter
from pathlib import Path
S=(1,10,4,12,6,15,3,9,2,13,11,7,5,0,8,14)
p=Path(__file__).resolve().parents[1] / 'reference' / 'certified' / 'GL4_GIFT_ALL_LINEAR_MAPS.csv'
bykey={int(r['matrix_hex'],16):r for r in csv.DictReader(p.open())}
assert len(bykey)==20160
h=Counter();field=0
for key in range(1<<16):
    row=[(key>>(4*r))&15 for r in range(4)]
    M=tuple(sum(((row[r]&x).bit_count()&1)<<r for r in range(4)) for x in range(16))
    if len(set(M))!=16:
        assert key not in bykey
        continue
    assert key in bykey
    counts=[[0]*16 for _ in range(16)]
    for x in range(16):
        for a in range(16):
            out=S[M[x]^a]^S[x]
            counts[a][out]+=1
    profile=tuple(max(counts[a][b] for a in range(16)) for b in range(1,16))
    rec=bykey[key]
    assert profile==tuple(int(rec[f'm{b}']) for b in range(1,16)),hex(key)
    assert max(profile)==int(rec['max_active_output_multiplicity'])
    h[max(profile)]+=1
    field+=int(rec['is_field_multiplier'])
assert sum(h.values())==20160 and field==43
assert h=={3:686,4:9365,5:7410,6:2240,7:350,8:91,9:4,10:14}
# Independently reconstruct the minimum one-entry-cell two-round score.
source=Path(__file__).with_name('legacy_verify_fresh_certificates.py')
tree=ast.parse(source.read_text())
P={}
for n in tree.body:
    if isinstance(n,ast.Assign) and len(n.targets)==1 and isinstance(n.targets[0],ast.Name) and n.targets[0].id in ('P64','P128'):
        P[n.targets[0].id]=ast.literal_eval(n.value)
assert set(P)=={'P64','P128'}
def min_suffix_per_output_bit(n,perm):
    ddtmax={a:max(sum(S[x^a]^S[x]==b for x in range(16)) for b in range(16)) for a in range(1,16)}
    result=[]
    for b in range(1,16):
        m=1e99
        for j in range(n//4):
            out=[0]*(n//4)
            for bit in range(4):
                if (b>>(3-bit))&1:
                    src=4*j+bit
                    dst=n-1-perm[n-1-src]
                    out[dst//4]^=1<<(3-dst%4)
            w=sum(4-math.log2(ddtmax[x]) for x in out if x)
            m=min(m,w)
        result.append(m)
    return result
s64=min_suffix_per_output_bit(64,P['P64'])
s128=min_suffix_per_output_bit(128,P['P128'])
num_better=0;num_field_better=0
for key,rec in bykey.items():
    profile=[int(rec[f'm{b}']) for b in range(1,16)]
    w64=min(4-math.log2(v)+q for v,q in zip(profile,s64))
    w128=min(4-math.log2(v)+q for v,q in zip(profile,s128))
    assert abs(w64-float(rec['one_active_2r_GIFT64']))<1e-10
    assert abs(w128-float(rec['one_active_2r_GIFT128']))<1e-10
    if w64<3.41503749927885-1e-7:
        num_better+=1
        if int(rec['is_field_multiplier']):num_field_better+=1
assert num_better==773 and num_field_better==0
# Exact certified two-round witness (Sbox 0 first active, a=12, b=4).
M=lambda x: ((x&3).bit_count()&1)|((x&1)<<1)|(x&12)
assert all(M(x)==sum(((((0x8413>>(4*r))&15&x).bit_count()&1)<<r) for r in range(4)) for x in range(16))
N=sum(S[M(x)^12]^S[x]==4 for x in range(16))
assert N==10
D=max(sum(S[x^4]^S[x]==b for x in range(16)) for b in range(16))
assert D==6
w=math.log2(256/(N*D))
assert abs(w-2.0931094043914813)<1e-12
print('PASS full Python independent exhaustive enumeration: 20160 invertible matrices, 43 field maps')
print('PASS all 20160x15 active-output projected profiles equal C++ results')
print('PASS all 20160 reference-coordinate two-round score computations for BOTH GIFT variants, 773 improve versus 0 field maps')
print('PASS GIFT64/128 two-round witness count 10, ordinary continuation count 6, weight',w)
print('PASS max active-output multiplicity <=10 for every GL4 map, so global 2R weight >=',w)
