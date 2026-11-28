#!/usr/bin/env python3
"""Independent reconstruction of 30 October 2026 reference-coordinate GIFT MILP results.

Checks exact finite-field IDDT/DDT multiplicities, all S-box layers, all
reference-coordinate bit permutation links, primal objective, dual bound and gap.
This does not independently re-run the branch-and-bound proof tree; it checks
saved solver-reported optimality and primal trails.
"""
from __future__ import annotations
import json, math, pathlib, csv
ROOT=pathlib.Path(__file__).resolve().parent
S=[1,10,4,12,6,15,3,9,2,13,11,7,5,0,8,14]
P64=[0,17,34,51,48,1,18,35,32,49,2,19,16,33,50,3,4,21,38,55,52,5,22,39,36,53,6,23,20,37,54,7,8,25,42,59,56,9,26,43,40,57,10,27,24,41,58,11,12,29,46,63,60,13,30,47,44,61,14,31,28,45,62,15]
P128=[0, 33, 66, 99, 96, 1, 34, 67, 64, 97, 2, 35, 32, 65, 98, 3, 4, 37, 70, 103, 100, 5, 38, 71, 68, 101, 6, 39, 36, 69, 102, 7, 8, 41, 74, 107, 104, 9, 42, 75, 72, 105, 10, 43, 40, 73, 106, 11, 12, 45, 78, 111, 108, 13, 46, 79, 76, 109, 14, 47, 44, 77, 110, 15, 16, 49, 82, 115, 112, 17, 50, 83, 80, 113, 18, 51, 48, 81, 114, 19, 20, 53, 86, 119, 116, 21, 54, 87, 84, 117, 22, 55, 52, 85, 118, 23, 24, 57, 90, 123, 120, 25, 58, 91, 88, 121, 26, 59, 56, 89, 122, 27, 28, 61, 94, 127, 124, 29, 62, 95, 92, 125, 30, 63, 60, 93, 126, 31]
assert len(P64)==64 and sorted(P64)==list(range(64))
assert len(P128)==128 and sorted(P128)==list(range(128))
def mul(c,x):
    z=0
    for j in range(4):
        if (x>>j)&1:z^=c
        c<<=1
        if c&16:c^=0x13
    return z&15
def ddt(a,b):return sum((S[x^a]^S[x])==b for x in range(16))
def iddt(c,a,b):return sum((S[mul(c,x)^a]^S[x])==b for x in range(16))
D=[[ddt(a,b) for b in range(16)] for a in range(16)]
def mprofile(c):return tuple(max(iddt(c,a,b) for a in range(16)) for b in range(1,16))
CLASSES={1:[1],2:[2,9],3:[3,14],4:[4,13],5:[5,11],6:[6,7],8:[8,15],10:[10,12]}
for representative,cls in CLASSES.items():
    for c in cls:assert mprofile(c)==mprofile(representative)
assert all(u>=v for u,v in zip(mprofile(2),mprofile(6)))
assert any(u>v for u,v in zip(mprofile(2),mprofile(6)))
FILES={
 'GIFT64-5R-c2':'gift64_5r_c2_new.json',
 'GIFT64-5R-c3':'gift64_5r_c3_new.json',
 **{f'GIFT128-4R-c{c}':f'gift128_4r_c{c}_new.json' for c in [2,3,4,5,6,8,10]},
}
# c=1 is already certified in the older checkpoint; new runs cover nontrivial representatives.
rows=[]
for name,path in FILES.items():
    rec=json.loads((ROOT/path).read_text())[0]
    assert rec['convention']=='reference',name
    assert rec['status']==0 and rec['gap']<1e-7,name
    assert abs(rec['objective']-rec['dual_bound'])<1e-6,name
    n=16 if 'GIFT64' in name else 32
    P=P64 if n==16 else P128
    trail=rec['trail'];assert len(trail)==rec['rounds']
    assert all(len(t)==n for t in trail)
    w=0.0;active=0
    for r,layer in enumerate(trail):
        for j,t in enumerate(layer):
            a,b,count=int(t['a']),int(t['b']),int(t['count'])
            if r==0:
                if b==0: assert a==0 and count==16
                else: assert count==mprofile(rec['c'])[b-1]
            elif r==rec['rounds']-1:
                if a==0:assert b==0 and count==16
                else:assert b==0 and count==max(D[a])
            else:assert count==D[a][b] and count>0
            wt=0 if count==16 else 4-math.log2(count)
            if a or b:active+=1
            w+=wt
            assert abs(wt-float(t['weight']))<1e-7,(name,r,j)
    assert active>0
    for r in range(rec['rounds']-1):
        for src in range(4*n):
            dst=(4*n-1)-P[(4*n-1)-src]
            src_j,src_b=divmod(src,4);dst_j,dst_b=divmod(dst,4)
            pbit=(trail[r][src_j]['b']>>(3-src_b))&1
            qbit=(trail[r+1][dst_j]['a']>>(3-dst_b))&1
            assert pbit==qbit,(name,r,src,dst,pbit,qbit)
    assert abs(w-rec['objective'])<1e-6,(name,w,rec['objective'])
    rows.append({'case':name,'rounds':rec['rounds'],'multiplier':rec['c'],'primal':round(rec['objective'],12),'dual':round(rec['dual_bound'],12),'gap':rec['gap'],'solver_status':rec['status'],'reconstructed':round(w,12)})
    print(f"PASS {name:18s} W={w:.12f} dual={rec['dual_bound']:.12f} status=OPTIMAL")
with (ROOT/'NEW_CERTIFICATE_RESULTS.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,rows[0].keys());wr.writeheader();wr.writerows(rows)
print('PASS nine new solver-reported optima, IDDT/DDT, all permutation links and inverse classes; profile(2) dominates profile(6).')
