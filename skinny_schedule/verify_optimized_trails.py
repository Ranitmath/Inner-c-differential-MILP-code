#!/usr/bin/env python3
"""Value-level independent checker for schedule-coupled MILP results (does not import solver)."""
import json,math,sys
from pathlib import Path
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p))
import indocrypt_skinny_audit_reference as R
for f in sorted(list(p.glob('related_tk*_*.json'))+list(p.glob('tk*_0x*_inner_all.json'))):
 data=json.load(open(f))
 if data.get('status')!=0 or 'trail' not in data:continue
 case=data['case'];t=data['trail'];num=2 if case.startswith('tk2_') else 3
 poly=int(data.get('poly','0x13'),0)
 from tk2_lower9_data import TRAIL as LOWER9
 ref=R.TK2_UP['ordinary'] if case=='tk2_upper8' else LOWER9 if case=='tk2_lower9' else R.TK3_11['ordinary']
 X=[R.arr(x) for x in t['X']];Y=[R.arr(y) for y in t['Y']]
 original_support=[([int(z,16)!=0 for z in x],[int(z,16)!=0 for z in y]) for x,y in ref]
 assert len(X)==len(Y)==len(ref)
 for k,(x,y) in enumerate(zip(X,Y)):
  assert [z!=0 for z in x]==original_support[k][0],(f,k,'input support')
  assert [z!=0 for z in y]==original_support[k][1],(f,k,'output support')
 theta=R.schedule([R.arr(x) for x in data['master_delta']],len(ref))
 for k in range(len(X)-1):
  assert R.linear(R.xor(Y[k],theta[k]))==X[k+1],(f,k,'diffusion/schedule')
 C={int(i):(a,b,c,n) for i,a,b,c,n in t['first_active']}
 weight=0
 for r in range(len(X)):
  for i in range(16):
   a=X[r][i];b=Y[r][i]
   if r==0 and i in C:
    aa,bb,c,n=C[i]
    assert aa==a and bb==b and n==sum((R.S[R.gf_mul(c,x,poly)^a]^R.S[x])==b for x in range(16))
    cnt=n
   else:cnt=R.ddt(a,b)
   assert cnt>0
   if not(r==0 and i not in C) and (a or b):weight+=4-math.log2(cnt)
 assert math.isclose(weight,data['verified_trail_weight'],abs_tol=1e-9)
 print(f.name,'PASS','weight',weight,'c/a/b/n',t['first_active'])
