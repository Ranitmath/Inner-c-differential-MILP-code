#!/usr/bin/env python3
"""Schedule-coupled SAME-SUPPORT inner-c single-trail MILP for SKINNY-64.
Target: verify whether original published support can be attained with a public
TK1-only difference, and if attainable minimize the *local product* weight.
No claim of exact fixed-key probability. Uses HiGHS via SciPy, NOT Gurobi.
"""
from __future__ import annotations
import argparse,json,math,sys,time
from pathlib import Path
from collections import defaultdict
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here));# local self-contained SciPy MILP builder imported from gate8_milp.py
import indocrypt_skinny_audit_reference as R
from milp_builder import Builder


def build_milp(case,mode,poly=0x13,components=(0,),time_limit=90):
    from tk2_lower9_data import TRAIL as LOWER9
    target=R.TK2_UP['ordinary'] if case=='tk2_upper8' else LOWER9 if case=='tk2_lower9' else R.TK3_11['ordinary']
    num=2 if case.startswith('tk2_') else 3
    sx=[[bool(int(ch,16)) for ch in a] for a,b in target]
    sy=[[bool(int(ch,16)) for ch in b] for a,b in target]
    rounds=len(target)
    b=Builder(); kb=[]
    editable=[(i,j,k) for i in components for j in range(16) for k in range(4)]
    for comp,j,bit in editable:kb.append(b.var(f'dTK{comp+1}_{j}_{bit}',0,0,1))
    # Bitwise linear effects of every chosen master-tweakey bit on round subkeys.
    theta_effects=[]
    for comp,j,bit in editable:
        delta=[[0]*16 for _ in range(num)]
        delta[comp][j]=1<<bit
        theta_effects.append(R.schedule(delta,rounds))
    # Inverse linear transform columns. Equation: L^-1(Xnext) XOR Y_r XOR Theta_r = 0.
    inv_basis=[]
    for j in range(16):
        for bit in range(4):
            inp=[0]*16;inp[j]=1<<bit
            inv_basis.append(R.inv_linear(inp))
    xs=[];ys=[];choices={}; costs=[]
    ddt={(a,d):R.ddt(a,d) for a in range(16) for d in range(16)}
    sbox=R.S
    for r in range(rounds):
        thisx=[];thisy=[]
        for cell in range(16):
            xx=[b.var(f'X_{r}_{cell}_{v}') for v in range(4)]
            yy=[b.var(f'Y_{r}_{cell}_{v}') for v in range(4)]
            thisx.append(xx);thisy.append(yy)
            if not sx[r][cell]:
                assert not sy[r][cell]
                pool=[(0,0,1,16)]
            elif r==0:
                cvals=[1] if mode=='xor' else range(2,16) if mode=='inner_nontriv' else range(1,16)
                pool=[(a,d,c,sum((sbox[R.gf_mul(c,x,poly)^a]^sbox[x])==d for x in range(16)))
                  for c in cvals for a in range(1,16) for d in range(1,16)]
                pool=[v for v in pool if v[3]>0]
            else:
                pool=[(a,d,1,ddt[(a,d)]) for a in range(1,16) for d in range(1,16) if ddt[(a,d)]]
            if sx[r][cell] and not sy[r][cell]:
                raise ValueError('Unrealizable active input/zero output support in first restricted model')
            sels=[b.var(f't_{r}_{cell}_{j}',4-math.log2(cnt)) for j,(a,d,c,cnt) in enumerate(pool)]
            b.eq({v:1 for v in sels},1)
            for bit in range(4):
                b.eq({xx[bit]:-1,**{z:(a>>bit)&1 for z,(a,d,c,cnt) in zip(sels,pool)}},0)
                b.eq({yy[bit]:-1,**{z:(d>>bit)&1 for z,(a,d,c,cnt) in zip(sels,pool)}},0)
            choices[r,cell]=(pool,sels)
        xs.append(thisx);ys.append(thisy)
    # Equalities for r=0,...,rounds-2 only; final linear has no prescribed endpoint.
    for r in range(rounds-1):
        for cell in range(16):
            for bit in range(4):
                coeff={ys[r][cell][bit]:1}
                # contribution from L^-1(Xnext)
                for src in range(16):
                    for bidx in range(4):
                        if (inv_basis[4*src+bidx][cell]>>bit)&1:
                            v=xs[r+1][src][bidx];coeff[v]=coeff.get(v,0)+1
                # contribution from the exact round TK schedule
                for j,unit in enumerate(theta_effects):
                    if unit[r][cell]>>bit&1:
                        v=kb[j];coeff[v]=coeff.get(v,0)+1
                q=b.var(f'parity_{r}_{cell}_{bit}',0,0,(len(coeff)+1)//2)
                coeff[q]=-2
                b.eq(coeff,0)
    t0=time.monotonic();res,nnz=b.solve(time_limit);elapsed=time.monotonic()-t0
    answer={'case':case,'mode':mode,'components':[f'TK{i+1}' for i in components],
      'solver': 'scipy.optimize.milp/HiGHS','status':int(res.status),'message':res.message,
      'elapsed_sec':elapsed,'variables':len(b.c),'constraints':len(b.lower),'nonzeros':nnz,
      'best_lower_bound':None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound),
      'best_primal_bound':float(res.fun) if res.x is not None else None,
      'mip_gap':None if getattr(res,'mip_gap',None) is None else float(res.mip_gap)}
    if res.x is not None:
        ds=[[0]*16 for _ in range(num)]
        for (ci,j,bit),kvar in zip(editable,kb):
            if res.x[kvar]>.5:ds[ci][j]^=1<<bit
        X=[];Y=[];T=[]
        sumcost=0
        for r in range(rounds):
            xx=[];yy=[];tt=[]
            for cell in range(16):
                pool,sels=choices[r,cell];picked=[i for i,v in enumerate(sels) if res.x[v]>.5]
                assert len(picked)==1
                a,d,c,cnt=pool[picked[0]];xx.append(a);yy.append(d);tt.append((a,d,c,cnt))
                sumcost+=4-math.log2(cnt)
            X.append(xx);Y.append(yy);T.append(tt)
        theta=R.schedule(ds,rounds)
        for r in range(rounds-1):
            calc=R.linear(R.xor(Y[r],theta[r]))
            assert calc==X[r+1],(r,calc,X[r+1])
        assert abs(sumcost-res.fun)<1e-5
        answer['verified_trail_weight']=sumcost
        answer['master_delta']=[R.hstr(x) for x in ds]
        answer['trail']={'X':[R.hstr(z) for z in X], 'Y':[R.hstr(z) for z in Y],
                         'first_active':[(i,*T[0][i]) for i in range(16) if sx[0][i]]}
        answer['exact_difference_recurrence_verified']=True
    return answer

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--case',default='tk2_upper8');p.add_argument('--mode',default='xor',choices=['xor','inner_nontriv','inner_all']);p.add_argument('--components',default='0');p.add_argument('--limit',type=float,default=90);p.add_argument('--poly',default='0x13');p.add_argument('--out',default='')
    a=p.parse_args();out=build_milp(a.case,a.mode,poly=int(a.poly,0),components=tuple(int(i) for i in a.components.split(',')),time_limit=a.limit);out['poly']=a.poly
    if a.out:Path(a.out).write_text(json.dumps(out,indent=2))
    print(json.dumps({k:v for k,v in out.items() if k!='trail'},indent=2))
