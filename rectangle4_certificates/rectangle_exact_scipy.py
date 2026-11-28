#!/usr/bin/env python3
"""Independent exact scalar inner-c trail MILP for RECTANGLE using SciPy/HiGHS.
Boundary projection is exact for the recorded experiment: round-0 offset a free;
last-round output b free, with mandatory b!=0 if a!=0 for permutation Sbox.
IMPORTANT: C=1 conventional; C>1 projected first-active relation only.
"""
import argparse, math, json, time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

S=[6,5,12,10,1,14,7,9,11,0,3,13,8,15,4,2]
ROT=(0,1,12,13)

def mul(a,b,p=0x13):
    res=0
    for _ in range(4):
        if b&1:res^=a
        b>>=1;a<<=1
        if a&16:a^=p
        a&=31
    return res&15

def counts(c):
    out=[[0]*16 for _ in range(16)]
    for a in range(16):
        for x in range(16):out[a][S[mul(c,x)^a]^S[x]]+=1
    return out

def ddt():
    out=[[0]*16 for _ in range(16)]
    for a in range(16):
        for x in range(16):out[a][S[x^a]^S[x]]+=1
    return out

def transitions(c,R):
    d=ddt();f=counts(c)
    layer=[]
    # r0 input offset free; inactive pseudo-identity
    layer.append([(0,0,0.,16)]+[(0,b,4-math.log2(max(f[a][b] for a in range(16))),max(f[a][b] for a in range(16))) for b in range(1,16)])
    for r in range(1,R-1):
        layer.append([(a,b,4-math.log2(d[a][b]),d[a][b]) for a in range(16) for b in range(16) if d[a][b]>0])
    # last round output difference is unobserved, project it out; a=0 means b=0
    layer.append([(0,0,0.,16)]+[(a,0,4-math.log2(max(d[a][b] for b in range(16))),max(d[a][b] for b in range(16))) for a in range(1,16)])
    return layer

def solve(c,R,time_limit=30,gap=0.00001):
    ts=transitions(c,R);indices={};k=0
    for r in range(R):
        for j in range(16):
            indices[r,j]=list(range(k,k+len(ts[r])));k+=len(ts[r])
    obj=np.zeros(k);weight=np.zeros(k);rr=[];cc=[];vv=[];lo=[];hi=[]
    def row(terms,L,U):
        n=len(lo)
        for col,val in terms:
            if val:rr.append(n);cc.append(col);vv.append(val)
        lo.append(L);hi.append(U)
    for r in range(R):
        for j in range(16):
            ix=indices[r,j]
            row([(z,1) for z in ix],1,1)
            for z,(a,b,w,count) in zip(ix,ts[r]):obj[z]=w
    # each input bit after rotation is exactly a bit of the previous output
    for r in range(R-1):
        for j in range(16):
            for lane in range(4):
                sr=3-lane; pj=(j+ROT[sr])%16
                terms=[]
                for z,(a,b,w,count) in zip(indices[r,pj],ts[r]):terms.append((z, (b>>(3-lane))&1))
                for z,(a,b,w,count) in zip(indices[r+1,j],ts[r+1]):terms.append((z,-((a>>(3-lane))&1)))
                row(terms,0,0)
    # final state nonzero, and first round active too (a nonzero final enforces active first because invertible rounds)
    row([(z,1) for j in range(16) for z,(a,b,w,co) in zip(indices[R-1,j],ts[-1]) if a],1,np.inf)
    row([(z,1) for j in range(16) for z,(a,b,w,co) in zip(indices[0,j],ts[0]) if b],1,np.inf)
    mat=coo_matrix((vv,(rr,cc)),shape=(len(lo),k)).tocsr()
    t0=time.time();res=milp(obj,integrality=np.ones(k,dtype=int),bounds=Bounds(0,1),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':time_limit,'mip_rel_gap':gap})
    out={'c':c,'rounds':R,'status':int(res.status),'message':res.message,'seconds':time.time()-t0,'n_vars':k,'n_constraints':len(lo),'objective':None if res.fun is None else float(res.fun),'dual_bound':float(getattr(res,'mip_dual_bound',np.nan)),'gap':float(getattr(res,'mip_gap',np.nan))}
    if res.x is not None:
        trail=[]
        for r in range(R):
            curr=[]
            for j in range(16):
                z=indices[r,j][int(np.argmax(res.x[indices[r,j]]))]
                a,b,w,co=ts[r][z-indices[r,j][0]]
                curr.append({'a':a,'b':b,'weight':w,'count':co})
            trail.append(curr)
        out['trail']=trail
        out['independent_weight']=sum(x['weight'] for row in trail for x in row)
        out['active_counts']=[sum(x['a']!=0 or x['b']!=0 for x in row) for row in trail]
        out['first_output']=[x['b'] for x in trail[0]]
        out['last_input']=[x['a'] for x in trail[-1]]
        # independent transition/sbox diffusion check
        for r in range(R-1):
            for j in range(16):
                got=0
                for lane in range(4):
                    sr=3-lane; pj=(j+ROT[sr])%16
                    bit=(trail[r][pj]['b']>>(3-lane))&1
                    got|=bit<<(3-lane)
                assert got==trail[r+1][j]['a'],(r,j,got,trail[r+1][j]['a'])
    return out

if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('--rounds',type=int,default=4);pa.add_argument('--c',type=int,nargs='+',default=[1,5,11]);pa.add_argument('--time',type=float,default=30);pa.add_argument('--output',required=True);args=pa.parse_args()
    arr=[]
    for c in args.c:
        rec=solve(c,args.rounds,args.time)
        arr.append(rec)
        print('C=',c,'R=',args.rounds,'STATUS',rec['status'],'OBJ',rec['objective'],'BOUND',rec['dual_bound'],'GAP',rec['gap'],'SEC',round(rec['seconds'],2),flush=True)
        Path(args.output).write_text(json.dumps(arr,indent=2))
