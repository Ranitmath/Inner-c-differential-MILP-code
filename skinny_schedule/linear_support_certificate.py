#!/usr/bin/env python3
"""Pure-GF(2) necessary support test for SKINNY difference trails.
Ignores the S-box DDT entirely, but includes the true tweakey schedule, exact
ShiftRows/MixColumns and zero vs potentially nonzero S-box boundaries.
If a required-active nibble is forced zero throughout the kernel, there is
an unconditional symbolic certificate that the support is impossible.
"""
import itertools,json,sys
from pathlib import Path
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p))
import indocrypt_skinny_audit_reference as R


def certificates(case,components):
    from tk2_lower9_data import TRAIL as LOWER9
    source=R.TK2_UP['ordinary'] if case=='tk2_upper8' else LOWER9 if case=='tk2_lower9' else R.TK3_11['ordinary']
    num=2 if case.startswith('tk2_') else 3
    rounds=len(source)
    X=[[int(z,16)!=0 for z in st] for st,out in source]
    Y=[[int(z,16)!=0 for z in out] for st,out in source]
    varnames=[]
    for r in range(rounds-1):
        for j in range(16):
            if Y[r][j]:varnames.extend([('Y',r,j,bit) for bit in range(4)])
        for j in range(16):
            if X[r+1][j]:varnames.extend([('X',r+1,j,bit) for bit in range(4)])
    for comp in components:
        for j in range(16):
            for bit in range(4):varnames.append(('TK',comp,j,bit))
    lookup={n:i for i,n in enumerate(varnames)}
    inv_basis={}
    for i in range(16):
        for bit in range(4):
            val=[0]*16;val[i]=1<<bit
            inv_basis[i,bit]=R.inv_linear(val)
    tkeffects={}
    for comp in components:
        for i in range(16):
            for bit in range(4):
                delta=[[0]*16 for _ in range(num)];delta[comp][i]=1<<bit
                tkeffects[comp,i,bit]=R.schedule(delta,rounds)
    rows=[];eqinfo=[]
    for r in range(rounds-1):
        for i in range(16):
            for bit in range(4):
                mask=0
                src=('Y',r,i,bit)
                if src in lookup:mask^=1<<lookup[src]
                for j in range(16):
                    for b in range(4):
                        if (inv_basis[j,b][i]>>bit)&1:
                            src=('X',r+1,j,b)
                            if src in lookup:mask^=1<<lookup[src]
                for k,trace in tkeffects.items():
                    if (trace[r][i]>>bit)&1:mask^=1<<lookup[('TK',*k)]
                rows.append(mask);eqinfo.append((r,i,bit))
    piv={}
    for i,row in enumerate(rows):
        v=row;combo=1<<i
        while v:
            bit=(v&-v).bit_length()-1
            if bit in piv:
                v^=piv[bit][0];combo^=piv[bit][1]
            else:piv[bit]=(v,combo);break
    free=[j for j in range(len(varnames)) if j not in piv]
    basis=[]
    for j in free:
        s=1<<j
        for pivot in sorted(piv,reverse=True):
            parity=((piv[pivot][0]&s).bit_count()&1)
            if parity:s^=1<<pivot
        assert all((r&s).bit_count()%2==0 for r in rows)
        basis.append(s)
    active_nibbles=[]
    for r in range(rounds-1):
        active_nibbles.extend([('Y',r,i) for i,z in enumerate(Y[r]) if z])
        active_nibbles.extend([('X',r+1,i) for i,z in enumerate(X[r+1]) if z])
    impossible=[];possible=[];certificates=[]
    for tag,r,i in active_nibbles:
        bits=[lookup[(tag,r,i,b)] for b in range(4)]
        can_nonzero=any((v>>idx)&1 for v in basis for idx in bits)
        (possible if can_nonzero else impossible).append([tag,r+1,i])
        if not can_nonzero:
            local=[]
            for b in range(4):
                unit=1<<lookup[(tag,r,i,b)]; cur=unit; combo=0
                while cur:
                    bit=(cur&-cur).bit_length()-1
                    assert bit in piv,(tag,r,i,b)
                    prow,pmask=piv[bit]
                    cur^=prow;combo^=pmask
                assert cur==0
                check=0;eqs=[]
                for j,row in enumerate(rows):
                    if combo>>j&1:
                        check^=row;eqs.append({'round':eqinfo[j][0]+1,'cell':eqinfo[j][1],
                             'bit_lsb':eqinfo[j][2]})
                assert check==unit
                local.append({'bit_lsb':b,'xor_of_zero_rhs_equations':eqs,'length':len(eqs)})
            certificates.append({'forced_zero_cell':[tag,r+1,i],'four_bit_proofs':local})
    return {'case':case,'allowed_components':[f'TK{i+1}' for i in components],
       'linear_equations':len(rows),'binary_variables':len(varnames),'linear_rank':len(piv),
       'kernel_dimension':len(free),'active_nibbles_required':len(active_nibbles),
       'forced_zero_active_nibbles':impossible,'zero_proof_certificates':certificates,
       'nontrivial_possible_nibbles':len(possible)}
if __name__=='__main__':
 ans=[]
 for case in ('tk2_upper8','tk2_lower9','tk3_11r'):
  for comps in ([(0,),(0,1)] if case.startswith('tk2_') else [(0,),(0,1),(0,1,2)]):
   a=certificates(case,comps);ans.append(a)
   print(case,comps,'forced_zero',a['forced_zero_active_nibbles'],'rank',a['linear_rank'],'kernel',a['kernel_dimension'])
 (p/'linear_support_results.json').write_text(json.dumps(ans,indent=2))
