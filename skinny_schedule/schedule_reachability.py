#!/usr/bin/env python3
"""Independent GF(2) key-schedule reachability and short XOR unsat certificate.
Uses actual SKINNY TK permutation and LFSR on master DIFFERENCES.
Source trails transcribed in indocrypt_skinny_audit_reference.py.
"""
import json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import indocrypt_skinny_audit_reference as ref


def inferred_differences(records):
    xys=[(ref.arr(a),ref.arr(b)) for a,b in records]
    out=[]
    for r in range(len(xys)-1):
        target=ref.xor(ref.inv_linear(xys[r+1][0]),xys[r][1])
        assert target[8:]==[0]*8
        out.append(target)
    return out


def test_schedule(target, ncomps, editable_comps):
    eqs=[]
    for r, round_diff in enumerate(target):
        for i in range(8):
            for bit in range(4):
                eqs.append((r,i,bit,(round_diff[i]>>bit)&1))
    positions=[]
    for c in editable_comps:
        positions += [(c,i,b) for i in range(16) for b in range(4)]
    n=len(positions)
    lhs=[0]*len(eqs)
    for j,(c,i,b) in enumerate(positions):
        k=[[0]*16 for _ in range(ncomps)]
        k[c][i]=1<<b
        scheduled=ref.schedule(k,len(target))
        for idx,(r,v,d,_) in enumerate(eqs):
            if scheduled[r][v]>>d &1:lhs[idx]|=1<<j
    piv={}
    for idx,(coeff,eq) in enumerate(zip(lhs,eqs)):
        v=coeff;rhs=eq[-1]; mask=1<<idx
        while v:
            j=(v&-v).bit_length()-1
            if j in piv:
                old,pr,pmask=piv[j]
                v^=old;rhs^=pr;mask^=pmask
            else:
                piv[j]=(v,rhs,mask)
                break
        if not v and rhs:
            witness=[i for i in range(len(eqs)) if mask>>i&1]
            # Verify certificate: the selected linear equations cancel on LHS and XOR to one on RHS.
            checklhs=0;checkrhs=0
            for i in witness:
                checklhs^=lhs[i];checkrhs^=eqs[i][-1]
            assert checklhs==0 and checkrhs==1
            return {'feasible':False,'rank':len(piv),'n_master_variables':n,
              'contradiction_round':eq[0]+1,'xor_certificate':[
                {'round':eqs[i][0]+1,'cell':eqs[i][1],'bit_lsb':eqs[i][2],
                 'required_bit':eqs[i][3]} for i in witness],
              'certificate_length':len(witness), 'certificate_checked':True}
    return {'feasible':True,'rank':len(piv),'n_master_variables':n,
      'free_bits':n-len(piv)}


def main():
    from tk2_lower9_data import TRAIL as LOWER9
    cases=[('TK2_9R_lower',LOWER9,2),('TK2_8R_ordinary',ref.TK2_UP['ordinary'],2),('TK2_8R_inner',ref.TK2_UP['inner'],2),
           ('TK3_11R_ordinary',ref.TK3_11['ordinary'],3),('TK3_11R_inner',ref.TK3_11['inner'],3)]
    rows=[]
    for name,trail,num in cases:
        target=inferred_differences(trail)
        z={'case':name,'rounds_inferred':len(target)}
        for allowed in ([0],list(range(num)),list(range(num-1)) if num>2 else [0]):
            k='+'.join(f'TK{i+1}' for i in allowed)
            z[k]=test_schedule(target,num,allowed)
        rows.append(z)
    (here/'schedule_reachability_results.json').write_text(json.dumps(rows,indent=2))
    for z in rows:
        print(z['case'])
        for k,v in z.items():
            if k in ('case','rounds_inferred'):continue
            print(' ',k,v['feasible'],'rank',v['rank'],'fail-round',v.get('contradiction_round'),'proof-len',v.get('certificate_length'))
    assert all(z['TK1']['feasible']==False for z in rows)
    assert all(z['TK1+TK2']['feasible'] for z in rows if z['case'].startswith('TK2'))
    assert all(z['TK1+TK2+TK3']['feasible'] for z in rows if z['case'].startswith('TK3'))
if __name__=='__main__':main()
