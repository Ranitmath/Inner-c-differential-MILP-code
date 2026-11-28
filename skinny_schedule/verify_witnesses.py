#!/usr/bin/env python3
"""Independently replay each C++ Monte Carlo pair via the Python SKINNY implementation."""
import csv,json,sys
from pathlib import Path
here=Path(__file__).resolve().parent;sys.path.insert(0,str(here))
import indocrypt_skinny_audit_reference as R
cases={c['name']:c for c in json.loads((here/'original_trail_cases.json').read_text())}
result=[]
for row in csv.DictReader(open(here/'paired_exact_witnesses.tsv'),delimiter='\t'):
    c=cases[row['case']];nc=2 if c['model']=='TK2' else 3
    base=[R.arr(row[f'base_TK{k+1}']) for k in range(nc)]
    other=[R.arr(row[f'partner_TK{k+1}']) for k in range(nc)]
    diffs=[R.arr(z) for z in c['master_tweakey_differences']]
    assert all(R.xor(k,l)==d for k,l,d in zip(base,other,diffs))
    pt1=R.arr(row['plaintext_1']);pt2=R.arr(row['plaintext_2'])
    for i,(x,y) in enumerate(zip(pt1,pt2)):
        m=c['affine_maps'].get(str(i))
        if m:assert y==(R.gf_mul(m['c'],x)^m['a'])
        else:assert y==(x^int(c['X'][0][i],16))
    ct1,t1=R.encrypt(pt1,base,c['rounds'],trace=True)
    ct2,t2=R.encrypt(pt2,other,c['rounds'],trace=True)
    assert R.hstr(ct1)==row['ciphertext_1']
    assert R.hstr(ct2)==row['ciphertext_2']
    for r in range(c['rounds']):
        dx=R.hstr(R.xor(t1[r][0],t2[r][0]))
        dy=R.hstr(R.xor(t1[r][1],t2[r][1]))
        assert dy==c['Y'][r],(c['name'],r,'Y',dy,c['Y'][r])
        if r>0:assert dx==c['X'][r],(c['name'],r,'X',dx,c['X'][r])
    result.append({'name':c['name'],'key_index':row['key_index'],'plaintext':row['plaintext_1'],
                   'partner_plaintext':row['plaintext_2'],'partner_ciphertext':row['ciphertext_2'],
                   'replay_all_rounds':'PASS','master_key_schedule':'PASS'})
(here/'witness_verification.json').write_text(json.dumps(result,indent=2))
from collections import Counter
print('PASS independently reverified',len(result),'paired actual-encryption witnesses:',dict(Counter(v['name'] for v in result)))
