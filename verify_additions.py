#!/usr/bin/env python3
"""Verify the archived records in this supplement without changing them."""
from collections import Counter
from pathlib import Path
import csv, hashlib, math, subprocess, sys
ROOT=Path(__file__).resolve().parent

def read_rows(p):
    with (ROOT/p).open(newline='') as f:return list(csv.DictReader(f))

def verify():
    prov=read_rows('SOURCE_PROVENANCE.csv')
    assert len(prov)==141, len(prov)
    for rec in prov:
        p=ROOT/rec['release_path']
        assert p.is_file() and p.stat().st_size==int(rec.get('release_bytes',rec['bytes']))
        assert hashlib.sha256(p.read_bytes()).hexdigest()==rec.get('release_sha256',rec['sha256']),p
    print('PASS all 141 included files match their recorded public-release hashes')

    totals=Counter(); keyhits={1:[],2:[]}
    files=sorted((ROOT/'gift_keyed_events').glob('gift64_rounds_*.csv'))
    assert len(files)==4
    for file in files:
        rows=list(csv.DictReader(file.open(newline='')))
        assert len(rows)==160
        assert {(int(x['key_index']),int(x['condition']),int(x['round'])) for x in rows}=={
            (k,c,r) for k in range(16) for c in (1,2) for r in range(1,6)}
        for x in rows:
            assert int(x['pairs'])==1_000_000
            c=int(x['condition']);r=int(x['round']); h=int(x['matches'])
            totals[c,r]+=h
            if r==5:keyhits[c].append(h)
    assert totals=={
        (1,1):2001382,(2,1):2999132,(1,2):499672,(2,2):749289,
        (1,3):62824,(2,3):93753,(1,4):15551,(2,4):23418,
        (1,5):426,(2,5):706}, totals
    n=1_000_000;Q=2**19
    def one_hit(h):return 1-math.prod((n-Q-j)/(n-j) for j in range(h))
    est={c:sum(map(one_hit,hs))/len(hs) for c,hs in keyhits.items()}
    assert abs(est[1]-0.9671069291)<1e-9 and abs(est[2]-0.9970585309)<1e-9
    print('PASS GIFT-64: 64M pairs/relation; 5R event totals 426 and 706; unbiased Q=2^19 estimates',est)
    cpp=ROOT/'gift_keyed_events/source/gift64_reference_keyed_pairs.cpp'
    assert cpp.is_file() and 'key_index,condition,round,pairs,matches' in cpp.read_text()
    assert (ROOT/'gift_keyed_events/source/gift64_test_encryption.cpp').is_file()
    print('PASS original GIFT-64 keyed-event C++ generator and encryption test source are present')

    skinny=read_rows('skinny_schedule/INNERC_TK3_OUTPUT_EVENT_VALIDATION_32KEYS.csv')
    assert len(skinny)==96
    events=Counter()
    keys=set()
    targets={}
    for x in skinny:
        k=(x['case'],x['seed'],x['key_index']);assert k not in keys;keys.add(k)
        assert int(x['attempts'])==1_000_000
        events[x['case']]+=int(x['output_matches'])
        targets.setdefault(x['case'],set()).add(x['full_target_difference'])
    assert dict(events)=={'tk3_11r_ordinary':468,'tk3_11r_inner':229,
                         'tk3_11r_schedule_optimized':171}
    assert targets=={'tk3_11r_ordinary':{'2202020000520202'},
                     'tk3_11r_inner':{'2202020000520202'},
                     'tk3_11r_schedule_optimized':{'8808080000780808'}}
    print('PASS SKINNY related-TK3 11R: 32M pairs/relation; 468 / 229 / 171 counts')

    for cipher in ('midori4','klein4'):
        folder=ROOT/'four_round_solver_logs'/cipher
        logs=sorted(folder.glob('*.gurobi.log'))
        assert len(logs)==22,len(logs)
        assert all('Optimal solution found' in p.read_text(errors='replace')
                   and 'gap 0.0000%' in p.read_text(errors='replace') for p in logs)
        assert len(list(csv.DictReader((folder/'summary.csv').open(newline=''))))==45
    print('PASS 44 zero-gap Gurobi logs, 45 summary rows for each 4R cipher')

    gl4=read_rows('gl4/reference/certified/GL4_GIFT_ALL_LINEAR_MAPS.csv')
    assert len(gl4)==20160
    assert sum(int(x['is_field_multiplier']) for x in gl4)==43
    assert sum(float(x['one_active_2r_GIFT64'])<3.41503749927885-1e-7 for x in gl4)==773
    out=subprocess.run([sys.executable,str(ROOT/'gl4/source/verify_gl4_independent.py')],
                        capture_output=True,text=True,check=True)
    assert 'PASS all 20160x15' in out.stdout
    print('PASS independent full GL(4,2) enumeration: 20,160 maps, 43 field multipliers, 773 better 2R choices')

    # Actual-key SKINNY/TK3 five-round output events: distinct from related-tweakey.
    expected={1:(1264622,249857),2:(92738,62544),3:(6284,15756),
              4:(1153,4189),5:(329,550)}
    sums=Counter(); trials=Counter(); keyed={}; rows_seen=set()
    for batch in ('A','B'):
        file=f'skinny5_single_key/results/skinny5_paired_seed{batch}.csv'
        rows=read_rows(file)
        assert len(rows)==160,(file,len(rows))
        assert {(q['relation'],int(q['key_index']),int(q['round'])) for q in rows} == {
            (mode,i,r) for mode in ('xor','inner_c4') for i in range(16) for r in range(1,6)}
        for q in rows:
            mode=q['relation']; i=int(q['key_index']); r=int(q['round'])
            key=(batch,mode,i,r); assert key not in rows_seen; rows_seen.add(key)
            n=int(q['pairs']);h=int(q['full_output_matches']);s=int(q['stem_matches'])
            assert n==2_000_000 and 0<=s<=h<=n
            sums[mode,r]+=h
            if r==5:keyed[batch,i,mode]=h
            trials[mode,r]+=n
    assert len(rows_seen)==320
    for r,(ic,xor) in expected.items():
        assert sums['inner_c4',r]==ic and sums['xor',r]==xor
        assert trials['inner_c4',r]==64_000_000 and trials['xor',r]==64_000_000
    summary=read_rows('skinny5_single_key/results/skinny5_paired_summary.csv')
    assert len(summary)==5
    for q in summary:
        r=int(q['round']); assert int(q['pairs_per_relation'])==64_000_000
        assert (int(q['inner_matches']),int(q['xor_matches']))==expected[r]
    assert sum(keyed[b,i,'xor']>keyed[b,i,'inner_c4'] for b in ('A','B') for i in range(16))==21
    assert sum(keyed[b,i,'xor']<keyed[b,i,'inner_c4'] for b in ('A','B') for i in range(16))==8
    assert sum(keyed[b,i,'xor']==keyed[b,i,'inner_c4'] for b in ('A','B') for i in range(16))==3
    # Independent corroboration of SKINNY known-answer tests requires a C++17 compiler.
    assert (ROOT/'skinny5_single_key/source/scalar_skinny5_output_paired.cpp').is_file()
    assert (ROOT/'skinny5_single_key/source/check_cpp_vectors.cpp').is_file()
    print('PASS SKINNY 5R single-key raw CSVs: 320 records, 64M pairs/condition, 329 inner / 550 XOR; key-ordering 8/21/3')

    print('PASS included evidence only; original SKINNY seed values remain undocumented')

if __name__=='__main__':verify()
