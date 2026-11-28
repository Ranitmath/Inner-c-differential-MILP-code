from pathlib import Path
from collections import defaultdict
from statistics import mean,stdev
import csv,json,math
p=Path(__file__).resolve().parent
fixed={
 ('tk2_upper8','0x13'):11.415037499279,('tk2_upper8','0x19'):12,('tk2_upper8','0x1f'):11.678071905113,
 ('tk2_lower9','0x13'):20,('tk2_lower9','0x19'):20,('tk2_lower9','0x1f'):20,
 ('tk3_11r','0x13'):19.245112497837,('tk3_11r','0x19'):19.034215715338,('tk3_11r','0x1f'):20,
}
result=[]
for case in ('tk2_upper8','tk2_lower9','tk3_11r'):
 for poly in ('0x13','0x19','0x1f'):
  if case=='tk2_upper8' and poly=='0x13':out='related_tk2_inner8r.json'
  elif case=='tk3_11r' and poly=='0x13':out='related_tk3_inner11r.json'
  else:out=f'{case}_{poly}_inner_all.json'
  d=json.loads((p/out).read_text())
  assert d['status']==0 and d['mip_gap']<=1e-8
  n=20 if case!='tk2_upper8' else 12
  result.append({'case':case,'poly':poly,'ordinary_schedule_constrained':n,
      'old_inner_fixed_round_differences':fixed[case,poly],
      'new_inner_master_schedule_constrained':d['verified_trail_weight'],
      'gain_vs_ordinary_bits':n-d['verified_trail_weight'],
      'extra_gain_over_fixed_theta_bits':fixed[case,poly]-d['verified_trail_weight'],
      'new_is_better_than_old': d['verified_trail_weight'] < fixed[case,poly]-1e-7,
      'solver':d['solver'],'status':d['status'],'mip_gap':d['mip_gap']})
with open(p/'schedule_constrained_comparison.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=result[0].keys());w.writeheader();w.writerows(result)

rows=defaultdict(dict)
for r in csv.DictReader(open(p/'paired_runs_5cases_CORRECTED.csv')):
 rows[r['case']][int(r['key_index'])]=int(r['hits'])
mc=[]
for case,ks in rows.items():
 total=sum(ks.values());n=1_000_000*len(ks);pred={'tk2_8r_ordinary':12,'tk2_8r_inner':11.415037499279,
 'tk3_11r_ordinary':20,'tk3_11r_inner':19.245112497837,'tk3_11r_schedule_optimized':17.92318440294917}[case]
 mc.append({'case':case,'independent_base_keys':len(ks),'samples_per_key':1000000,'plaintext_samples':n,
 'complete_trail_hits':total,'empirical_mean':total/n,'local_product_prediction':2**(-pred),
 'difference_from_product':total/n-2**(-pred)})
with open(p/'paired_experiment_summary.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=mc[0].keys());w.writeheader();w.writerows(mc)
paired=[]
for label,first,control in [('TK2 8R inner vs ordinary','tk2_8r_inner','tk2_8r_ordinary'),
    ('TK3 11R original inner vs ordinary','tk3_11r_inner','tk3_11r_ordinary'),
    ('TK3 11R schedule optimized inner vs ordinary','tk3_11r_schedule_optimized','tk3_11r_ordinary')]:
 diff=[rows[first][k]-rows[control][k] for k in sorted(rows[first])];nkeys=len(diff)
 avg=mean(diff);marg=2.13145*stdev(diff)/(nkeys**.5)
 paired.append({'comparison':label,'independent_key_pairs':nkeys,
 'mean_difference_per_plaintext':avg/1e6,'descriptive_95pct_key_cluster_t_low':(avg-marg)/1e6,
 'descriptive_95pct_key_cluster_t_high':(avg+marg)/1e6,
 'total_first_hits':sum(rows[first].values()),'total_control_hits':sum(rows[control].values())})
with open(p/'paired_comparisons.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=paired[0].keys());w.writeheader();w.writerows(paired)
print('9 comparison rows; 5 simulation cases; 3 pairwise controls')
for a in result:print(a['case'],a['poly'], 'new',round(a['new_inner_master_schedule_constrained'],6),'gain',round(a['gain_vs_ordinary_bits'],6))
