#!/usr/bin/env python3
"""Reference-coordinate, exact projected-boundary GIFT-64 MILP, Gurobi edition.

Extends the preserved 30 October solver with certified Matsui segment bounds,
profile-class deduplication, archive-validated hints/starts, and decision-first
search for a trail strictly better than the already certified c=2 candidate.

Caution: OPTIMAL/INFEASIBLE are *solver-reported* conclusions with floating
log2 probabilities, not independently emitted formal B&B proof certificates.
"""
from __future__ import annotations
import argparse, hashlib, json, math, os, platform, sys, time
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from gift_exact_scipy import transitions, ddt, counts  # preserved, checked reference model

REFERENCE_BEST=16.415037499278
REPS={1:(1,),2:(2,9),3:(3,14),4:(4,13),5:(5,11),6:(6,7),8:(8,15),10:(10,12)}

def sha(path:Path):return hashlib.sha256(path.read_bytes()).hexdigest()

def atomic_json(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.tmp')
    temp.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
    temp.replace(path)

def dest(src):
    """MSB-first reference bit position from designers' LSB-first P."""
    def gift_p(i):return 4*(i//16)+16*((3*((i%16)//4)+(i%4))%4)+(i%4)
    return 63-gift_p(63-src)

def verify_trail(trail,c,R,tol=2e-6):
    """Reconstruct independent transition multiplicities and bit equations."""
    assert len(trail)==R and all(len(row)==16 for row in trail)
    d=ddt(); f=counts(c)
    weight=0
    for r,row in enumerate(trail):
        for j,cell in enumerate(row):
            a,b=int(cell['a']),int(cell['b'])
            if r==0:
                assert a==0
                count=16 if b==0 else max(f[aa][b] for aa in range(16))
            elif r==R-1:
                assert b==0
                count=16 if a==0 else max(d[a])
            else:
                count=d[a][b]
            assert count>0 and count==int(cell['count']),(r,j,count,cell)
            w=4-math.log2(count)
            assert abs(w-float(cell['weight']))<tol,(r,j,w,cell['weight'])
            weight+=w
    assert any(cell['b'] for cell in trail[0])
    assert any(cell['a'] for cell in trail[-1])
    for r in range(R-1):
        for src in range(64):
            dst=dest(src); sj,sl=divmod(src,4); dj,dl=divmod(dst,4)
            assert ((trail[r][sj]['b']>>(3-sl))&1)==((trail[r+1][dj]['a']>>(3-dl))&1),(r,src,dst)
    return weight

def validated_archive(c,R):
    for pat in (f'gift64_{R}r_c{c}_new.json',):
        path=BASE/'reference/warmstarts'/pat
        if not path.exists():continue
        entries=json.loads(path.read_text())
        for x in entries:
            if x['c']==c and x['rounds']==R and x['convention']=='reference' and 'trail' in x:
                w=verify_trail(x['trail'],c,R)
                if abs(w-float(x['objective']))>2e-5:raise ValueError('Archived warm start weight mismatch')
                return x['trail'],str(path.relative_to(BASE))
    return None,None

def main():
    p=argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--c',type=int,required=True,choices=[1,2,3,4,5,6,8,10])
    p.add_argument('--rounds',type=int,default=5)
    p.add_argument('--mode',choices=['beat','exact'],default='beat',help='beat = try to prove no trail better than reference threshold')
    p.add_argument('--threshold',type=float,default=REFERENCE_BEST)
    p.add_argument('--strict-epsilon',type=float,default=1e-6,help='beat mode looks for W <= threshold - epsilon')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--focus',type=int,default=3,choices=range(4))
    p.add_argument('--segment-epsilon',type=float,default=1e-4,help='subtract from each certified Matsui segment bound')
    p.add_argument('--no-segment-cuts',action='store_true')
    p.add_argument('--no-activity-budget',action='store_true',help='disable proven total-active-cell cover cut')
    p.add_argument('--disable-mipsol-checkpoint',action='store_true',help='disable per-incumbent JSON checkpoint')
    p.add_argument('--nodefile-dir',type=Path)
    p.add_argument('--nodefile-start',type=float,default=1.0)
    p.add_argument('--out',type=Path,default=BASE/'outputs/gift64')
    p.add_argument('--export-mps',action='store_true')
    p.add_argument('--seed',type=int,default=0)
    args=p.parse_args()
    if args.rounds!=5: p.error('This proof-oriented checkpoint supports exactly R=5; original solver supports other R.')
    if args.strict_epsilon<1e-8 or args.segment_epsilon<1e-7:p.error('safety margins too small for reliable numerical runs')
    if args.c not in REPS:p.error('only representative profiles are allowed')
    try:import gurobipy as gp
    except ImportError:raise SystemExit('Requires licensed gurobipy; run scripts/00_preflight.sh on workstation')
    GRB=gp.GRB
    output=args.out/f'gift64_r5_c{args.c:02x}_{args.mode}'
    output.mkdir(parents=True,exist_ok=True)
    params={k:v for k,v in vars(args).items() if not isinstance(v,Path)}
    params['out']=str(args.out);params['nodefile_dir']=str(args.nodefile_dir) if args.nodefile_dir else None
    info={'params':params,'python':sys.version,'platform':platform.platform(),
          'gurobi_version':gp.gurobi.version(),
          'input_hashes':{f.name:sha(f) for f in [Path(__file__),Path(__file__).with_name('gift_exact_scipy.py'),BASE/'reference/gift64_certified_segment_bounds.json']}}
    atomic_json(output/'provenance.json',info)
    ts=transitions(args.c,args.rounds)
    selectors={};model=gp.Model(f'gift64_ref_r5_c{args.c}_{args.mode}')
    model.Params.Threads=args.threads
    model.Params.MIPFocus=args.focus
    model.Params.MIPGap=0.0
    model.Params.MIPGapAbs=0.0
    # No TimeLimit/WorkLimit/NodeLimit; Gurobi stops only at a solver terminal status.
    model.Params.Seed=args.seed
    model.Params.LogFile=str((output/'gurobi.log').resolve())
    if args.nodefile_dir:
        args.nodefile_dir.mkdir(parents=True,exist_ok=True)
        model.Params.NodefileStart=args.nodefile_start
        model.Params.NodefileDir=str(args.nodefile_dir.resolve())
    for r in range(args.rounds):
        for j in range(16):
            v=[model.addVar(vtype=GRB.BINARY,name=f'x_{r}_{j}_{t}') for t in range(len(ts[r]))]
            selectors[r,j]=v
            model.addConstr(gp.quicksum(v)==1,name=f'onehot_{r}_{j}')
    model.update()
    expr=[]
    for r in range(args.rounds):
        expr.append(gp.quicksum(float(w)*v for j in range(16)
            for v,(_,_,w,_) in zip(selectors[r,j],ts[r])))
    obj=gp.quicksum(expr);model.setObjective(obj,GRB.MINIMIZE)
    for r in range(args.rounds-1):
        for src in range(64):
            dst=dest(src);sj,sl=divmod(src,4);dj,dl=divmod(dst,4)
            lhs=gp.quicksum(v for v,(_,b,_,_) in zip(selectors[r,sj],ts[r]) if (b>>(3-sl))&1)
            rhs=gp.quicksum(v for v,(a,_,_,_) in zip(selectors[r+1,dj],ts[r+1]) if (a>>(3-dl))&1)
            model.addConstr(lhs==rhs,name=f'perm_{r}_{src}')
    for r in range(args.rounds):
        model.addConstr(gp.quicksum(v for j in range(16)
           for v,(a,b,_,_) in zip(selectors[r,j],ts[r]) if a or b)>=1,name=f'nonzero_round_{r}')
    bounds=json.loads((BASE/'reference/gift64_certified_segment_bounds.json').read_text())
    cut_log=[]
    if not args.no_segment_cuts:
        for length in (2,3,4):
            for start in range(0,args.rounds-length+1):
                cc=args.c if start==0 else 1
                proof=bounds['segment_lb'][str(cc)][str(length)]
                lb=float(proof['bound'])-args.segment_epsilon
                assert lb>0
                model.addConstr(gp.quicksum(expr[start:start+length])>=lb,name=f'certified_lb_{start}_{length}')
                cut_log.append({'start':start,'length':length,'lower_bound_after_margin':lb,'source':proof['source'],'c_profile':cc})
    atomic_json(output/'segment_cuts.json',cut_log)
    if args.mode=='beat':
        cutoff=args.threshold-args.strict_epsilon
        model.addConstr(obj<=cutoff,name='strict_improvement_decision')
        # For decision we need any feasible below cutoff, not full minimization.
        model.Params.SolutionLimit=1
    # A nonzero S-box transition can have at most six preimages among sixteen,
    # as exhaustively verified below for every layer. Therefore each active
    # entry cell costs at least log2(16/6). Given a feasible upper bound U,
    # a better trail cannot have more than floor(U/log2(16/6)) active cells.
    # In 'beat' mode U is the cutoff. In 'exact' mode a saved verified
    # characteristic provides U; otherwise this redundant cut is omitted.
    trail,trail_source=validated_archive(args.c,args.rounds)
    cut_metadata={'enabled':False,'minimum_active_weight':None,'maximum_active_cells':None}
    if not args.no_activity_budget:
        max_count=max(cnt for layer in ts for a,b,w,cnt in layer if a or b)
        # The inactive identity selector has count=16, excluded above.
        if max_count>=16: raise ValueError('A nonzero transition has zero cost; activity cut unsafe')
        min_weight=math.log2(16/max_count)
        upper=(args.threshold-args.strict_epsilon if args.mode=='beat' else
               verify_trail(trail,args.c,args.rounds) if trail else None)
        if upper is not None:
            # Numerical slack always biases toward keeping too many cells.
            max_active=min(16*args.rounds,math.floor((upper+1e-7)/min_weight))
            active=gp.quicksum(v for r in range(args.rounds) for j in range(16)
                for v,(a,b,w,cnt) in zip(selectors[r,j],ts[r]) if a or b)
            model.addConstr(active<=max_active,name='safe_active_cell_budget')
            cut_metadata={'enabled':True,'minimum_active_weight':min_weight,
                'maximum_active_cells':max_active,'incumbent_based_upper':upper,
                'max_active_transition_multiplicity':max_count}
    atomic_json(output/'activity_cut.json',cut_metadata)
    if trail:
        for r in range(args.rounds):
            for j in range(16):
                ab=(trail[r][j]['a'],trail[r][j]['b'])
                choices=[k for k,(a,b,_,_) in enumerate(ts[r]) if (a,b)==ab]
                if len(choices)!=1:raise RuntimeError('Warm start not uniquely mapped')
                winner=choices[0]
                for k,var in enumerate(selectors[r,j]):
                    var.VarHintVal=float(k==winner)
                    var.VarHintPri=2 if k==winner else 1
                    if args.mode=='exact':var.Start=float(k==winner)
    model.update()
    # Reuse a previous same-instance MIP start if the workstation job was
    # interrupted after an incumbent had been saved. Gurobi checks feasibility.
    resume_start=output/'incumbent.mst'
    if args.mode=='exact' and resume_start.exists():
        model.read(str(resume_start.resolve()))
    # Previous callback checkpoint is encoded as one selector index per cell.
    # It is not a proof or a node-tree restart; it is a warm start only.
    cp=output/'checkpoint_incumbent.json'
    if cp.exists() and args.mode=='exact' and not resume_start.exists():
        ck=json.loads(cp.read_text())
        if ck.get('c')==args.c and ck.get('rounds')==args.rounds and ck.get('source_sha256')==sha(Path(__file__)):
            if len(ck.get('selectors',[]))==args.rounds:
                for r,row in enumerate(ck['selectors']):
                    if len(row)!=16:continue
                    for j,k in enumerate(row):
                        if 0<=k<len(selectors[r,j]):
                            for q,v in enumerate(selectors[r,j]):v.Start=float(q==k)
    model.update()
    if args.export_mps:model.write(str((output/'model.mps.gz').resolve()))
    atomic_json(output/'launch.json',{'created_time_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'warmstart_source':trail_source,'num_vars':model.NumVars,'num_constraints':model.NumConstrs,'mode':args.mode})
    def callback(m,where):
        if where==GRB.Callback.MIPSOL and not args.disable_mipsol_checkpoint:
            # Save each *improving* feasible incumbent without stopping search.
            # Writes only a small JSON warm-start, never the branch-and-bound tree.
            val=float(m.cbGet(GRB.Callback.MIPSOL_OBJ))
            if val+1e-8<getattr(m,'_best_saved',float('inf')):
                selected=[]
                for r in range(args.rounds):
                    row=[]
                    for j in range(16):
                        values=m.cbGetSolution(selectors[r,j])
                        row.append(max(range(len(values)),key=lambda k:values[k]))
                    selected.append(row)
                atomic_json(output/'checkpoint_incumbent.json',
                    {'c':args.c,'rounds':args.rounds,'objective':val,
                     'selectors':selected,'source_sha256':sha(Path(__file__))})
                m._best_saved=val
        if where==GRB.Callback.MIP:
            now=time.monotonic()
            if now-getattr(m,'_last_heartbeat',0)<60:return
            m._last_heartbeat=now
            vals={'elapsed_seconds':float(m.cbGet(GRB.Callback.RUNTIME)),
                'incumbent':float(m.cbGet(GRB.Callback.MIP_OBJBST)),
                'best_bound':float(m.cbGet(GRB.Callback.MIP_OBJBND)),
                'nodes':float(m.cbGet(GRB.Callback.MIP_NODCNT))}
            atomic_json(output/'progress.json',vals)
    model._last_heartbeat=time.monotonic()
    model._best_saved=float('inf')
    start=time.monotonic()
    try:
        model.optimize(callback)
    except KeyboardInterrupt:
        # Gurobi often returns with INTERRUPTED on Ctrl+C; this guard
        # preserves a status record even when Python receives the signal.
        model.terminate()
    elapsed=time.monotonic()-start
    names={GRB.OPTIMAL:'OPTIMAL',GRB.INFEASIBLE:'INFEASIBLE',GRB.TIME_LIMIT:'TIME_LIMIT',GRB.INTERRUPTED:'INTERRUPTED',GRB.SOLUTION_LIMIT:'SOLUTION_LIMIT'}
    status=names.get(model.Status,str(model.Status))
    res={'cipher':'GIFT-64','rounds':args.rounds,'c':args.c,'mode':args.mode,
         'bit_convention':'designers-reference-MSB','entry_relation':'cell-selective; inactive x_prime=x',
         'solver':'gurobi','solver_version':gp.gurobi.version(),'status':status,'status_code':int(model.Status),
         'elapsed_seconds':elapsed,'proven_global_optimum':bool(args.mode=='exact' and model.Status==GRB.OPTIMAL),
         'certified_no_better_below_cutoff':bool(args.mode=='beat' and model.Status==GRB.INFEASIBLE),
         'decision_cutoff':args.threshold-args.strict_epsilon if args.mode=='beat' else None,
         'objective':None,'dual_bound':None,'mip_gap':None,'incumbent_available':bool(model.SolCount),
         'warmstart_source':trail_source,'num_vars':model.NumVars,'num_constraints':model.NumConstrs}
    try:res['dual_bound']=float(model.ObjBound)
    except Exception:pass
    if model.SolCount:
        res['objective']=float(model.ObjVal)
        res['mip_gap']=float(model.MIPGap)
        chosen=[]
        for r in range(args.rounds):
            layer=[]
            for j in range(16):
                z=[k for k,v in enumerate(selectors[r,j]) if v.X>.5]
                if len(z)!=1:raise AssertionError(('non-onehot',r,j,z))
                a,b,w,count=ts[r][z[0]]
                layer.append({'a':a,'b':b,'count':count,'weight':w})
            chosen.append(layer)
        w=verify_trail(chosen,args.c,args.rounds)
        assert abs(w-res['objective'])<2e-5,(w,res['objective'])
        res['independently_checked_trail_weight']=w
        res['trail']=chosen
        model.write(str((output/'incumbent.mst').resolve()))
        model.write(str((output/'incumbent.sol').resolve()))
    atomic_json(output/'result.json',res)
    (output/'STATUS.txt').write_text(
        ('SOLVER_OPTIMAL_FIXED_C' if res['proven_global_optimum'] else
         'SOLVER_NO_BETTER_BELOW_NUMERIC_CUTOFF' if res['certified_no_better_below_cutoff'] else
         'BETTER_FEASIBLE_TRAIL_FOUND' if args.mode=='beat' and model.SolCount else 'UNRESOLVED')+'\n')
    print(json.dumps({k:v for k,v in res.items() if k!='trail'},indent=2),flush=True)
    return 0 if (res['proven_global_optimum'] or res['certified_no_better_below_cutoff'] or (args.mode=='beat' and model.SolCount)) else 2

if __name__=='__main__':raise SystemExit(main())
