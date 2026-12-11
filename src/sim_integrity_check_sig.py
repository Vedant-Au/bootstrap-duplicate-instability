"""Session 28 (4 Nov 2026): execution integrity of out/SIM_SIG/core (A18), same checks as src/sim_integrity_check.py
(not a performance measure). Run from the project root: python3 src/sim_integrity_check_sig.py
-> out/SIM_SIG/core_integrity_R50.json. Also checks every rep 1..50 has ref b000 and b001..b100 per scheme."""
import numpy as np, glob, json, collections, os
B, R = 100, 50
st=collections.Counter(); nonf=0; files=0; plat=collections.defaultdict(set); cfg=set(); missing=[]
for r in range(1, R+1):
    if not os.path.exists(f'out/SIM_SIG/core/r{r:03d}/ref/b000.npz'): missing.append(f'r{r:03d}/ref/b000')
    for s in ('S1','S3','S1g'):
        for b in range(1, B+1):
            if not os.path.exists(f'out/SIM_SIG/core/r{r:03d}/{s}/b{b:03d}.npz'): missing.append(f'r{r:03d}/{s}/b{b:03d}')
for f in sorted(glob.glob('out/SIM_SIG/core/r*/*/b*.npz')):
    z=np.load(f,allow_pickle=False); files+=1
    r=int(f.split('/')[3][1:]); plat[r].add(str(z['machine'])); cfg.add(str(z['config_sha256']))
    for m in [str(x) for x in z['models']]:
        st[f"{m}|{z['status_'+m]}"]+=1
        p=z['pred_'+m]
        if not np.all(np.isfinite(p)): nonf+=1
top=sorted(f for f in glob.glob('out/SIM_SIG/core/r*/*/b*.npz') if int(f[-7:-4])>B)
out={"files":files,"reps":len(plat),"missing":missing,"topup_files":top,"status":dict(st),"nonfinite":nonf,
     "config_sha256":sorted(cfg),"mixed_platform_reps":{r:sorted(v) for r,v in plat.items() if len(v)>1},
     "platform_by_rep":{p:sorted(r for r,v in plat.items() if p in v) for p in set().union(*plat.values())}}
json.dump(out,open('out/SIM_SIG/core_integrity_R50.json','w'),indent=1)
print(json.dumps({k:v for k,v in out.items() if k!='platform_by_rep'}))
print({p:len(v) for p,v in out['platform_by_rep'].items()})
