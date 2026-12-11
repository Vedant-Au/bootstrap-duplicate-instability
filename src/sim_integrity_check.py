"""Session 27 (3 Nov 2026): execution integrity of out/SIM/core (not a performance measure).
Run from the project root: python3 src/sim_integrity_check.py -> out/SIM/core_integrity_R100.json
Counts files and status per model, non-finite predictions, config hashes, and the platform(s) per repetition."""
import numpy as np, glob, json, collections
st=collections.Counter(); nonf=0; files=0; plat=collections.defaultdict(set); cfg=set(); dup=0
for f in sorted(glob.glob('out/SIM/core/r*/*/b*.npz')):
    z=np.load(f,allow_pickle=False); files+=1
    r=int(f.split('/')[3][1:]); plat[r].add(str(z['machine'])); cfg.add(str(z['config_sha256']))
    for m in [str(x) for x in z['models']]:
        st[f"{m}|{z['status_'+m]}"]+=1
        p=z['pred_'+m]
        if not np.all(np.isfinite(p)): nonf+=1
out={"files":files,"status":dict(st),"nonfinite":nonf,"config_sha256":sorted(cfg),
     "mixed_platform_reps":{r:sorted(v) for r,v in plat.items() if len(v)>1},
     "platform_by_rep":{p:sorted(r for r,v in plat.items() if p in v) for p in set().union(*plat.values())}}
json.dump(out,open('out/SIM/core_integrity_R100.json','w'),indent=1)
print(json.dumps({k:v for k,v in out.items() if k!='platform_by_rep'}))
print({p:len(v) for p,v in out['platform_by_rep'].items()})
