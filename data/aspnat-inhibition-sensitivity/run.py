# Author: Narayanan Puthillathu
import itertools,json,sys
from pathlib import Path
root,out=map(Path,sys.argv[1:3])
sys.path.insert(0,str(root))
from runner import run_pair,RunConfig,json_safe

original=root/'models/original/NAA_ReliefValve_runnable.ant'
text=original.read_text()
old='Vmax_ASPNAT * (Asp / (Km_Asp_ASPNAT + Asp)) * (AcCoA / (Km_AcCoA + AcCoA)) * (1 / (1 + NAA / IC50_NAA)) * (1 / (1 + CoASH / IC50_CoA))'
new='Vmax_ASPNAT * Asp * AcCoA / ((Km_Asp_ASPNAT + Asp) * (Km_AcCoA + AcCoA) + Km_Asp_ASPNAT * AcCoA * NAA / Ki_NAA) / (1 + CoASH / IC50_CoA)'
assert text.count(old)==1
variant=out/'substrate_dependent_inhibition.ant'
variant.write_text(text.replace(old,new).replace('end','    Ki_NAA = 0.56;\nend',1))
rows=[]
for law,capacity,clearance in itertools.product(('empirical','substrate_dependent'),(29.,23/60,27/60),(.01,.004)):
    model=original if law=='empirical' else variant
    off={'Vmax_ASPNAT':0.,'k_NAA':clearance}
    on={**off,'Vmax_ASPNAT':capacity}
    result=run_pair(model,off,on,config=RunConfig(nleq2_check=True),case_id=f'{law}_{capacity}_{clearance}',ledger=out/'attempts.jsonl')
    rows.append({'law':law,'capacity':capacity,'clearance':clearance,**result})
(out/'cases.json').write_text(json.dumps(json_safe(rows),indent=2)+'\n')
assert all(r['accepted'] for r in rows)
print(json.dumps({'native_pairs':len(rows),'accepted':sum(r['accepted'] for r in rows)}))
