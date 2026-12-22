# Author: Narayanan Puthillathu
from collections import defaultdict
from pathlib import Path
import gzip,json,math,statistics,sys

execution,run=map(Path,sys.argv[1:3])
frozen=json.loads((execution/'core/inputs/frozen_5000_parameters.json').read_text())
summary=json.loads((run/'summary.json').read_text())
levels={'original':None,'23_per_hour':23/60,'27_per_hour':27/60}
groups=defaultdict(dict)
off_flux=defaultdict(list)
import fileinput
parts=sorted((run/'results').glob('part-*.jsonl'))
with (fileinput.input(files=parts) if parts else gzip.open(run/'results.jsonl.gz','rt')) as stream:
    for line in stream:
        r=json.loads(line)
        model=f"{r['law']}/{r['transport']}"
        i=r['meta']['sample']
        label=r['meta']['capacity_case']
        params=dict(frozen[i])
        if levels[label] is not None:
            params['Vmax_ASPNAT']=levels[label]
        assert r['parameter_overrides']==params
        assert i not in groups[model,label]
        assert r['accepted'] and r['metrics']['relative_comparison_reportable']
        off,on=(r[k]['fluxes']['J_AAT'] for k in ('off','on'))
        observed=100*(on-off)/off
        assert math.isclose(observed,r['metrics']['relief_pct'],rel_tol=1e-13)
        groups[model,label][i]=observed
        off_flux[model,i].append(off)
assert len(groups)==9 and len(off_flux)==15000
for pair in off_flux.values():
    assert len(pair)==3 and max(pair)-min(pair)<=1e-12
for (model,label),group in groups.items():
    assert set(group)==set(range(5000))
    s=summary['formulations'][model][label]
    values=list(group.values())
    assert s['accepted']==s['reportable']==len(values)==5000
    for key,t in [('min_percent',min),('median_percent',statistics.median),('max_percent',max)]:
        assert math.isclose(s[key],t(values),rel_tol=1e-13)
print(json.dumps({'check':'full low-capacity sensitivity','vectors':5000,'native_pairs':45000,'groups':9,'matched_off_flux_sets':15000,'result':'pass'}))
