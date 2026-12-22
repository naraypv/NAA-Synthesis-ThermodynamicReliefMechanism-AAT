# Author: Narayanan Puthillathu
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip,json,statistics,sys
execution,out=map(Path,sys.argv[1:3])
sys.path.insert(0,str(execution/'core'))
from run_core import execute
from design import frozen_inputs,item

def main():
    draws=list(frozen_inputs())
    assert len(draws)==5000
    indices=range(len(draws))
    formulations=(('effective','first_order'),('pingpong','first_order'),('pingpong','bilateral'))
    levels={'original':None,'23_per_hour':23/60,'27_per_hour':27/60}
    tasks=[]
    for i in indices:
        for law,transport in formulations:
            for label,capacity in levels.items():
                params=dict(draws[i])
                if capacity is not None:
                    params['Vmax_ASPNAT']=capacity
                case=item(f'{label}_{law}_{transport}_{i}','capacity_transfer_paired_subset',params,law,transport,matching='at_case',sample=i,capacity_case=label)
                tasks.append((case,str(out/'runner.jsonl')))
    with ProcessPoolExecutor(max_workers=12) as pool, gzip.open(out/'results.jsonl.gz','wt') as stream:
        rows=[]
        for j,row in enumerate(pool.map(execute,tasks,chunksize=8),1):
            rows.append(row)
            stream.write(json.dumps(row,allow_nan=False)+'\n')
            if j%1000==0:print(j,flush=True)
    summary={}
    for law,transport in formulations:
        groups={}
        for label in levels:
            group=[r for r in rows if (r['law'],r['transport'],r['meta']['capacity_case'])==(law,transport,label)]
            values=[r['metrics']['relief_pct'] for r in group if r['accepted'] and r['metrics']['relative_comparison_reportable']]
            groups[label]={'count':len(group),'accepted':sum(r['accepted'] for r in group),'reportable':len(values),'median_percent':statistics.median(values),'min_percent':min(values),'max_percent':max(values)}
        summary[f'{law}/{transport}']=groups
    assert len(rows)==45000
    (out/'summary.json').write_text(json.dumps({'sample_count':len(indices),'formulations':summary},indent=2)+'\n')
if __name__=='__main__':
    main()
