# Author: Narayanan Puthillathu
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json,re,sys
execution,out=map(Path,sys.argv[1:3])
sys.path.insert(0,str(execution))
from runner import RunConfig,run_group,run_pair,json_safe
from extensions.designs import finite_oaa_designs,compartment_designs
from extensions.run_extensions import extension_checks

def create_models():
    core=(execution/'models/kinetics/NAA_pingpong_first_order.ant').read_text()
    block=core[core.index('    pp_enzyme_pool_mM ='):core.rindex('end')].replace('aat_scale * ','')
    symbols={'Glu':'Glu_c','OAA':'OAA_c','Asp':'Asp_c','aKG':'aKG_c','Vf_AAT':'Vf_GOT1'}
    cyt=re.sub(r'\b(Glu|OAA|Asp|aKG|Vf_AAT)\b',lambda m:symbols[m[0]],block).replace('pp_','pc_')
    for name in ('finite_oaa_v1','conserved_compartments_v1'):
        src=(execution/'extensions/models'/f'{name}.ant').read_text()
        src,count=re.subn(r'(J_AAT: [^;]+;)[^\n]*',r'\1 pp_rate;',src)
        assert count==1
        both=block
        if name.startswith('conserved'):
            src,count=re.subn(r'(J_GOT1: [^;]+;)[^\n]*',r'\1 pc_rate;',src)
            assert count==1
            both+=cyt
        end=src.rindex('end')
        (out/f'{name}.ant').write_text(src[:end]+both+src[end:])

def execute(task):
    case,variant=task
    model=(out if variant=='pingpong' else execution/'extensions/models')/case['model']
    observables=case['observables']
    if variant=='pingpong':
        observables=observables+['pp_Keq_loop','pp_Haldane_squared']
        if case['kind']=='conserved_compartments':
            observables+=['pc_Keq_loop','pc_Haldane_squared']
    result=run_group(model,case['branches'],initial=case['initial'],concentration_floors=case['floors'],observables=observables,config=RunConfig(),case_id=case['id']+'_'+variant,ledger=out/'attempts.jsonl')
    for branch in result['branches'].values():
        branch['extension_checks']=extension_checks(branch)
    return {'variant':variant,'design':case,**result}

def main():
    create_models()
    original=execution/'models/original/NAA_ReliefValve_runnable.ant'
    ref=run_pair(original,{'Vmax_ASPNAT':0.},{'Vmax_ASPNAT':29.},config=RunConfig(),case_id='canonical_reference')
    assert ref['accepted']
    cases=finite_oaa_designs(ref['branches']['off']['fluxes']['J_AAT'])+compartment_designs()
    with ProcessPoolExecutor(max_workers=8) as pool,(out/'cases.jsonl').open('w') as stream:
        for j,result in enumerate(pool.map(execute,[(c,v) for c in cases for v in ('effective','pingpong')],chunksize=4),1):
            stream.write(json.dumps(json_safe(result),allow_nan=False)+'\n')
            if j%64==0:print(j,flush=True)
if __name__=='__main__':
    main()
