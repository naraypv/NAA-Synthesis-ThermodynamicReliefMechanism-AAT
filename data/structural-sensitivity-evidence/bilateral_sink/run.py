# Author: Narayanan Puthillathu
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
execution,out=map(Path,sys.argv[1:3])
sys.path.insert(0,str(execution))
from runner import RunConfig,run_group,load_model,json_safe
from extensions.designs import compartment_designs
from extensions.run_extensions import extension_checks

def make_variant(bilateral):
    original=(execution/'extensions/models/conserved_compartments_v1.ant').read_text()
    model=original.replace('    B_aKG_c := J_GOT1 - J_aKG_return;', '    B_aKG_c := J_GOT1 - J_aKG_return - J_aKG_c_sink;')
    model=model.replace('5*J_aKG_removal +', '5*(J_aKG_removal + J_aKG_c_sink) +')
    additions='    g_aKG_c_sink = 0;\n    J_aKG_c_sink: aKG_c -> ; g_aKG_c_sink * aKG_c;\n'
    if bilateral:
        carrier=(execution/'models/kinetics/NAA_effective_bilateral.ant').read_text()
        block=carrier[carrier.index('    agc_Vmax ='):carrier.rindex('end')]
        block='\n'.join(l for l in block.splitlines() if not l.lstrip().startswith(('H_m :=','H_c :=')))
        additions+='    temperature_K = 310.15;\n'+block+'\n'
        model=model.replace('J_export: Asp -> Asp_c; g_Asp * Asp;', 'J_export: Asp + Glu_c -> Asp_c + Glu; agc_rate;')
    end=model.rindex('end')
    path=out/('bilateral_sink.ant' if bilateral else 'first_order_sink.ant')
    path.write_text(model[:end]+additions+model[end:])
    return path

def execute(case):
    cfg=RunConfig()
    obs=case['observables']
    base=run_group(out/'first_order_sink.ant',{'off':case['branches']['off']},initial=case['initial'],concentration_floors=case['floors'],observables=obs,config=cfg,case_id=case['id']+'_calibration')
    assert base['accepted']
    off=base['branches']['off']
    rr,_=load_model(out/'bilateral_sink.ant',case['branches']['off'],initial=off['concentrations'],config=cfg,slot='agc_calibration')
    unit=float(rr['J_export'])
    assert unit>0
    vmax=off['fluxes']['J_export']/unit
    results=[]
    for bilateral in (False,True):
        model=out/('bilateral_sink.ant' if bilateral else 'first_order_sink.ant')
        for sink in (0.,.05,.5):
            branches={name:{**p,'g_aKG_c_sink':sink,**({'agc_Vmax':vmax} if bilateral else {})} for name,p in case['branches'].items()}
            tag=f"{case['id']}_{bilateral}_{sink}"
            result=run_group(model,branches,initial=case['initial'],concentration_floors=case['floors'],observables=obs+(['agc_Q_over_Keq'] if bilateral else []),config=cfg,case_id=tag,ledger=out/'attempts.jsonl')
            for branch in result['branches'].values():
                branch['extension_checks']=extension_checks(branch)
            results.append({'design':case,'bilateral':bilateral,'sink':sink,'matched_agc_vmax':vmax,**result})
    return results

if __name__=='__main__':
    make_variant(False)
    make_variant(True)
    with ProcessPoolExecutor(max_workers=8) as pool,(out/'cases.jsonl').open('w') as f:
        for i,results in enumerate(pool.map(execute,compartment_designs()),1):
            for row in results:f.write(json.dumps(json_safe(row),allow_nan=False)+'\n')
            if i%8==0:print(i,flush=True)
