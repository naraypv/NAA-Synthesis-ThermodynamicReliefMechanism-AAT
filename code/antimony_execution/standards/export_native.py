# Author: Narayanan Puthillathu
"""Export SBML only from real Antimony and verify its native reload.

This is a serialization check. It is not an independent biological model.
"""
from pathlib import Path
import argparse
import json
import sys
import hashlib
import xml.etree.ElementTree as ET
import numpy as np
import tellurium as te
import libsbml

EXECUTION = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXECUTION))
from runner import load_model, configure, RunConfig, versions, write_json, sha256

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--source-gate", type=Path, required=True)
    args=p.parse_args()
    gate=json.loads(args.source_gate.read_text())
    if gate.get("passed") is not True:
        raise RuntimeError("Native source qualification must pass before serialization checking")
    canonical=EXECUTION/"models/original/NAA_ReliefValve_runnable.ant"
    if sha256(canonical.read_bytes()) != gate["runnable_sha256"]:
        raise RuntimeError("Qualified canonical model source changed")
    paths=[canonical]
    paths+=sorted((EXECUTION/"models/kinetics").glob("*.ant"))
    paths+=sorted((EXECUTION/"extensions/models").glob("*.ant"))
    paths+=sorted((EXECUTION/"physiology/models").glob("*.ant"))
    if len(paths)!=13:
        raise RuntimeError(f"Expected13 native scientific variants, found{len(paths)}")
    args.out.mkdir(parents=True,exist_ok=False)
    modeldir=args.out/"models"
    modeldir.mkdir()
    rows=[]
    config=RunConfig()
    reference=gate["literal_replay_branches"]["off"]["fluxes"]["J_AAT"]
    for path in paths:
        parameters={"J_AAT_off_ref":reference} if path.name=="finite_oaa_v1.ant" else {}
        a,meta=load_model(path,parameters,config=config,slot="serialization_source_"+path.stem)
        sbml=a.getSBML()
        dest=modeldir/(path.stem+".xml")
        dest.write_text(sbml)
        doc=libsbml.readSBMLFromString(sbml)
        parse_errors=doc.getNumErrors()
        doc.checkConsistency()
        errors=[]
        for i in range(doc.getNumErrors()):
            e=doc.getError(i)
            errors.append({"id":e.getErrorId(),"severity":e.getSeverityAsString(),
                "category":e.getCategoryAsString(),"message":e.getMessage()})
        fatal=[e for e in errors if e["severity"].lower() in ("error","fatal")]
        model=doc.getModel()
        species=[{"id":s.getId(),"compartment":s.getCompartment(),
                  "hasOnlySubstanceUnits":s.getHasOnlySubstanceUnits(),
                  "boundaryCondition":s.getBoundaryCondition(),
                  "substanceUnits":s.getSubstanceUnits()} for s in model.getListOfSpecies()]
        if any(s["hasOnlySubstanceUnits"] for s in species):
            raise RuntimeError("Unexpected amount-valued species symbol in concentration-based source")
        b=te.loads(sbml)
        for key,val in parameters.items():
            b[key]=val
        configure(b,meta,config)
        a.simulate(0.,20.,2)
        b.simulate(0.,20.,2)
        concentration_error=float(np.max(np.abs(a.getFloatingSpeciesConcentrations()-b.getFloatingSpeciesConcentrations())))
        amount_error=float(np.max(np.abs(a.getFloatingSpeciesAmounts()-b.getFloatingSpeciesAmounts())))
        rate_error=float(np.max(np.abs(a.getReactionRates()-b.getReactionRates())))
        passed=bool(not fatal and concentration_error<=1e-10 and amount_error<=1e-9 and rate_error<=1e-9
                    and abs(float(a.getValue("time"))-20.)<1e-10 and abs(float(b.getValue("time"))-20.)<1e-10)
        row={"model":str(path.relative_to(EXECUTION)),
             "antimony_sha256":sha256(path.read_bytes()),
             "sbml_file":"models/"+dest.name,
             "sbml_sha256":sha256(dest.read_bytes()),
             "native_compiled_sbml_sha256":meta["compiled_sbml_sha256"],
             "parameters_for_check":parameters,
             "parse_message_count":parse_errors,
             "consistency_messages":errors,
             "semantic_error_count":len(fatal),
             "warning_count":sum(e["severity"].lower()=="warning" for e in errors),
             "species_semantics":species,
             "declared_model_units":{"time":model.getTimeUnits(),"substance":model.getSubstanceUnits(),
                 "volume":model.getVolumeUnits(),"extent":model.getExtentUnits()},
             "unit_interpretation":"Numerical concentrations use mM and time uses min. Volume numbers use microlitres per reference-protein normalization. Original source does not fully encode SBML unit definitions. Dimensional interpretation is documented separately and is not inferred from parse success.",
             "concentration_difference_mM":concentration_error,
             "amount_difference":amount_error,
             "reaction_rate_difference":rate_error,
             "native_end_times_min":[float(a.getValue("time")),float(b.getValue("time"))],
             "passed":passed}
        rows.append(row)
        print(json.dumps({k:row[k] for k in ("model","semantic_error_count","warning_count","concentration_difference_mM","passed")}),flush=True)
    summary={"passed":all(r["passed"] for r in rows),"models_checked":len(rows),
        "versions":{**versions(),"python_libsbml":libsbml.getLibSBMLDottedVersion()},
        "method":"Antimony loaded by Tellurium, exported native SBML, reloaded by Tellurium, native CVODE time-course comparison",
        "scope":"Serialization and model semantics. This does not establish an independent biological validation or complete machine-encoded dimensional analysis.",
        "source_gate_sha256":sha256(args.source_gate.read_bytes()),
        "runner_sha256":sha256((EXECUTION/"runner.py").read_bytes()),
        "model_results":rows}
    write_json(args.out/"summary.json",summary)
    write_json(args.out/"manifest.json",{str(f.relative_to(args.out)):sha256(f.read_bytes()) for f in args.out.rglob("*") if f.is_file()})
    print(json.dumps({"passed":summary["passed"],"models_checked":len(rows)}),flush=True)
    if not summary["passed"]:
        raise SystemExit(1)

if __name__=="__main__":
    main()

