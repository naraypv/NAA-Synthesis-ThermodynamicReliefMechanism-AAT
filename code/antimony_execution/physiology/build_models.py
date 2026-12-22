# Author: Narayanan Puthillathu
"""Build explicit Antimony reservoir extensions from the preserved native core."""
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'models' / 'original' / 'NAA_ReliefValve_runnable.ant'
EXPECTED = '53e13a502fafe4bff02d6763f40b5a2ad742438ba190f9866ef7112a8e99d973'


def main():
    original = SOURCE.read_bytes()
    assert hashlib.sha256(original).hexdigest() == EXPECTED
    source = original.decode()
    old = '    J_NAA_export: NAA -> ; k_NAA * NAA;'
    assert source.count(old) == 1
    reservoir = source.replace('model NAA_ReliefValve()', 'model NAA_Reservoir()')
    reservoir = reservoir.replace(old, '    J_NAA_export: NAA -> NAA_external; mito * k_NAA * NAA;')
    additions = '''    // Explicit external NAA reservoir. Matrix volume remains the original unit volume.
    compartment external = 10;
    species NAA_external in external;
    NAA_external = 0.001;
    k_clearance = 0.0013888888888888889;
    J_NAA_clearance: NAA_external -> ; external * k_clearance * NAA_external;
    NAA_amount := mito * NAA + external * NAA_external;
    NAA_amount_derivative := J_ASPNAT - J_NAA_clearance;
    Q_over_Keq := Asp * aKG / (Glu * OAA * Keq_AAT);
    inhibition_NAA := 1 / (1 + NAA / IC50_NAA);
'''
    reservoir = reservoir.rsplit('end', 1)[0] + additions + 'end\n'
    tracking = reservoir.replace('model NAA_Reservoir()', 'model NAA_Reservoir_Tracking()')
    tracking = tracking.rsplit('end', 1)[0] + "    compartment accounting = 1;\n    species Produced in accounting, Cleared in accounting;\n    Produced = 0;\n    Cleared = 0;\n    J_production_integral: -> Produced; J_ASPNAT;\n    J_clearance_integral: -> Cleared; J_NAA_clearance;\nend\n"
    model_dir = HERE / 'models'
    model_dir.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for name, text in [('naa_reservoir_v1.ant', reservoir), ('naa_reservoir_tracking_v1.ant', tracking)]:
        path = model_dir / name
        if path.exists():
            assert path.read_text() == text, f'Refusing to replace changed source {path}'
        else:
            path.write_text(text)
        outputs[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    provenance = {
        'source': 'antimony_execution/models/original/NAA_ReliefValve_runnable.ant',
        'source_sha256': EXPECTED,
        'modifications': [
            'Rename the explicitly authored model.',
            'Replace the original NAA loss reaction with an amount-conserving transfer into external NAA.',
            'Add an external compartment, external NAA clearance and observation assignments.',
            'Keep all original matrix reaction equations, initial concentrations and kinetic parameters unchanged.',
            'Add native reaction-driven production and clearance accounting species only to the finite-horizon tracking model.'
        ],
        'interpretation': 'New native Antimony extension of the original submitted model. Not a recovered historical execution.',
        'model_sha256': outputs,
    }
    (HERE / 'model_provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(json.dumps(provenance))


if __name__ == '__main__':
    main()
