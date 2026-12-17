"""Validate saved designs; an absent stationary certificate is not a pass."""
import argparse
import json
import math
from numbers import Real
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def stationary_precheck(meta):
    """Return an explicit refusal record, or None if eligible for trajectories."""
    if meta.get('status') == 'primary_screen_rejection':
        return {'status': 'not_applicable', 'reason': 'primary screen rejected; no stationary certificate'}
    accuracy = (meta.get('config') or {}).get('accuracy')
    eq, rho = meta.get('equilibrium_error_mm'), meta.get('floquet_radius')
    vals = {'accuracy': accuracy, 'equilibrium_error_mm': eq, 'floquet_radius': rho}
    invalid = [k for k, v in vals.items() if isinstance(v, bool) or not isinstance(v, Real)
               or not math.isfinite(v) or v < 0]
    if accuracy == 0 and 'accuracy' not in invalid:
        invalid.append('accuracy')
    if invalid:
        return {'status': 'precheck_unavailable', 'invalid_or_missing_fields': invalid}
    if eq > 1000 * accuracy:
        return {'status': 'initial_position_precheck_failure', 'equilibrium_error_mm': eq}
    if rho >= 1:
        return {'status': 'periodic_instability_precheck_failure', 'floquet_radius': rho}
    if meta.get('equilibrium_converged') is not True:
        return {'status': 'precheck_unavailable', 'reason': 'no converged equilibrium'}
    k = meta.get('weakest_coupled_stiffness_N_m')
    floor = meta['config'].get('stiffness_required')
    if any(isinstance(v, bool) or not isinstance(v, Real) or not math.isfinite(v) for v in (k, floor)) or floor <= 0:
        return {'status': 'precheck_unavailable', 'reason': 'invalid coupled stiffness or floor'}
    if k < floor:
        return {'status': 'initial_stiffness_precheck_failure', 'weakest_coupled_stiffness_N_m': k}
    return None


def main():
    import numpy as np
    from experiments import load_design, write
    from validation import strict_validate
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('cases', nargs='+'); p.add_argument('--samples', type=int, default=64)
    p.add_argument('--bins', type=int, default=8); p.add_argument('--degree', type=int, default=8)
    p.add_argument('--tag', default='final'); p.add_argument('--noise', type=float, default=1e-5)
    p.add_argument('--wind', type=float, default=0.); p.add_argument('--harmonics', type=int)
    args = p.parse_args()
    for name in args.cases:
        folder = ROOT / 'results' / 'experiments' / name
        out = ROOT / 'results' / 'motion' / f'{name}_{args.tag}'
        out.mkdir(parents=True, exist_ok=True)
        try:
            meta = json.loads((folder / 'case.json').read_text(encoding='utf-8'))
            stop = stationary_precheck(meta)
            if stop is not None:
                count = None if stop['status'] in ('not_applicable', 'precheck_unavailable') else 0
                write(out / 'result.json', dict(case=name, independent_particles=count, motion_contract_pass=False, **stop))
                print(name, stop['status'], flush=True)
                continue
            changes = None if args.harmonics is None else {'harmonics': args.harmonics}
            design, _ = load_design(folder, changes)
            with np.load(folder / 'design.npz', allow_pickle=False) as z:
                q = z['equilibrium']
            result, raw = strict_validate(design, q, degree=args.degree, time_samples=args.samples,
                                          bins=args.bins, noise_m=args.noise, wind=np.array([args.wind, 0., 0.]))
            write(out / 'result.json', dict(case=name, harmonics_used=design.system.c.harmonics, **result))
            write(out / 'frames.json', raw.pop('frames', [])); np.savez_compressed(out / 'raw.npz', **raw)
            print(name, result['status'], flush=True)
        except Exception as exc:
            import traceback
            write(out / 'result.json', {'case': name, 'status': 'execution_error', 'exception': str(exc),
                                        'traceback': traceback.format_exc()})
            raise


if __name__ == '__main__':
    main()
