import math
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'outputs/ultrasonic_phase3'))
from validate_cases import stationary_precheck


def record():
    return dict(config={'accuracy': .0001, 'stiffness_required': 2e-5}, equilibrium_error_mm=.1,
                floquet_radius=.9, equilibrium_converged=True, weakest_coupled_stiffness_N_m=2e-5)


@pytest.mark.parametrize('field', ['equilibrium_error_mm', 'floquet_radius'])
@pytest.mark.parametrize('bad', [None, math.nan, math.inf, -1., False, '0'])
def test_unavailable(field, bad):
    r = record(); r[field] = bad
    assert stationary_precheck(r)['status'] == 'precheck_unavailable'
    del r[field]
    assert stationary_precheck(r)['status'] == 'precheck_unavailable'


def test_stationary_boundaries():
    r = record()
    assert stationary_precheck(r) is None
    assert stationary_precheck(dict(r, floquet_radius=1))['status'] == 'periodic_instability_precheck_failure'
    assert stationary_precheck(dict(r, equilibrium_error_mm=.101))['status'] == 'initial_position_precheck_failure'
    assert stationary_precheck(dict(r, equilibrium_converged=False))['status'] == 'precheck_unavailable'
    assert stationary_precheck(dict(r, weakest_coupled_stiffness_N_m=0))['status'] == 'initial_stiffness_precheck_failure'
    assert stationary_precheck({'status': 'primary_screen_rejection'})['status'] == 'not_applicable'
