from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'outputs/ultrasonic_phase3'))
from frame_power import frame_power


def test_stationary_gate_not_max_resistance():
    a = np.array([[1.], [1.]])/np.sqrt(2)
    w = np.array([[2*1.478022-1.610291], [1.610291]])
    out = frame_power(a, a, [-1, 1], w, [2.], .005, .00016, .05)
    assert out['upper_W'] == pytest.approx(1.478022)
    assert out['remainder_bound_W'] == 0
    assert w.max()*np.sum(abs(a)**2) == pytest.approx(1.610291)


@pytest.mark.parametrize('duration', [.05, .0163])
def test_transition_independent_fft(duration):
    ell = np.array([-2, 0, 1]); cycle = .005; tau = .00077; start = .0031
    steady = np.array([[.5+.4j, -.2], [.1, .3j], [-.2j, .4]])
    old = .6j*steady[::-1]; resistance = np.array([[.7,.3],[.8,.5],[.6,.45]]); cap = np.array([1.2,1.])
    out = frame_power(old, steady, ell, resistance, cap, cycle, tau, duration, start)
    t = (np.arange(65536)+.5)*duration/65536; omega = 2*np.pi*ell/cycle
    delta = (np.exp(-1j*omega*start)[:,None]*(old-steady)).sum(0)
    signal = np.exp(-1j*(t[:,None]+start)*omega)@steady+np.exp(-t[:,None]/tau)*delta
    spectrum = np.fft.ifft(signal, axis=0); bins = np.broadcast_to(cap, spectrum.shape).copy()
    if out['method']=='orthogonal-lines':
        bins[np.rint(ell*duration/cycle).astype(int)] = resistance
    estimate = float((bins*abs(spectrum)**2).sum())
    assert out['upper_W'] >= estimate-3e-7
    if out['method']=='orthogonal-lines':
        assert out['upper_W'] == pytest.approx(estimate, abs=3e-7)
        assert out['remainder_bound_W'] > 0


def test_invalid_weights_rejected():
    a = np.ones((1,1))
    for w in [np.nan, -1., 3.]:
        with pytest.raises(ValueError): frame_power(a,a,[0],[[w]],[2.],.005,.001,.05)
