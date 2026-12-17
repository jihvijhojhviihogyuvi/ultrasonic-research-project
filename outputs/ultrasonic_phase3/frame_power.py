"""Isolated-piston, frame-local Fourier power certificate (not electrical power).

Use the same peak phasors and first-order filter as advance_frame. Over a held
command, the demodulated waveform equals its steady Fourier sum plus d*exp(-t/tau).
In a frame containing integer modulation cycles, project the latter onto the
steady lines. Parseval leaves a separately bounded residual outside those lines.
For piston resistance R/R0=1-2*J1(x)/x, R<=2*R0 at ALL frequencies (the disk's
normalized Fourier transform has modulus <=1). This is not an array-coupling
or infinite-history radiation model. No assumption about a truncated transient
spectrum is needed. For fractional cycles use the conservative broadband norm.
"""
import numpy as np

VERSION = 'piston-window-parseval-v1'


def piston_ceiling(config, radii):
    return config.rho * config.sound_speed * np.pi * np.asarray(radii)**2 * config.surface_velocity_reference**2


def frame_power(state, steady, ell, weights, ceiling, cycle_s, tau_s, duration_s, start_s=0.):
    """Return mean watts for a complete prescribed frame. Inputs are emitted, not command coefficients."""
    state, steady = (np.asarray(v, dtype=np.complex128) for v in (state, steady))
    w, cap, ell = (np.asarray(v, dtype=float) for v in (weights, ceiling, ell))
    if steady.ndim != 2 or state.shape != steady.shape or w.shape != steady.shape:
        raise ValueError('expected matching [sideband, source] arrays')
    if ell.shape != (steady.shape[0],) or cap.shape != (steady.shape[1],) or not steady.size:
        raise ValueError('invalid harmonic or resistance dimensions')
    if not all(np.all(np.isfinite(v)) for v in (state, steady, ell, w, cap, cycle_s, tau_s, duration_s, start_s)):
        raise ValueError('nonfinite frame-power input')
    if (min(cycle_s, tau_s, duration_s) <= 0 or np.any(w < 0) or np.any(w > cap)
            or len(np.unique(ell)) != len(ell) or np.any(ell != np.rint(ell))):
        raise ValueError('invalid time scale, harmonic index, or resistance bound')
    omega = 2*np.pi*ell/cycle_s
    phase = np.exp(-1j*omega*(start_s % cycle_s))[:, None]
    a = steady * phase
    delta = ((state-steady)*phase).sum(axis=0)
    lam = -1/tau_s + 1j*omega
    proj = np.expm1(lam*duration_s)/(lam*duration_s)
    decay_energy = -np.expm1(-2*duration_s/tau_s)*tau_s/(2*duration_s)
    steady_W = float(np.sum(w*abs(a)**2))
    cycles = duration_s/cycle_s
    if abs(cycles-round(cycles)) <= 8*np.spacing(max(1., cycles)) and round(cycles) >= 1:
        retained = float(np.sum(w*abs(a+proj[:, None]*delta)**2))
        residual = max(0., decay_energy-float(np.vdot(proj, proj).real))
        tail = float(np.sum(cap*abs(delta)**2)*residual)
        method = 'orthogonal-lines'
    else:
        # Without orthogonality a sum of per-line powers is not a bound. Use
        # the triangle inequality in RMS, including the full exponential tail.
        retained = 0.
        tail = float(np.sum(cap*(np.sum(abs(a), axis=0)+abs(delta)*np.sqrt(decay_energy))**2))
        method = 'broadband-fallback'
    upper = retained + tail
    if not np.isfinite(upper):
        raise ValueError('nonfinite frame-power result')
    return dict(steady_spectral_W=steady_W, retained_W=retained, remainder_bound_W=tail,
                upper_W=upper, method=method)
