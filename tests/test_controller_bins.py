"""Regression for IncrementalController's affine delay-bin cache."""
from pathlib import Path
import sys
from unittest.mock import Mock

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'outputs' / 'ultrasonic_phase3'))
from validation import IncrementalController


@pytest.mark.parametrize('gain', [0.0, 0.025])
def test_cached_binned_matches_direct_transfer(gain):
    rng = np.random.default_rng(25)
    # Build only the linear-transfer cache, not the expensive force Jacobian.
    ctrl = IncrementalController.__new__(IncrementalController)
    transfer = rng.normal(size=(17, 2, 8, 3, 5))

    def direct(command):
        return (transfer * command[:, None, None, None, :]).sum(axis=-1)

    ctrl.command_base = rng.normal(size=(17, 5)) * (1 + 2j)
    ctrl.command_modes = rng.normal(size=(6, 17, 5)) * (2 - 1j)
    ctrl.z = gain * np.arange(1, 7)
    ctrl.binned_base = direct(ctrl.command_base)
    ctrl.binned_modes = np.stack([direct(mode) for mode in ctrl.command_modes])
    ctrl.surrogate = Mock()
    ctrl.surrogate.binned.side_effect = direct
    command = ctrl.command_base + sum(z * mode for z, mode in zip(ctrl.z, ctrl.command_modes))

    cached = ctrl.binned(command)
    assert cached.shape == (17, 2, 8, 3)
    np.testing.assert_allclose(cached, direct(command), atol=1e-12)
    ctrl.surrogate.binned.assert_not_called()

    changed = command + 0.1j
    fallback = ctrl.binned(changed)
    ctrl.surrogate.binned.assert_called_once_with(changed)
    assert fallback.shape == cached.shape
    np.testing.assert_allclose(fallback, direct(changed), atol=1e-12)
