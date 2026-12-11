import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
import pytest

import openpnm as op


@pytest.fixture(autouse=True)
def clean_workspace():
    yield
    op.Workspace().clear()


def _diffusion(shape):
    pn = op.network.Cubic(shape)
    phase = op.phase.Phase(network=pn)
    pn['pore.volume'] = 1.0
    alg = op.algorithms.TransientFickianDiffusion(network=pn, phase=phase)
    return pn, phase, alg


@pytest.mark.parametrize('fixed', [[], [0], [0, 2, 6], list(range(8))])
@pytest.mark.parametrize('directed', [False, True])
def test_boundary_assembly_matches_dense_elimination(fixed, directed):
    pn, phase, alg = _diffusion([4, 2, 1])
    weights = 1 + np.arange(pn.Nt)
    reverse_weights = weights + 7 if directed else weights
    phase['throat.diffusive_conductance'] = (
        np.column_stack((weights, reverse_weights)) if directed else weights
    )
    bc = 0.25 + np.arange(len(fixed)) * 0.5
    if fixed:
        alg.set_value_BC(fixed, values=bc)
    free = [i for i in range(pn.Np) if i not in fixed]
    rate = np.zeros(pn.Np)
    if free:
        rate[free[0]] = -0.5
        alg.set_rate_BC([free[0]], rates=-0.5)

    # Build from throat records, not the sparse assembly or boundary methods.
    reference = np.zeros((pn.Np, pn.Np))
    for (i, j), a, b in zip(pn.conns, weights, reverse_weights):
        reference[i, j] -= a
        reference[j, i] -= b
        reference[j, j] += a
        reference[i, i] += b
    d = np.trace(reference) / pn.Np
    rate[free] -= reference[np.ix_(free, fixed)].dot(bc)
    rate[fixed] = d * bc
    reference[fixed, :] = 0.0
    reference[:, fixed] = 0.0
    reference[fixed, fixed] = d

    alg._update_A_and_b()
    assert_array_equal(alg.A.toarray(), reference)
    assert_array_equal(alg.b, rate)


@pytest.mark.parametrize('dynamic', [False, True])
def test_fixed_boundary_with_state_dependent_conductance(dynamic):
    pn, phase, alg = _diffusion([2, 1, 1])
    k = 2.0
    if dynamic:
        def conductance(phase, quantity='pore.concentration'):
            return k * phase[quantity][pn.conns[:, 1]]

        phase.add_model(propname='throat.diffusive_conductance',
                        model=conductance, regen_mode='deferred')
    phase['throat.diffusive_conductance'] = k
    alg.set_value_BC([0], values=0.0)
    times = np.linspace(0.0, 2.0, 31)
    integrator = op.integrators.ScipyRK45(rtol=1e-10, atol=1e-12)
    alg.run(x0=[0.0, 1.0], tspan=(0.0, 2.0), saveat=times, integrator=integrator)
    actual = np.asarray(alg.soln['pore.concentration'])
    expected = 1 / (1 + k*times) if dynamic else np.exp(-k*times)
    assert_array_equal(actual[0], 0.0)
    assert_allclose(actual[1], expected, rtol=4e-10, atol=1e-12)
