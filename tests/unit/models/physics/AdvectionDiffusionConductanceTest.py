from decimal import Decimal, localcontext

import numpy as np
import openpnm as op
import pytest
from numpy.testing import assert_allclose, assert_array_equal

SCHEMES = ('upwind', 'hybrid', 'powerlaw', 'exponential')


def _phase(flow, conductance):
    flow = np.asarray(flow, dtype=float)
    n = flow.size
    coords = np.zeros((2 * n, 3), dtype=float)
    coords[:, 0] = np.arange(2 * n)
    net = op.network.Network(coords=coords, conns=np.arange(2 * n).reshape(n, 2))
    phase = op.phase.Phase(network=net)
    phase['pore.pressure'] = np.column_stack(
        (np.maximum(flow, 0), np.maximum(-flow, 0)),
    ).ravel()
    phase['throat.hydraulic_conductance'] = 1.0
    phase['throat.diffusive_conductance'] = np.asarray(conductance, dtype=float)
    return phase


def _reference(q, d, scheme):
    # Use the signed formula in high precision, independently of the code's
    # decomposition into a symmetric diffusion part and a one-sided term.
    with localcontext() as ctx:
        ctx.prec = 100
        q, d = Decimal.from_float(float(q)), Decimal.from_float(float(d))
        zero = Decimal(0)
        if q == 0:
            return float(d)
        if d == 0:
            return float(max(zero, -q))
        if scheme == 'upwind':
            w = d + max(zero, -q)
        elif scheme == 'hybrid':
            w = max(zero, -q, d - q / 2)
        elif scheme == 'powerlaw':
            w = d * max(zero, 1 - abs(q / d) / 10)**5 + max(zero, -q)
        else:
            pe = q / d
            if abs(pe) < Decimal('1e-60'):
                # O(Pe^2) is far below binary64 resolution.
                w = d - q / 2
            elif abs(pe) > 2000:
                # The minority coefficient is below even a binary64 subnormal.
                w = max(zero, -q) if d > 0 else -max(zero, q)
            else:
                w = q / (pe.exp() - 1)
        return float(w)


class AdvectionDiffusionConductanceTest:

    @pytest.mark.parametrize('scheme', SCHEMES)
    def test_zero_diffusion_and_zero_flow(self, scheme):
        phase = _phase([2., -2., 0., 0.], [0., 0., 0., 7.])
        model = op.models.physics.ad_dif_conductance.ad_dif
        with np.errstate(over='raise', divide='raise', invalid='raise'):
            actual = model(phase, s_scheme=scheme)
            default = model(phase)
        expected = [[0., 2.], [2., 0.], [0., 0.], [7., 7.]]
        assert_array_equal(actual, expected)
        assert_array_equal(default, expected)

    @pytest.mark.parametrize('scheme', SCHEMES)
    def test_directional_coefficients_against_decimal(self, scheme):
        q = np.array([1e-15, -1e-15, 0.25, -2., 1e3, -1e3, 1e-320,
                      1e308, -1e308, 1e308, 1.6e308, 1., -0.25])
        g = np.array([
            [1., 2.], [1., 2.], [2., 3.], [3., 1.], [1e-310, 0.],
            [0., 1e-310], [1e300, 1e300], [1e308 / 750, 1e308 / 750],
            [1e308 / 1000, 1e308 / 1000], [1e308 / 1440, 1e308 / 1440],
            [1.6e308, 0.], [-2., -0.5], [-0.5, 0.25],
        ])
        phase = _phase(q, g)
        model = op.models.physics.ad_dif_conductance.ad_dif
        expected = np.array([[_reference(f, d1, scheme), _reference(-f, d2, scheme)]
                             for f, (d1, d2) in zip(q, g)])
        with np.errstate(over='raise', divide='raise', invalid='raise'):
            actual = model(phase, s_scheme=scheme)
        assert_allclose(actual, expected, rtol=5e-13, atol=np.spacing(0.))
        assert_array_equal(actual[expected == 0], 0.)
        assert np.all(actual[expected > 0] > 0)
        assert actual.shape == (q.size, 2)

    @pytest.mark.parametrize('scheme', SCHEMES)
    def test_single_column_diffusion_matches_vector(self, scheme):
        model = op.models.physics.ad_dif_conductance.ad_dif
        flow = [1., -1., 0.]
        vector = _phase(flow, [2., 1., 0.])
        column = _phase(flow, [[2.], [1.], [0.]])
        assert_array_equal(model(vector, s_scheme=scheme), model(column, s_scheme=scheme))

    def test_single_throat_shapes_and_unknown_scheme(self):
        model = op.models.physics.ad_dif_conductance.ad_dif
        for g in ([3.], [[3.]], [[3., 3.]]):
            phase = _phase([0.], g)
            out = model(phase)
            assert out.shape == (1, 2)
            assert_array_equal(out, [[3., 3.]])
        with pytest.raises(Exception, match='Unrecognized discretization scheme'):
            model(phase, s_scheme='unsupported')
        # Call the model's own shape guard, rather than Phase's setter guard.
        mapping = type('PhaseMapping', (dict,), {'project': phase.project})
        wrong_shape = mapping(phase)
        wrong_shape['throat.diffusive_conductance'] = np.ones(3)
        with pytest.raises(Exception, match='Shape of throat.diffusive_conductance'):
            model(wrong_shape)
