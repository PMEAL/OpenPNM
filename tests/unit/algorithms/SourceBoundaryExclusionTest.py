import numpy as np
import openpnm as op
import pytest
from numpy.testing import assert_array_equal


@pytest.fixture(params=["TransientFickianDiffusion", "TransientAdvectionDiffusion"])
def transport(request):
    net = op.network.Cubic(shape=[4, 1, 1])
    phase = op.phase.Phase(network=net)
    phase["pore.pressure"] = [3.0, 2.0, 1.0, 0.0]
    phase["throat.hydraulic_conductance"] = 1.0
    yield getattr(op.algorithms, request.param)(network=net, phase=phase)
    op.Workspace().close_project(net.project)


def set_boundary(alg, kind, pores, mode="add"):
    if kind == "value":
        alg.set_value_BC(pores=pores, values=2.0, mode=mode)
    elif kind == "rate":
        alg.set_rate_BC(pores=pores, rates=0.0, mode=mode)
    else:
        alg.set_outflow_BC(pores=pores, mode=mode)


class SourceBoundaryExclusionTest:
    @pytest.mark.parametrize("kind", ["value", "rate", "outflow"])
    @pytest.mark.parametrize("boundary_first", [False, True])
    def test_conflict_in_both_orders(self, transport, kind, boundary_first):
        if kind == "outflow" and "pore.bc.outflow" not in transport:
            pytest.skip("Fickian diffusion has no outflow boundary")
        transport.set_source(pores=[0], propname="pore.reaction")
        pores = [2, 3]
        if boundary_first:
            set_boundary(transport, kind, [3])
            with pytest.raises(Exception, match="BCs present"):
                transport.set_source(pores=pores, propname="pore.reaction")
            assert_array_equal(transport["pore.source.reaction"], [True, False, False, False])
        else:
            transport.set_source(pores=[3], propname="pore.reaction")
            with pytest.raises(Exception, match="Source term already present"):
                set_boundary(transport, kind, pores)
            assert np.isnan(transport[f"pore.bc.{kind}"]).all()

    def test_clear_boundaries_with_unrelated_active_source(self, transport):
        transport.set_source(pores=[1], propname="pore.reaction")
        transport.set_rate_BC(pores=[0], rates=0.0)
        transport.set_value_BC(pores=[2], values=1.0)
        transport.clear_BCs()
        for kind in transport["pore.bc"]:
            assert np.isnan(transport[f"pore.bc.{kind}"]).all()
        assert transport["pore.source.reaction"][1]

    def test_removing_source_from_boundary_pore_is_a_no_op(self, transport):
        transport.set_source(pores=[1], propname="pore.reaction")
        transport.set_value_BC(pores=[0], values=0.0)
        transport.set_source(pores=[0], propname="pore.reaction", mode="remove")
        assert_array_equal(transport["pore.source.reaction"], [False, True, False, False])
        transport.set_source(pores=[0], propname="pore.reaction", mode="clear")
        assert not transport["pore.source.reaction"].any()
        assert transport["pore.bc.value"][0] == 0.0

    def test_boolean_boundary_presence(self, transport):
        transport["pore.bc.custom"] = False
        transport.set_BC(pores=[0], bctype="custom", bcvalues=True)
        transport.set_source(pores=[1], propname="pore.reaction")
        with pytest.raises(Exception, match="BCs present"):
            transport.set_source(pores=[0], propname="pore.reaction")

    def test_boundary_switches_on_disjoint_pore(self, transport):
        transport.set_source(pores=[1], propname="pore.reaction")
        transport.set_rate_BC(pores=[0], rates=2.0)
        transport.set_rate_BC(pores=[0], rates=1.0, mode=["remove", "add"])
        assert np.isnan(transport["pore.bc.value"][0])
        assert transport["pore.bc.rate"][0] == 1.0
        assert transport["pore.source.reaction"][1]
