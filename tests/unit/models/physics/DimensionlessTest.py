import numpy as np
import openpnm as op
from numpy.testing import assert_allclose


class DimensionlessTest:
    def setup_method(self):
        self.net = op.network.Cubic(shape=[3, 1, 1])
        self.phase = op.phase.Phase(network=self.net)
        # Circular diameters 1, 2, 4 at pores and 3, 5 at throats.
        self.net["pore.area"] = np.pi / 4 * np.array([1, 4, 16])
        self.net["throat.cross_sectional_area"] = np.pi / 4 * np.array([9, 25])
        self.phase["pore.pressure"] = [5., 3., 4.]
        self.phase["throat.hydraulic_conductance"] = [1., 4.]
        self.phase["pore.diffusivity"] = [1., 2., 3.]
        self.phase["throat.diffusivity"] = [4., 5.]
        self.phase["pore.viscosity"] = [1., 2., 3.]
        self.phase["throat.viscosity"] = [4., 5.]
        self.phase["pore.density"] = [2., 6., 15.]
        self.phase["throat.density"] = [4., 10.]

    def test_peclet_with_multiple_flows_at_one_pore(self):
        model = op.models.physics.dimensionless.peclet
        self.phase.add_model(propname="throat.peclet", model=model)
        expected = np.array([[8, 8 / (3 * 4), 8 / (2 * 2)],
                             [16 / (2 * 2), 16 / (5 * 5), 16 / (4 * 3)]]) / np.pi
        assert_allclose(self.phase["throat.peclet"], expected)
        self.phase["pore.pressure"] *= -1
        assert_allclose(model(self.phase), expected)

    def test_reynolds_distinguishes_material_and_flow(self):
        model = op.models.physics.dimensionless.reynolds
        expected = np.array([[16, 8 / 3, 12], [24, 32 / 5, 20]]) / np.pi
        assert_allclose(model(self.phase), expected)
        self.phase["pore.pressure"] = 1.
        assert_allclose(model(self.phase), np.zeros((2, 3)))

    def test_taylor_aris_custom_fields_and_both_size_factor_layouts(self):
        model = op.models.physics.diffusive_conductance.taylor_aris_diffusion
        self.net["pore.section"] = self.net.pop("pore.area")
        self.net["throat.section"] = self.net.pop("throat.cross_sectional_area")
        self.phase["pore.tracer_D"] = self.phase.pop("pore.diffusivity")
        self.phase["throat.tracer_D"] = self.phase.pop("throat.diffusivity")
        self.phase["pore.P"] = self.phase.pop("pore.pressure")
        self.phase["throat.G"] = self.phase.pop("throat.hydraulic_conductance")
        kwargs = dict(pore_area="pore.section", throat_area="throat.section",
                      pore_diffusivity="pore.tracer_D", throat_diffusivity="throat.tracer_D",
                      pore_pressure="pore.P", throat_hydraulic_conductance="throat.G",
                      size_factors="throat.F")
        # Independent circular-tube form: D_eff = D + Q^2 / (48 * pi * A * D).
        area = np.array([[1., 9., 4.], [4., 25., 16.]]) * (np.pi / 4)
        diffusivity = np.array([[1., 4., 2.], [2., 5., 3.]])
        flow_squared = np.array([[4.], [16.]])
        effective = diffusivity + flow_squared / (48 * np.pi * area * diffusivity)
        factors = np.array([[2., 3., 1.], [1., 1., 5.]])
        self.net["throat.F"] = factors
        assert_allclose(model(self.phase, **kwargs), 1 / np.sum(1 / (effective * factors), axis=1))
        self.net["throat.F"] = factors[:, 1]
        assert_allclose(model(self.phase, **kwargs), effective[:, 1] * factors[:, 1])

    def test_single_throat(self):
        net = op.network.Cubic(shape=[2, 1, 1])
        net["pore.area"] = net["throat.cross_sectional_area"] = np.pi
        phase = op.phase.Phase(network=net)
        phase["pore.pressure"] = [3., 2.]
        phase["throat.hydraulic_conductance"] = 1.
        phase["pore.diffusivity"] = 1.
        assert_allclose(op.models.physics.dimensionless.peclet(phase), [[2/np.pi] * 3])
