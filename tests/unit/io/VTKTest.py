import os
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

import openpnm as op


class VTKTest:

    def setup_class(self):
        ws = op.Workspace()
        ws.settings['local_data'] = True
        self.net = op.network.Cubic(shape=[2, 2, 2])
        self.net['pore.boo'] = 1
        self.net['throat.boo'] = 1

        self.phase_1 = op.phase.Phase(network=self.net)
        self.phase_1['pore.bar'] = 2
        self.phase_1['throat.bar'] = 2
        self.phase_2 = op.phase.Phase(network=self.net)
        self.phase_2['pore.bar'] = 2
        self.phase_2['throat.bar'] = 2

        self.net['pore.object'] = np.ones(self.net.Np, dtype=object)

    def teardown_class(self):
        ws = op.Workspace()
        ws.clear()

    def test_save_network(self, tmpdir):
        fname = Path(tmpdir, 'test_save_vtk_1.vtp')
        op.io.project_to_vtk(self.net.project, filename=fname)
        assert fname.is_file()
        os.remove(fname)

    def test_components_and_association(self, tmp_path):
        # A 2x2 square has four pores and four throats; length alone is ambiguous.
        pn = op.network.Cubic(shape=[2, 2, 1])
        assert pn.Np == pn.Nt == 4
        phase = op.phase.Phase(network=pn)
        pn['throat.size_factors'] = np.arange(12).reshape(4, 3)
        phase['pore.velocities'] = np.arange(8).reshape(4, 2)
        phase['throat.weights'] = np.arange(4)
        pn['pore.single'] = np.arange(4)
        fname = tmp_path / 'components.vtp'
        op.io.project_to_vtk(pn.project, filename=fname)
        piece = ET.parse(fname).find('PolyData/Piece')
        fields = [
            ('CellData', 'network', 'throat.size_factors', pn),
            ('PointData', 'phase', 'pore.velocities', phase),
            ('CellData', 'phase', 'throat.weights', phase),
            ('PointData', 'network', 'pore.single', pn),
        ]
        for association, owner, name, obj in fields:
            vtk_name = f'{owner} | properties | ' + name.replace('.', ' | ')
            elem = piece.find(f'{association}/DataArray[@Name="{vtk_name}"]')
            assert elem is not None
            values = obj[name].reshape(4, -1)
            assert int(elem.get('NumberOfComponents')) == values.shape[1]
            np.testing.assert_array_equal(np.fromstring(elem.text, sep=' '),
                                          values.ravel())

    def test_save_single_phase_simulation(self, tmpdir):
        fname = Path(tmpdir, 'test_save_vtk_1.vtp')
        pn = op.network.Cubic(shape=[2, 2, 2])
        phase = op.phase.Phase(network=pn)
        phase['throat.diffusive_conductance'] = 1.0
        fd = op.algorithms.FickianDiffusion(network=pn, phase=phase)
        fd.set_value_BC(pores=pn.pores('left'), values=1)
        fd.set_value_BC(pores=pn.pores('right'), values=0)
        fd.run()
        op.io.project_to_vtk(pn.project, filename=fname)
        assert fname.is_file()
        os.remove(fname)

    def test_save_multiphase_simulation(self, tmpdir):
        fname = Path(tmpdir, 'test_save_vtk_1.vtp')
        pn = op.network.Cubic(shape=[2, 2, 2])
        phase = op.phase.Phase(network=pn)
        phase['throat.diffusive_conductance'] = 1.0
        phase['throat.entry_pressure'] = np.random.rand(pn.Nt)
        fd = op.algorithms.FickianDiffusion(network=pn, phase=phase)
        fd.set_value_BC(pores=pn.pores('left'), values=1)
        fd.set_value_BC(pores=pn.pores('right'), values=0)
        fd.run()
        drn = op.algorithms.Drainage(network=pn, phase=phase)
        drn.set_inlet_BC(pores=pn.pores('left'))
        drn.run()
        op.io.project_to_vtk(pn.project, filename=fname)
        assert fname.is_file()
        os.remove(fname)


if __name__ == '__main__':
    import py

    # All the tests in this file can be run with 'playing' this file
    t = VTKTest()
    self = t  # For interacting with the tests at the command line
    t.setup_class()
    for item in t.__dir__():
        if item.startswith('test'):
            print(f"Running test: {item}")
            try:
                t.__getattribute__(item)()
            except TypeError:
                t.__getattribute__(item)(tmpdir=py.path.local())
