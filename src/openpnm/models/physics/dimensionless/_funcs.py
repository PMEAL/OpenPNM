import numpy as np
from openpnm.models import _doctxt

__all__ = ["peclet", "reynolds"]


def _segments(conns, pore, throat):
    return np.column_stack((pore[conns[:, 0]], throat, pore[conns[:, 1]]))


def _speed_times_diameter(phase, pore_area, throat_area, pore_pressure,
                          throat_hydraulic_conductance):
    network = phase.network
    conns = network["throat.conns"]
    area = _segments(conns, network[pore_area], network[throat_area])
    p = phase[pore_pressure]
    flow = phase[throat_hydraulic_conductance] * (p[conns[:, 0]] - p[conns[:, 1]])
    # Circular or equivalent-area diameter: |Q| d/A = 2 |Q| / sqrt(pi A).
    return (2 / np.sqrt(np.pi)) * (np.abs(flow[:, None]) / np.sqrt(area))


@_doctxt
def peclet(phase, pore_area="pore.area", throat_area="throat.cross_sectional_area",
           pore_diffusivity="pore.diffusivity", throat_diffusivity="throat.diffusivity",
           pore_pressure="pore.pressure",
           throat_hydraulic_conductance="throat.hydraulic_conductance"):
    r"""Calculate the diameter-based Péclet numbers of the three conduit segments.

    Parameters
    ----------
    %(phase)s
    pore_area, throat_area : str
        Cross-sectional areas of pore and throat segments.
    pore_diffusivity, throat_diffusivity : str
        Molecular diffusivity in each segment.
    pore_pressure, throat_hydraulic_conductance : str
        Pressure and hydraulic conductance used to compute the conduit flow rate.

    Returns
    -------
    ndarray
        Array of shape (Nt, 3): pore at the first connection, throat, pore
        at the second connection. Each value is the speed times the equivalent
        circular diameter divided by the local diffusivity. Values are nonnegative.

    Notes
    -----
    These are segment quantities, not a single number per pore: the same pore
    generally carries different flow rates in different incident conduits.
    For segment area :math:`A`, diffusivity :math:`D`, and conduit flow
    rate :math:`Q`, the returned number is
    :math:`2|Q|/(D\sqrt{\pi A})`. It differs from the signed, axial flux
    ratio used in advection discretizations.
    """
    ud = _speed_times_diameter(phase, pore_area, throat_area, pore_pressure,
                               throat_hydraulic_conductance)
    diffusivity = _segments(phase.network["throat.conns"],
                            phase[pore_diffusivity], phase[throat_diffusivity])
    return ud / diffusivity


@_doctxt
def reynolds(phase, pore_area="pore.area", throat_area="throat.cross_sectional_area",
             pore_density="pore.density", throat_density="throat.density",
             pore_viscosity="pore.viscosity", throat_viscosity="throat.viscosity",
             pore_pressure="pore.pressure",
             throat_hydraulic_conductance="throat.hydraulic_conductance"):
    r"""Calculate the diameter-based Reynolds numbers of the three conduit segments.

    Parameters
    ----------
    %(phase)s
    pore_area, throat_area : str
        Cross-sectional areas of pore and throat segments.
    pore_density, throat_density : str
        Local mass densities.
    pore_viscosity, throat_viscosity : str
        Local dynamic viscosities.
    pore_pressure, throat_hydraulic_conductance : str
        Pressure and hydraulic conductance used to compute the conduit flow rate.

    Returns
    -------
    ndarray
        Array of shape (Nt, 3), ordered as for `peclet`. Each element is the
        speed times the equivalent circular diameter divided by the kinematic
        viscosity (dynamic viscosity divided by density).
    """
    ud = _speed_times_diameter(phase, pore_area, throat_area, pore_pressure,
                               throat_hydraulic_conductance)
    conns = phase.network["throat.conns"]
    rho = _segments(conns, phase[pore_density], phase[throat_density])
    mu = _segments(conns, phase[pore_viscosity], phase[throat_viscosity])
    return ud * rho / mu
