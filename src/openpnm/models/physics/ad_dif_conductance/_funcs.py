import numpy as _np
from openpnm.models import _doctxt


__all__ = ["ad_dif"]


@_doctxt
def ad_dif(
    phase,
    pore_pressure='pore.pressure',
    throat_hydraulic_conductance='throat.hydraulic_conductance',
    throat_diffusive_conductance='throat.diffusive_conductance',
    s_scheme='powerlaw'
):
    r"""
    Calculates the advective-diffusive conductance of conduits in network.

    Parameters
    ----------
    %(phase)s
    pore_pressure : str
        %(dict_blurb)s pore pressure
    throat_hydraulic_conductance : str
        %(dict_blurb)s hydraulic conductance
    throat_diffusive_conductance : str
        %(dict_blurb)s throat diffusive conductance
    s_scheme : str
        Name of the space discretization scheme to use

    Returns
    -------
    %(return_arr)s advection-diffusion conductance values

    Notes
    -----
    This function calculates the specified property for the *entire*
    network then extracts the values for the appropriate throats at the
    end.

    This function assumes cylindrical throats with constant cross-section
    area. Corrections for different shapes and variable cross-section area
    can be imposed by passing the proper conduit_shape_factors argument
    when computing the diffusive and hydraulic conductances. With zero
    pressure-driven flow the conductance is purely diffusive; with zero
    diffusive conductance only the upwind advective contribution remains.

    shape_factor depends on the physics of the problem, i.e.
    diffusion-like processes and fluid flow need different shape factors.

    """
    network = phase.project.network
    cn = network['throat.conns']
    # Find g for half of pore 1, throat, and half of pore 2
    P = phase[pore_pressure]
    gh = phase[throat_hydraulic_conductance]
    gd = phase[throat_diffusive_conductance]
    if gd.size == network.Nt:
        gd = _np.tile(gd.reshape(network.Nt), 2)
    # Special treatment when gd is not Nt by 1 (ex. mass partitioning)
    elif gd.size == 2 * network.Nt:
        gd = gd.reshape(network.Nt * 2, order='F')
    else:
        raise Exception(f"Shape of {throat_diffusive_conductance} must either"
                        r" be (Nt,1) or (Nt,2)")

    Qij = -gh * _np.diff(P[cn], axis=1).squeeze()
    Qij = _np.append(Qij, -Qij).astype(_np.result_type(Qij, gd, 1.0), copy=False)

    upwind = _np.maximum(0, -Qij)
    if s_scheme == 'upwind':
        w = gd + upwind
    elif s_scheme == 'hybrid':
        w = _np.maximum(0, gd - _np.abs(Qij) / 2) + upwind
    elif s_scheme in ('powerlaw', 'exponential'):
        q = _np.abs(Qij)
        g = _np.abs(gd)
        pe = _np.full(q.shape, _np.inf, dtype=_np.result_type(q, g, 1.0))
        # Infinite Peclet numbers are the ordinary zero-diffusivity limit.
        # Keep the actual hydraulic flow instead of reconstructing it as Pe*g.
        with _np.errstate(over='ignore', under='ignore'):
            _np.divide(q, g, out=pe, where=g != 0)
            pe[(g == 0) & (q == 0)] = 0
            if s_scheme == 'powerlaw':
                w = gd * _np.maximum(0, 1 - 0.1 * pe)**5 + upwind
            else:
                # q/(exp(Pe)-1) is the symmetric diffusion part. Away from
                # zero use a split negative exponential so exp(-Pe) cannot
                # underflow before multiplication by a large finite flow.
                diffusion = g.astype(pe.dtype, copy=True)
                small = (pe > 0) & (pe <= 1)
                diffusion[small] *= pe[small] / _np.expm1(pe[small])
                large = pe > 1
                p = pe[large]
                decay = _np.exp(-p / 3)
                diffusion[large] = ((q[large] * decay) * decay) * decay / -_np.expm1(-p)
                # The sign identity w(q, g) = -w(-q, -g) also preserves
                # the formula's existing continuation to negative g.
                negative = gd < 0
                diffusion[negative] *= -1
                upwind[negative] = -_np.maximum(0, Qij[negative])
                w = diffusion + upwind
    else:
        raise Exception('Unrecognized discretization scheme: ' + s_scheme)
    w = w.reshape(network.Nt, 2, order='F')
    return w
