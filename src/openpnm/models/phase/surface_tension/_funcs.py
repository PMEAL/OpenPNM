import numpy as np

from openpnm.models.phase import _phasedocs

__all__ = [
    "water_correlation",
    "liquid_pure_bb",
    "liquid_mixture_wsd",
]


@_phasedocs
def water_correlation(
    phase,
    T='pore.temperature',
    salinity='pore.salinity'
):
    r"""
    Calculates surface tension of pure water or seawater at atmospheric
    pressure

    This model uses Eq. (28) given by Sharqawy et al. [1]. Values at
    temperature higher than the normal boiling temperature are calculated at
    the saturation pressure.

    Parameters
    ----------
    %(phase)s
    %(T)s
    %(salinity)s

    Returns
    -------
    value : ndarray
        A numpy ndarray containing surface tension of seawater in [N/m]

    Notes
    -----
    T must be in K, and S in g of salt per kg of phase, or ppt (parts per
    thousand). The correlation is valid for 273 < T < 313 K and
    0 < S < 40 g/kg within 0.2 percent accuracy.

    References
    ----------
    [1] Sharqawy M. H., Lienhard J. H., and Zubair, S. M., Desalination and
    Water Treatment, 2010.

    """
    T = phase[T]
    if salinity in phase.keys():
        S = phase[salinity]
    else:
        S = 0
    sigma_w = 0.2358*((1-(T/647.096))**1.256)*(1-0.625*(1-(T/647.096)))
    a1 = 2.2637334337E-04
    a2 = 9.4579521377E-03
    a3 = 3.3104954843E-02
    TC = T-273.15
    sigma_sw = sigma_w*(1+(a1*TC+a2)*np.log(1+a3*S))
    value = sigma_sw
    return value


@_phasedocs
def liquid_pure_bb(
    phase,
    T='pore.temperature',
    Tc='param.critical_temperature',
    Tb='param.boiling_temperature',
    Pc='param.critical_pressure',
):
    r"""
    Computes the surface tension of a pure liquid in its own vapor using the
    correlation in [1]

    Parameters
    ----------
    %(phase)s
    %(T)s
    %(Tc)s
    %(Tb)s
    %(Pc)s

    Returns
    -------
    value : ndarray
        A numpy ndarray containing surface tension values scaled to the
        temperature [N/m]

    References
    ----------
    [1] Brock and Bird

    """
    T = phase[T]
    Tc = phase[Tc]
    Tr = T/Tc
    Tb = phase[Tb]
    Tbr = Tb/Tc
    Pc = phase[Pc]/100000
    Q = 0.1196*(1 + Tbr*np.log(Pc/1.01325)/(1-Tbr))-0.279
    sigma = 1e-3 * Q * (Pc**(2/3)) * (Tc**(1/3)) * ((1-Tr)**(11/9))
    return sigma


@_phasedocs
def liquid_mixture_wsd(
    phase,
    sigmas='pore.surface_tension.*',
    rhos='pore.density.*',
    MWs='param.molecular_weight.*',
):
    r"""
    Computes the surface tension of a liquid mixture with its own vapor using
    the correlation in [1]

    Parameters
    ----------
    %(phase)s
    %(rhos)s
    %(MWs)s
    %(sigmas)s

    Returns
    -------
    sigma : ndarray
        A numpy ndarray containing surface tension values

    References
    ----------
    [1] Winterfeld, P. H., L. E. Scriven and H. T. Davis (1978).
        AIChE Journal 24, 1010–1014. https://doi.org/10.1002/aic.690240610

    """
    sigmas = phase.get_comp_vals(sigmas)
    xs = phase['pore.mole_fraction']
    rhos = phase.get_comp_vals(rhos)  # kg/m3
    MWs = phase.get_comp_vals(MWs)  # g/mol
    # With additive molar volumes, phi_i = x_i V_i / sum_j(x_j V_j).
    # The WSD double sum is (sum_i phi_i sqrt(sigma_i))^2.
    weighted_sum = 0.0
    total_volume = 0.0
    for k in xs:
        volume = xs[k] * (MWs[k] / 1000) / rhos[k]  # m3 per mol of mixture
        total_volume += volume
        weighted_sum += volume * np.sqrt(sigmas[k])
    return (weighted_sum / total_volume)**2
