import pickle as pk
from openpnm.network import Network
from openpnm.io import _parse_filename


def network_from_porespy(filename):
    r"""
    Load a network extracted using the PoreSpy package

    Parameters
    ----------
    filename : str, path-like, dict or PoreSpy Results
        Path to a pickled network dictionary, a network dictionary, or
        a result object such as the one returned by ``snow2`` with a
        network dictionary in its ``network`` attribute.

    Returns
    -------
    network : dict
        An OpenPNM network dictionary

    """
    # Parse the filename
    if isinstance(filename, dict):
        net = dict(filename)
    elif isinstance(getattr(filename, 'network', None), dict):
        net = dict(filename.network)
    else:
        filename = _parse_filename(filename=filename)
        with open(filename, mode='rb') as f:
            net = pk.load(f)

    # Pop param.* entries so they're routed via __setitem__ into _params
    # rather than landing as raw dict items via update().
    params = {k: net.pop(k) for k in list(net) if k.startswith('param.')}
    network = Network()
    network.update(net)
    for key, value in params.items():
        network[key] = value

    return network
