# SPDX-License-Identifier: MIT
# Copyright (c) 2022-2026 Daniel Pęcak
"""
Registry of the available functionals.

Parameter sets of a family live in their family module (:mod:`libnest.bsk` for the BSk
family, :mod:`libnest.bskg` for the BSkG family), which calls :func:`register` when it is
imported. :func:`get_functional` imports the family modules on first use. Standard Skyrme
sets that belong to no family (:data:`SLY4`) are registered here.
"""
import importlib

from libnest.edf.parameters import SkyrmeParameters, PairingParameters
from libnest.edf.skyrme import SkyrmeFunctional

# Family modules that register their parameter sets on import.
FAMILY_MODULES = ("libnest.bsk", "libnest.bskg")

_REGISTRY = {}


def register(params, pairing=None):
    """
    Creates a functional from parameter sets and makes it available by name.

    Args:
        params (SkyrmeParameters): Skyrme part; ``params.name`` is the lookup key
            (case-insensitive)
        pairing (PairingParameters): pairing part; defaults to ``PairingParameters()``

    Returns:
        SkyrmeFunctional: the registered functional

    Raises:
        ValueError: if a different functional is already registered under that name
    """
    functional = SkyrmeFunctional(params, pairing)
    key = params.name.lower()
    old = _REGISTRY.get(key)
    if old is not None and (old.params, old.pairing) != (functional.params, functional.pairing):
        raise ValueError("a different functional named {!r} is already registered"
                         .format(params.name))
    _REGISTRY.setdefault(key, functional)
    return _REGISTRY[key]


def _load_families():
    for module in FAMILY_MODULES:
        importlib.import_module(module)


def get_functional(name):
    """
    Returns a registered functional by name.

    Args:
        name (str): e.g. ``"BSk31"``; case-insensitive

    Returns:
        SkyrmeFunctional: the functional

    Raises:
        KeyError: if no functional of that name is registered
    """
    _load_families()
    try:
        return _REGISTRY[name.lower()]
    except KeyError:
        raise KeyError("unknown functional {!r}; available: {}".format(
            name, ", ".join(available_functionals()))) from None


def available_functionals():
    """
    Returns the names of all registered functionals.

    Returns:
        list of str: names, sorted case-insensitively
    """
    _load_families()
    return sorted((f.name for f in _REGISTRY.values()), key=str.lower)


# ================================
#   Standard Skyrme parametrizations
# ================================
#: SLy4. Numbers from the SLY4 block of W-BSK ``hpc-engine/bsk/bsk_constants.h`` (BSK 201,
#: the Saclay validation package ``SLy4.param``); not yet re-checked against the paper
#: table. The pairing part is not part of SLy4: the common gap model and the Chamel 2009
#: interpolation with the BSk31 cutoff, as in W-BSK.
SLY4 = register(
    SkyrmeParameters(
        name="SLy4",
        t0=-2488.913, t1=486.818, t2=-546.395, t3=13777.0,
        x0=0.834, x1=-0.344, t2x2=546.395, x3=1.354,   # x2 = -1
        alpha=1./6.,                                     # t4 = t5 = 0, beta = gamma = 0
        hbar2m_n=20.73551910, hbar2m_p=20.73551910,     # fitted with one common value
        reference="E. Chabanat, P. Bonche, P. Haensel, J. Meyer, R. Schaeffer, "
                  "Nucl. Phys. A 635, 231 (1998)",
        doi="10.1016/S0375-9474(98)00180-8",
        notes="Numbers from W-BSK bsk_constants.h (BSK 201 = Saclay SLy4.param). "
              "Spin-orbit W0 = 123.0 MeV fm^5 is not used in uniform matter. Pairing is "
              "not part of SLy4: gap model cao2006, scheme chamel2009, cutoff 6.5 MeV as "
              "BSk31, kappa = 0, f = 1 (W-BSK: the same gaps, lattice cutoff)."),
    PairingParameters(cutoff=6.5))
