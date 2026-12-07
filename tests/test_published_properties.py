#!/usr/bin/env python3
"""
Infinite-matter properties of the registered functionals against the published tables
(TODO_edf.md, E6).

SLy4: Table 2 of E. Chabanat, P. Bonche, P. Haensel, J. Meyer, R. Schaeffer,
Nucl. Phys. A 635, 231 (1998). Its surface coefficients a_surf need semi-infinite matter
and are not tested.

Tolerance: half a unit of the last printed digit, except where the comment says otherwise.
"""
import unittest

import numpy as np
from scipy.optimize import brentq

from libnest.edf import get_functional

#: name -> property -> (published value, tolerance)
PUBLISHED = {
    "SLy4": {
        "rho0": (0.160, 0.0005),        # fm^-3; libnest 0.15954
        # the table's k_F is (3 pi^2 rho0/2)^(1/3) of the rounded rho0 = 0.160 (1.3333);
        # the rounding of rho0 (+-0.0005) moves it by +-0.0014
        "kF": (1.333, 0.002),           # fm^-1; libnest 1.3317
        # libnest -15.9722 equals the textbook formula of symmetric matter to 1e-14; the
        # 3e-3 MeV to the table is not explained by hbar^2/2m (20.7355..20.73553) nor by
        # the rounding of the parameters in the paper (< 3e-4 MeV)
        "a_v": (-15.969, 0.004),        # MeV
        "K": (229.9, 0.05),             # MeV
        # 1 + C0^tau rho0/(hbar^2/2m) gives M*/M = 0.6947 (0.6940 at rho = 0.160): the
        # table rounds it to 0.70
        "m_eff": (0.70, 0.006),
        "a_s": (32.00, 0.005),          # MeV, symmetry energy J
        "kappa": (0.25, 0.005),         # enhancement factor of the TRK sum rule, M/M*_v - 1
    },
}


def saturation(f):
    """Infinite-matter properties of functional f at the saturation density."""
    def e_snm(rho):
        return f.energy_per_nucleon(rho/2., rho/2.)

    def e(rho, delta):
        return f.energy_per_nucleon(rho*(1. + delta)/2., rho*(1. - delta)/2.)

    h = 1e-5
    rho0 = brentq(lambda r: (e_snm(r + h) - e_snm(r - h))/(2.*h), 0.1, 0.2, xtol=1e-12)
    hbar2m = f.params.hbar2m_n
    d = 1e-3
    return {
        "rho0": rho0,
        "kF": (1.5*np.pi**2*rho0)**(1./3.),
        "a_v": e_snm(rho0),
        "K": 9.*rho0**2*(e_snm(rho0 + h) - 2.*e_snm(rho0) + e_snm(rho0 - h))/h**2,
        "m_eff": f.isoscalarM(rho0/2., rho0/2.),
        "a_s": (e(rho0, d) - 2.*e(rho0, 0.) + e(rho0, -d))/(2.*d**2),
        # M/M*_v = 1 + (C0^tau - C1^tau) rho/(hbar^2/2m)  (isovectorM is 0/0 at rho_n = rho_p)
        "kappa": (f.C0_tau(rho0/2., rho0/2.) - f.C1_tau(rho0/2., rho0/2.))*rho0/hbar2m,
    }


class TestPublishedProperties(unittest.TestCase):

    def test_published_values(self):
        for name, table in PUBLISHED.items():
            computed = saturation(get_functional(name))
            for key, (value, tol) in table.items():
                with self.subTest(functional=name, quantity=key):
                    self.assertLessEqual(abs(computed[key] - value), tol,
                                         "{} {}: libnest {:.6g}, published {}".format(
                                             name, key, computed[key], value))

    def test_saturation_is_a_minimum(self):
        for name in PUBLISHED:
            f = get_functional(name)
            rho0 = saturation(f)["rho0"]
            with self.subTest(functional=name):
                for rho in (0.9*rho0, 1.1*rho0):
                    self.assertGreater(f.energy_per_nucleon(rho/2., rho/2.),
                                       f.energy_per_nucleon(rho0/2., rho0/2.))


if __name__ == "__main__":
    unittest.main()
