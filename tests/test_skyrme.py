#!/usr/bin/env python3
"""
Physics invariants of libnest.edf.SkyrmeFunctional (TODO_edf.md, phase E3).

These tests check relations that must hold for any parameter set — limits, derivatives
and symmetries — rather than re-implementing the formulas.
"""
import dataclasses
import unittest

import numpy as np

from libnest import bsk, definitions
from libnest.edf import SkyrmeFunctional, SkyrmeParameters, get_functional

# All Skyrme couplings zero: a free Fermi gas, M* = M.
FREE = SkyrmeFunctional(SkyrmeParameters(name="free gas", t0=0., t1=0., t2=0., t3=0.,
                                         x0=0., x1=0., t2x2=0., x3=0., alpha=1.))


class TestChemicalPotential(unittest.TestCase):

    def test_free_gas_mu_is_fermi_energy(self):
        """mu_q = hbar^2 kF^2 / 2M* reduces to the Fermi energy when M* = M."""
        rho_n = np.array([0.01, 0.05, 0.08])
        np.testing.assert_allclose(FREE.mu_q(rho_n, 0., "n"),
                                   definitions.eF_n(definitions.rho2kf(rho_n)), rtol=1e-9)

    def test_mu_scales_with_inverse_effective_mass(self):
        """mu_q / eF_q = M / M*_q."""
        rho_n, rho_p = 0.06, 0.02
        eF = definitions.eF_n(definitions.rho2kf(rho_n))
        self.assertAlmostEqual(bsk.mu_q(rho_n, rho_p, "n") / eF,
                               1. / bsk.effMn(rho_n, rho_p), places=9)

    def test_mixed_scalar_and_array_input(self):
        """An array for one density and a scalar for the other must work for both q."""
        rho_n = np.array([0.05, 0.08])
        mu_p = bsk.mu_q(rho_n, 0., "p")          # no protons: numerical zero
        np.testing.assert_array_equal(mu_p, [1e-12, 1e-12])
        mu_n = bsk.mu_q(rho_n, 0.01, "n")
        self.assertEqual(mu_n[1], bsk.mu_q(0.08, 0.01, "n"))
        self.assertEqual(bsk.I(rho_n, 0., "p").shape, (2,))

    def test_mu_magnitude_bsk31(self):
        """Neutron matter at 0.08 fm^-3: eF = 36.8 MeV and M*/M ~ 1, so mu = O(30-45) MeV."""
        self.assertTrue(25. < bsk.mu_q(0.08, 0., "n") < 45.)



class TestPairingStrength(unittest.TestCase):

    def test_gap_equation_normalization(self):
        """v_pi = -8 pi^2 / I_q * (hbar^2 / 2M*_q)^(3/2), with hbar^2/2M*_q = B_q."""
        for rho_n, rho_p, q in [(0.03, 0., "n"), (0.05, 0.02, "n"), (0.05, 0.02, "p")]:
            with self.subTest(rho_n=rho_n, rho_p=rho_p, q=q):
                ratio = (-bsk.v_pi(rho_n, rho_p, q) * bsk.I(rho_n, rho_p, q)
                         / (8. * np.pi**2 * bsk.B_q(rho_n, rho_p, q)**1.5))
                self.assertAlmostEqual(ratio, 1., places=9)

    def test_attractive_and_of_nuclear_size(self):
        """Pairing strength in neutron matter: attractive, a few hundred MeV fm^3."""
        v = bsk.v_pi(np.array([0.005, 0.01, 0.03, 0.05]), 0., "n")
        self.assertTrue(np.all(v < 0.))
        self.assertTrue(np.all(np.abs(v) < 2000.), v)


class TestPairingEnergy(unittest.TestCase):
    """epsilon_pi = 1/4 sum_q [v_pi_q + kappa_q |grad rho|^2] nu_q^2, with the gradient of
    the total density rho = rho_n + rho_p (PRC 93, 034337 (2016), Eq. 9)."""

    rho_n, rho_p, nu_n, nu_p = 0.05, 0.02, 0.01, 0.004

    def _eps_pi(self, g_n, g_p):
        return bsk.epsilon_pi_np(self.rho_n, self.rho_p, g_n, g_p, self.nu_n, self.nu_p,
                                 bsk.KAPPAN, bsk.KAPPAP)

    def test_only_the_total_density_gradient_enters(self):
        """Opposite gradients cancel; moving the gradient from neutrons to protons
        changes nothing."""
        self.assertAlmostEqual(self._eps_pi(0.01, -0.01) / self._eps_pi(0., 0.), 1., places=12)
        self.assertAlmostEqual(self._eps_pi(0.01, 0.) / self._eps_pi(0., 0.01), 1., places=12)

    def test_kappa_term(self):
        """The gradient part is 1/4 (kappa_n nu_n^2 + kappa_p nu_p^2) (grad rho)^2."""
        g_n, g_p = 0.01, 0.004
        expected = 0.25*(bsk.KAPPAN*self.nu_n**2 + bsk.KAPPAP*self.nu_p**2)*(g_n + g_p)**2
        self.assertAlmostEqual((self._eps_pi(g_n, g_p) - self._eps_pi(0., 0.)) / expected, 1.,
                               places=9)



POINTS = [(0.08, 0.08), (0.06, 0.02), (0.02, 0.06), (0.1, 0.), (0.03, 0.01)]


def _d(f, x, h=1e-6):
    """Central finite difference df/dx."""
    return (f(x + h) - f(x - h)) / (2. * h)


class TestMeanFields(unittest.TestCase):
    """Mean fields are derivatives of the energy density."""

    def test_U_rho_q_is_density_derivative_of_epsilon_rho(self):
        """U_rho_q = d epsilon_rho / d rho_q (the t0 and t3 terms)."""
        for rho_n, rho_p in POINTS:
            with self.subTest(rho_n=rho_n, rho_p=rho_p):
                dn = _d(lambda x: bsk.epsilon_rho_np(x, rho_p), rho_n)
                dp = _d(lambda x: bsk.epsilon_rho_np(rho_n, x), rho_p)
                self.assertAlmostEqual(bsk.U_rho_q(rho_n, rho_p, "n") / dn, 1., places=6)
                self.assertAlmostEqual(bsk.U_rho_q(rho_n, rho_p, "p") / dp, 1., places=6)

    def test_U_tau_q_is_density_derivative_of_epsilon_tau(self):
        """U_tau_q = d epsilon_tau / d rho_q at fixed tau_n, tau_p and currents."""
        tau_n, tau_p, jsum2, jdiff2 = 0.1, 0.05, 2e-4, 5e-5
        for rho_n, rho_p in POINTS:
            with self.subTest(rho_n=rho_n, rho_p=rho_p):
                def eps(a, b):
                    return bsk.epsilon_tau_np(a, b, tau_n, tau_p, jsum2, jdiff2)
                dn = _d(lambda x: eps(x, rho_p), rho_n)
                dp = _d(lambda x: eps(rho_n, x), rho_p)
                args = (tau_n, tau_p, jsum2, jdiff2)
                self.assertAlmostEqual(bsk.U_tau_q(rho_n, rho_p, "n", *args), dn, places=7)
                self.assertAlmostEqual(bsk.U_tau_q(rho_n, rho_p, "p", *args), dp, places=7)

    def test_U_q_is_the_sum(self):
        """U_q = U_rho_q + U_tau_q + U_delta_rho_q; without tau the kinetic densities of
        uniform matter, without gradients no gradient part."""
        rho_n, rho_p, tau_n, tau_p = 0.06, 0.02, 0.1, 0.05
        grad = (1e-3, 2e-4, 8e-4, -0.02, 0.01)    # (grad rho_n)^2, (grad rho_p)^2, ...
        for q in ("n", "p"):
            with self.subTest(q=q):
                self.assertAlmostEqual(
                    bsk.U_q(rho_n, rho_p, q, tau_n, tau_p, 1e-4, 1e-5, *grad),
                    bsk.U_rho_q(rho_n, rho_p, q)
                    + bsk.U_tau_q(rho_n, rho_p, q, tau_n, tau_p, 1e-4, 1e-5)
                    + bsk.U_delta_rho_q(rho_n, rho_p, q, *grad), places=12)
                self.assertEqual(bsk.U_delta_rho_q(rho_n, rho_p, q, 0., 0., 0., 0., 0.), 0.)
                tau = definitions.rho2tau
                self.assertEqual(bsk.U_q(rho_n, rho_p, q),
                                 bsk.U_q(rho_n, rho_p, q, tau(rho_n), tau(rho_p)))
        with self.assertRaises(ValueError):
            bsk.U_q(rho_n, rho_p, "n", tau_n=tau_n)

    def test_fermi_energy_is_derivative_of_energy_density(self):
        """Uniform matter: B_q kF_q^2 + U_q = d(rho e)/d rho_q, e = energy_per_nucleon."""
        points = [(0.08, 0.08), (0.06, 0.02), (0.02, 0.06), (0.1, 0.01), (0.2, 0.02),
                  (0.001, 0.0005)]
        kF = definitions.rho2kf
        for name in ("BSk31", "SLy4"):
            f = get_functional(name)

            def eps(a, b):
                return (a + b)*f.energy_per_nucleon(a, b)
            for rho_n, rho_p in points:
                with self.subTest(functional=name, rho_n=rho_n, rho_p=rho_p):
                    h = 1e-6*(rho_n + rho_p)
                    dn = _d(lambda x: eps(x, rho_p), rho_n, h)
                    dp = _d(lambda x: eps(rho_n, x), rho_p, h)
                    self.assertAlmostEqual(
                        f.B_q(rho_n, rho_p, "n")*kF(rho_n)**2 + f.U_q(rho_n, rho_p, "n"), dn,
                        places=6)
                    self.assertAlmostEqual(
                        f.B_q(rho_n, rho_p, "p")*kF(rho_p)**2 + f.U_q(rho_n, rho_p, "p"), dp,
                        places=6)

    def test_B_q_is_tau_derivative_of_epsilon(self):
        """B_q = hbar^2/2m_q + d epsilon_tau / d tau_q."""
        p = bsk.BSK31.params
        tau_n, tau_p = 0.1, 0.05
        for rho_n, rho_p in POINTS:
            with self.subTest(rho_n=rho_n, rho_p=rho_p):
                dn = _d(lambda t: bsk.epsilon_tau_np(rho_n, rho_p, t, tau_p, 0., 0.), tau_n)
                dp = _d(lambda t: bsk.epsilon_tau_np(rho_n, rho_p, tau_n, t, 0., 0.), tau_p)
                self.assertAlmostEqual(bsk.B_q(rho_n, rho_p, "n"), p.hbar2m_n + dn, places=6)
                self.assertAlmostEqual(bsk.B_q(rho_n, rho_p, "p"), p.hbar2m_p + dp, places=6)



class TestGradientTerms(unittest.TestCase):

    def _eps_np(self, rho_n, rho_p, g_n, g_p):
        """epsilon_np with uniform tau and no pairing (nu = 0)."""
        return bsk.epsilon_np(rho_n, rho_p, g_n, g_p, 0.1, 0.05, 0., 0., 0., 0.,
                              bsk.KAPPAN, bsk.KAPPAP)

    def test_epsilon_np_uses_the_total_density_gradient(self):
        """The gradient part of epsilon_np is epsilon_delta_rho_np with (grad rho)^2 =
        (grad rho_n + grad rho_p)^2, so it depends on the relative sign of the gradients."""
        rho_n, rho_p = 0.06, 0.02
        for g_n, g_p in [(0.01, 0.004), (0.01, -0.004)]:
            with self.subTest(g_n=g_n, g_p=g_p):
                grad_part = (self._eps_np(rho_n, rho_p, g_n, g_p)
                             - self._eps_np(rho_n, rho_p, 0., 0.))
                expected = bsk.epsilon_delta_rho_np(rho_n, rho_p, g_n**2, g_p**2, (g_n + g_p)**2)
                self.assertAlmostEqual(grad_part / expected, 1., places=9)


    def test_epsilon_delta_rho_is_symmetric_under_n_p_exchange(self):
        """The gradient energy is isospin symmetric: swapping n and p changes nothing."""
        for rho_n, rho_p, g_n, g_p in [(0.06, 0.02, 0.01, 0.004), (0.05, 0.03, 0.02, -0.01)]:
            with self.subTest(rho_n=rho_n, rho_p=rho_p, g_n=g_n, g_p=g_p):
                g = (g_n + g_p)**2
                np_order = bsk.epsilon_delta_rho_np(rho_n, rho_p, g_n**2, g_p**2, g)
                pn_order = bsk.epsilon_delta_rho_np(rho_p, rho_n, g_p**2, g_n**2, g)
                self.assertAlmostEqual(np_order / pn_order, 1., places=12)

    def test_U_delta_rho_q_is_functional_derivative(self):
        """U_delta_rho_q = delta E / delta rho_q with E = int epsilon_delta_rho_np d^2r.

        Periodic 2D densities with analytic gradients and Laplacians; a bump phi added to
        rho_q gives dE/dh = int U phi for rho_q + h phi (the sum over the periodic grid is
        spectrally accurate). The bump overlaps every Fourier mode of the densities.
        """
        n_grid, length = 48, 20.
        k = 2.*np.pi/length
        x = np.arange(n_grid)*length/n_grid
        X, Y = np.meshgrid(x, x, indexing="ij")
        area = (length/n_grid)**2

        def wave(amp, kx, ky, phase):
            """amp cos(k (kx X + ky Y) + phase): value, d/dx, d/dy, Laplacian."""
            arg = k*(kx*X + ky*Y) + phase
            c, s = np.cos(arg), np.sin(arg)
            return np.array([amp*c, -amp*k*kx*s, -amp*k*ky*s, -amp*k*k*(kx*kx + ky*ky)*c])

        rho_n = wave(0.03, 1, 0, 0.3) + wave(0.01, 1, 2, 1.1)
        rho_n[0] += 0.06
        rho_p = wave(0.012, 0, 1, 0.7) + wave(0.005, 2, 1, 0.2)
        rho_p[0] += 0.02
        u = wave(0.8, 1, 0, 0.3) + wave(0.8, 0, 1, 0.9)
        e = np.exp(u[0])
        phi = np.array([e, e*u[1], e*u[2], e*(u[1]**2 + u[2]**2 + u[3])])

        def energy(f, n, p):
            return np.sum(f.epsilon_delta_rho_np(n[0], p[0], *_gradient_squares(n, p)))*area

        h = 1e-6
        for name in ("BSk31", "SLy4"):
            f = get_functional(name)
            for q in ("n", "p"):
                with self.subTest(functional=name, q=q):
                    U = f.U_delta_rho_q(rho_n[0], rho_p[0], q, *_gradient_squares(rho_n, rho_p),
                                        rho_n[3], rho_p[3])
                    if q == "n":
                        dE = energy(f, rho_n + h*phi, rho_p) - energy(f, rho_n - h*phi, rho_p)
                    else:
                        dE = energy(f, rho_n, rho_p + h*phi) - energy(f, rho_n, rho_p - h*phi)
                    self.assertAlmostEqual(dE/(2.*h) / (np.sum(U*phi[0])*area), 1., places=7)


def _gradient_squares(n, p):
    """(grad rho_n)^2, (grad rho_p)^2, (grad rho)^2 of 2D fields [value, d/dx, d/dy, ...]."""
    return (n[1]**2 + n[2]**2, p[1]**2 + p[2]**2, (n[1] + p[1])**2 + (n[2] + p[2])**2)



class TestKineticTerm(unittest.TestCase):
    """The kinetic energy uses the hbar^2/2m of the parameter set."""

    def setUp(self):
        params = dataclasses.replace(FREE.params, hbar2m_n=20.0, hbar2m_p=21.0)
        self.gas = SkyrmeFunctional(params)

    def test_free_gas_energy_per_nucleon(self):
        """Free Fermi gas: E/A = 3/5 hbar^2 kF^2 / 2m, averaged over the species."""
        rho = np.array([0.02, 0.08, 0.16])
        kF_neum = definitions.rho2kf(rho)
        np.testing.assert_allclose(self.gas.energy_per_nucleon(rho, 0.),
                                   0.6*20.0*kF_neum**2, rtol=1e-9)
        kF_snm = definitions.rho2kf(rho/2)
        np.testing.assert_allclose(self.gas.energy_per_nucleon(rho/2, rho/2),
                                   0.6*0.5*(20.0 + 21.0)*kF_snm**2, rtol=1e-9)

    def test_free_gas_energy_density(self):
        """Free Fermi gas without gradients and pairing: epsilon = sum_q hbar^2/2m_q tau_q."""
        eps = self.gas.epsilon_np(0.06, 0.02, 0., 0., 0.1, 0.05, 0., 0., 0., 0., 0., 0.)
        self.assertAlmostEqual(eps, 20.0*0.1 + 21.0*0.05, places=12)

    def test_general_and_neutron_matter_formulas_agree(self):
        """energy_per_nucleon(rho, 0) and the analytic energy_per_nucleon_n(rho)."""
        rho = np.array([0.01, 0.05, 0.1, 0.2])
        # rtol: the general formula adds DENSEPSILON = 1e-12 fm^-3 to rho (1e-10 relative
        # at 0.01 fm^-3); a bare-mass kinetic term instead of hbar2m would differ by ~1e-8
        np.testing.assert_allclose(bsk.energy_per_nucleon(rho, 0.),
                                   bsk.energy_per_nucleon_n(rho), rtol=1e-9)


    def test_general_formula_reduces_to_symmetric_matter_limit(self):
        """energy_per_nucleon(rho/2, rho/2) equals the closed-form symmetric-matter limit
        of PRC 80, 065804 Eq. (A13) (kept from the former bsk.testMe)."""
        p = bsk.BSK31.params
        rho = np.array([0.01, 0.05, 0.1, 0.16, 0.3])
        kF = definitions.rho2kf(rho/2)
        hbar2m = 0.5*(p.hbar2m_n + p.hbar2m_p)
        snm = (3./5.*hbar2m*kF**2
               + 3./8.*p.t0*rho
               + 3./80.*(3.*p.t1 + 5.*p.t2 + 4.*p.t2x2)*rho*kF**2
               + 1./16.*p.t3*rho**(p.alpha + 1.)
               + 9./80.*p.t4*rho**(p.beta + 1.)*kF**2
               + 3./80.*p.t5*(5. + 4.*p.x5)*rho**(p.gamma + 1.)*kF**2)
        np.testing.assert_allclose(bsk.energy_per_nucleon(rho/2, rho/2), snm, rtol=1e-9)


if __name__ == "__main__":
    unittest.main()
