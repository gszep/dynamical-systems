"""Independent geometry controls, not a validation of the released sampler.

Run: python3 experiments/01-equilibria/transport_identity_tests.py
"""
import math
import unittest


class TransportIdentityTests(unittest.TestCase):
    def test_normal_velocity_and_tangential_difference(self):
        for theta1, theta2 in ((1.0, -1.0), (0.8, -0.6)):
            for u in (-1.4, -0.3, 0.0, 0.7, 1.2):
                d = theta1 + 3 * theta2 * u * u
                nu2 = 1 + d * d
                nu = math.sqrt(nu2)
                for b in (u, u**3):
                    vx, vp = -b * d / nu2, -b / nu2
                    a = b * d / nu
                    self.assertAlmostEqual(d * vx + vp, -b, places=13)
                    self.assertAlmostEqual(vx - d * vp, 0, places=13)
                    self.assertAlmostEqual(-vx, a / nu, places=13)
                    self.assertAlmostEqual(-b - vp, -a * d / nu, places=13)

    def test_density_difference_is_tangential_divergence(self):
        # m(u,p) = exp(-u^2)*(1+p^2), smooth, with no explicit theta dependence.
        for theta1, theta2 in ((1.0, -1.0), (0.8, -0.6)):
            for u in (-1.4, -0.3, 0.0, 0.7, 1.2):
                p = -theta1 * u - theta2 * u**3
                d = theta1 + 3 * theta2 * u * u
                du = 6 * theta2 * u
                nu2 = 1 + d * d
                m = math.exp(-u * u) * (1 + p * p)
                mu = -2 * u * m
                mp = 2 * p * math.exp(-u * u)
                for b, bu in ((u, 1.0), (u**3, 3 * u * u)):
                    material = -b * mp + m * d * bu / nu2
                    normal = -(mu * b * d + mp * b) / nu2 - m * b * du / nu2**2
                    divergence = ((mu - d * mp) * b * d / nu2
                                  + m * (bu * d / nu2 + b * du / nu2**2))
                    self.assertAlmostEqual(material - normal, divergence, places=12)

    def test_window_intersection_velocity(self):
        theta = (1.0, -1.0)
        u = 1.5
        d = theta[0] + 3 * theta[1] * u * u
        for b in (u, u**3):
            u_dot = -b / d
            self.assertAlmostEqual(-d * u_dot - b, 0, places=14)

    def test_constant_integrand_counterexample_to_frozen_weights(self):
        # z(u,theta)=(u,-theta*u), u in [-1,1], m=1. Same node count does not
        # make a frozen-weight derivative equal to the changing line length.
        theta = 0.8
        length = lambda x: 2 * math.sqrt(1 + x * x)
        expected = 2 * theta / math.sqrt(1 + theta * theta)
        h = 1e-5
        fd = (length(theta + h) - length(theta - h)) / (2 * h)
        self.assertAlmostEqual(fd, expected, places=9)
        normal_interior = 0.0
        endpoint_flux = expected
        self.assertAlmostEqual(normal_interior + endpoint_flux, fd, places=9)
        self.assertGreater(abs(fd - 0.0), 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
