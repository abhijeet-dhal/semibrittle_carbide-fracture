"""Elastic sphere on an elastic half-space. SI units throughout."""
from math import isfinite, pi, sqrt


def reduced_modulus(e, nu, tip_e, tip_nu):
    """Return combined contact modulus in Pa."""
    if not all(isfinite(x) and x > 0 for x in (e, tip_e)):
        raise ValueError("Moduli must be finite and positive")
    if not all(-1 < x < 0.5 for x in (nu, tip_nu)):
        raise ValueError("Poisson ratios must lie between -1 and 0.5")
    return 1 / ((1 - nu**2) / e + (1 - tip_nu**2) / tip_e)


def hertz(depth, radius, modulus):
    """Return force (N), contact radius (m) and peak pressure (Pa)."""
    if not all(isfinite(v) for v in (depth, radius, modulus)) or (
        depth < 0 or radius <= 0 or modulus <= 0
    ):
        raise ValueError("Require depth >= 0 and positive radius and modulus")
    a = sqrt(radius * depth)
    return 4 * modulus * a * depth / 3, a, 2 * modulus * a / (pi * radius)
