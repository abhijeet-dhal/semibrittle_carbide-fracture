"""Measure departure from an elastic reference without assigning a cause."""


def residual_fraction(measured, reference):
    """Fractional force deficit. Undefined at zero reference force."""
    if reference <= 0:
        raise ValueError("Reference force must be positive")
    return 1 - measured / reference
