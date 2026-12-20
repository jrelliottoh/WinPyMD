"""Composition definitions and exact weight/mole conversions."""
from math import isfinite

MW = {
    "water": 18.01528,
    "methanol": 32.04186,
    "ethanol": 46.06844,
    "butanol": 74.1216,
    "octanol": 130.228,
}
MIXTURES = (
    ("methanol", "water"),
    ("ethanol", "water"),
    ("butanol", "water"),
    ("octanol", "water"),
    ("methanol", "butanol"),
    ("methanol", "octanol"),
)
TEMPERATURES = (300.0, 450.0)
WEIGHT_FRACTIONS = (0.1, 0.3, 0.5, 0.7, 0.9)


def _check_fraction(value):
    value = float(value)
    if not isfinite(value) or not 0 <= value <= 1:
        raise ValueError("Composition must be between 0 and 1 and finite")
    return value


def weight_to_mole(w1, c1, c2):
    w1 = _check_fraction(w1)
    return (w1 / MW[c1]) / ((w1 / MW[c1]) + ((1 - w1) / MW[c2]))


def mole_to_weight(x1, c1, c2):
    x1 = _check_fraction(x1)
    return (x1 * MW[c1]) / (x1 * MW[c1] + (1 - x1) * MW[c2])


def molecule_counts(w1, c1, c2, total=1000):
    """Approximate counts; report realized fractions; not a topology builder."""
    if not isinstance(total, int) or total < 2:
        raise ValueError("total must be integer >= 2")
    x1 = weight_to_mole(w1, c1, c2)
    n1 = round(total * x1)
    n1 = max(1, min(total - 1, n1))
    n2 = total - n1
    realized = mole_to_weight(n1 / total, c1, c2)
    return n1, n2, realized
