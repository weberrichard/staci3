"""User-selected quadratic fit to Mottahedin et al. (2024), Table 1.

Coefficients supplied in the Literature chat: diameter in mm, price in EUR per
valve. Equipment cost only; no installation, maintenance or inflation uplift.
Extrapolation is reported, not silently clipped or presented as a current quote.
"""
import math

MODEL = {"id": "mottahedin2024_table1_quadratic_literature_fit",
         "source_doi": "10.3390/engproc2024069085",
         "coefficients": [0.10710644, -10.236461, 638.37628],
         "diameter_unit": "mm", "cost_unit": "EUR/valve", "fit_range_mm": [50., 800.]}


def unit_cost(diameter_mm):
    if type(diameter_mm) not in (int, float) or not math.isfinite(diameter_mm) or diameter_mm <= 0:
        raise ValueError("Cost requires a finite, positive valve diameter in mm")
    a, b, c = MODEL["coefficients"]
    cost = (a * diameter_mm + b) * diameter_mm + c
    if not math.isfinite(cost) or cost < 0:
        raise ValueError("Invalid valve equipment cost")
    return cost


def total_cost(diameters_mm):
    costs = [unit_cost(d) for d in diameters_mm]
    lower, upper = MODEL["fit_range_mm"]
    return math.fsum(costs), sum(not lower <= d <= upper for d in diameters_mm)
