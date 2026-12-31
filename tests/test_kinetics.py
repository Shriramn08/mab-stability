"""Sanity checks. Run with: pytest

Each test pins a claim the project makes, so a later change cannot quietly break
it. Phase 4 fills these in.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))


def test_monomer_fraction_starts_at_one():
    """m(0) = 1 for any k and any order."""
    raise NotImplementedError("Phase 4")


def test_first_order_matches_exponential():
    """nu = 1 must reproduce exp(-k t) exactly, not approximately."""
    raise NotImplementedError("Phase 4")


def test_second_order_is_linear_in_reciprocal():
    """nu = 2 must give 1/m linear in t with slope k."""
    raise NotImplementedError("Phase 4")


def test_rate_constant_units_are_per_day_for_any_order():
    """Fitting with different nu must never change k's units."""
    raise NotImplementedError("Phase 4")


def test_debye_length_matches_shortcut():
    """Full expression must agree with 0.304 nm / sqrt(I) for a 1:1 salt."""
    raise NotImplementedError("Phase 4")


def test_neutral_solute_does_not_change_ionic_strength():
    """Adding any amount of a z = 0 species must leave I untouched."""
    raise NotImplementedError("Phase 4")


def test_arrhenius_refuses_two_temperatures():
    """Two points, two parameters, no error estimate. It must raise."""
    raise NotImplementedError("Phase 4")
