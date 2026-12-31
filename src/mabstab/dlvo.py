"""Simplified DLVO colloidal stability.

    V_total(h) = V_vdW(h) + V_elec(h)

Their sum has a maximum, V_max. That barrier is what the formulation controls,
through pH relative to pI and through ionic strength.

HONEST LIMIT, and it belongs in the README too. Classical DLVO assumes smooth,
evenly charged spheres. A mAb is about 10 nm, Y-shaped, flexible and charged in
patches, and its Debye length at ordinary ionic strength is a fraction of its own
width. Everything here is a RELATIVE rate modifier: right direction and roughly
right size, never an absolute rate constant. Real practice measures k_D by DLS
or B_22 by static light scattering instead.
"""

import numpy as np

K_B = 1.380649e-23
N_A = 6.02214076e23
E_CHARGE = 1.602176634e-19
EPS_0 = 8.8541878128e-12
EPS_R_WATER = 78.5


def ionic_strength(species):
    """I = 0.5 * sum(c_i * z_i**2), from (concentration_M, charge) pairs.

    Only charged species count, weighted by the SQUARE of the charge. A neutral
    solute such as sucrose contributes exactly nothing, however much is present.
    That is why sucrose fixes tonicity, which counts particles, without touching
    the barrier, which counts charge.
    """
    raise NotImplementedError("Phase 3")


def debye_length(I_molar, T=298.15, eps_r=EPS_R_WATER):
    """Debye screening length, in metres.

    Shortcut for a 1:1 salt in water at 25 C: 0.304 nm / sqrt(I in M).
    Compute the full expression and check it against that shortcut in Phase 4.
    """
    raise NotImplementedError("Phase 3")


def relative_barrier(pH, pI, I_molar, reference=None):
    """Relative barrier height from the two formulation knobs.

    Near the pI: Z proportional to (pI - pH), and V_max proportional to Z**2.
    At pH == pI there is no net charge, the barrier collapses, and aggregation
    is fastest. Returns a RELATIVE value, never an absolute V_max.
    """
    raise NotImplementedError("Phase 3")


def stability_ratio(V_max_kT, kappa_inv_m, radius_m):
    """Fuchs stability ratio W: collisions needed per sticking event.

        W ~ (1 / (2 * kappa * a)) * exp(V_max / kT)

    The barrier sits inside an exponential. A difference of 3 kT, about one
    hydrogen bond, is a factor of roughly 20.
    """
    raise NotImplementedError("Phase 3")


def smoluchowski_rate(T=298.15, viscosity=8.9e-4):
    """Diffusion limited collision rate, k_diff = 8 kT / (3 eta).

    Note what this does NOT depend on: ionic strength. Salt changes the fraction
    of collisions that stick, not how often molecules meet. W is the ratio
    between these two, so keep them separate.
    """
    raise NotImplementedError("Phase 3")
