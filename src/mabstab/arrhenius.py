"""Arrhenius fitting and extrapolation to storage.

    k(T) = A * exp(-Ea / (R T))   =>   ln k = ln A - (Ea/R) * (1/T)

THE POINT OF THIS MODULE IS THE UNCERTAINTY, NOT THE POINT ESTIMATE.

    sigma_lnk(T) ~ (sigma_Ea / R) * |1/T - 1/T_bar|

T_bar is the CENTRE of the temperatures actually measured, averaged in 1/T. The
term in bars is a lever arm: error grows with distance from the middle of your
own data, in 1/T space. Nothing to do with the temperature being low or the rate
being small. Predicting a hot condition from cold arms is just as sloppy.

- Never return a predicted rate without a band.
- Three temperatures and two parameters leaves one degree of freedom. Two
  temperatures leaves none: no error estimate, and no way to see curvature.

Curvature is the real failure mode. If the rate limiting step swaps between
stress and storage, Ea is not one number, the plot bends, and a straight line
from hot data makes the fridge look better than it is. That error is on the
unsafe side.
"""

import numpy as np
from scipy.stats import norm

R_GAS = 8.314462618  # J/(mol K)


def fit_activation_energy(temps_K, k_values, k_errors=None):
    """Fit Ea and ln A from rate constants at several temperatures.

    Weighted least squares when k_errors is given, which it should be. The rate
    constants are rarely equally trustworthy: on the rituximab data the relative
    errors were 110%, 107% and 10%, so an unweighted fit would let two
    non-measurements drag the line. Weights of 1/sigma_lnk let the data say how
    much each point counts.

    Converting an error on k into an error on ln k is just the relative error:

        sigma_lnk = sigma_k / k

    Returns Ea, its standard error, ln A, and the residuals in ln k. Read the
    residuals: a large one means that temperature disagrees with the others. On
    the rituximab fit they came out [+0.601, -1.420, +0.008], meaning the 25 C
    point sits a factor of four off the line while the 40 C point is pinned to
    it by its weight.

    Refuses fewer than three temperatures: two points and two parameters leaves
    zero degrees of freedom, so the line passes exactly through both, residuals
    are exactly zero, and the standard error on Ea is undefined. Better to raise
    than to return a confident number with no error.
    """
    T = np.asarray(temps_K, dtype=float)
    k = np.asarray(k_values, dtype=float)

    if len(T) < 3:
        raise ValueError("need at least 3 temperatures: 2 points leaves no error estimate")

    x = 1.0 / T
    y = np.log(k)

    if k_errors is None:
        w = None
    else:
        s_lnk = np.asarray(k_errors, dtype=float) / k
        w = 1.0 / s_lnk

    p, cov = np.polyfit(x, y, 1, cov=True, w=w)

    return {
        "Ea": -p[0] * R_GAS,
        "Ea_err": np.sqrt(cov[0, 0]) * R_GAS,
        "lnA": p[1],
        "resid": y - np.polyval(p, x),
    }


def predict_rate(T_K, Ea, lnA):
    """Rate constant at temperature T from fitted parameters."""
    T = np.asarray(T_K, dtype=float)
    return np.exp(lnA - Ea / (R_GAS * T))


def prediction_band(T_K, temps_K, Ea, sigma_Ea, lnA, level=0.95):
    """Confidence band on the predicted rate at T_K.

    Implements the lever arm from the module docstring. temps_K must be the
    temperatures the fit was built from, since their centre is what distance is
    measured against.

    Returns a MULTIPLICATIVE factor, not a plus-or-minus. The error is symmetric
    in ln k, so in k it multiplies and divides: a factor of 3 means the true
    rate could be three times faster or three times slower. On the rituximab
    data the factor at 5 C is 4.7.

    z comes from the normal distribution rather than being hardcoded at 1.96, so
    level=0.68 or level=0.99 also work.
    """
    T = np.asarray(T_K, dtype=float)
    x_bar = np.mean(1.0 / np.asarray(temps_K, dtype=float))

    lever = np.abs(1.0 / T - x_bar)
    s_lnk = (sigma_Ea / R_GAS) * lever

    z = norm.ppf(0.5 + level / 2.0)
    factor = np.exp(z * s_lnk)

    k = predict_rate(T, Ea, lnA)
    return {"k": k, "factor": factor, "lo": k / factor, "hi": k * factor}


def time_to_spec(k, nu, m0, spec_hmw_percent):
    """Time to reach the %HMW specification limit.

    Invert the monomer loss solution from kinetics.py. Return the band as well
    as the point estimate, by running the band edges through the same inversion.
    """
    raise NotImplementedError("Phase 4")


def curvature_check(temps_K, k_values):
    """Test whether one straight line describes all the points.

    With three or more temperatures, look at the residuals. Systematic curvature
    means the mechanism changed across the range and the extrapolation should not
    be trusted. This is the Phase 6 demonstration, run deliberately.
    """
    raise NotImplementedError("Phase 4")