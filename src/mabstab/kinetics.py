"""Monomer loss kinetics.

    dm/dt = -k_obs * m**nu

m is the monomer fraction (dimensionless, m = 1 at t = 0), nu the apparent order.

Two rules the code must respect:

1. m is a bare fraction, so k_obs is in day^-1 for EVERY nu. The exponent never
   reaches k.
2. nu sets the shape of the decay. k only sets how fast. A k that drifts across
   a study is the standard warning that the assumed order is wrong.
"""

import numpy as np
from scipy.optimize import curve_fit

def monomer_fraction(t, k, nu, m0=1.0, tol=1e-8):
    """Monomer fraction remaining at time t, starting from m(0) = m0.

    t is time, k is the rate constant in the inverse of whatever unit t uses,
    nu is the apparent order and need not be a whole number, m0 is the monomer
    fraction at t = 0.

    Solving dm/dt = -k*m**nu from m(0) = m0 gives

        m(t) = [m0**(1-nu) + (nu-1)*k*t] ** (1/(1-nu))

    TRAP: do not implement this as m0 * [1 + (nu-1)*k*t]**(1/(1-nu)), which is
    what multiplying the m0=1 solution by m0 would give you. That is wrong for
    every nu except 1. At nu = 2 the correct form is m0/(1 + m0*k*t); naive
    scaling drops the m0 from the denominator, where it belongs because a
    second-order rate depends on concentration. The two agree at nu = 1, so the
    error stays invisible on low-conversion data and only appears once a dataset
    has real conversion.

    nu == 1 is a special case: the general solution divides by (nu - 1). Handled
    separately, and tested against "close to 1" rather than "equal to 1",
    because decimals are stored approximately.

    For nu < 1 the bracket reaches zero in finite time and would go negative,
    giving nan. Clipped at zero, which physically means the monomer is gone.
    """
    t = np.asarray(t, dtype=float)

    if abs(nu - 1.0) < tol:
        return m0 * np.exp(-k * t)

    base = m0 ** (1 - nu) + (nu - 1) * k * t
    base = np.clip(base, 0.0, None)
    return base ** (1 / (1 - nu))

def hmw_to_monomer(hmw_percent, hmw_at_t0=None):

    """Convert a %HMW column from SE-HPLC into a monomer fraction.

    Absolute by default: m = 1 - HMW/100, monomer as a fraction of all protein.
    Pass hmw_at_t0 to normalize instead, dividing through so that m(0) = 1
    exactly and the model needs no free m0.

    Absolute is the default deliberately. Normalizing divides every point by the
    same t=0 number, so any error in that one measurement becomes a correlated
    error across the whole series, which standard errors will not warn you
    about. Digitizing the t=0 marker four times across two panels of the source
    figure gave 0.313, 0.313, 0.297, 0.298, so that error is about 0.015
    percentage points here. Small, but correlated.

    Two caveats on what this number means:

    - SEC under-reports aggregate. Dilution in the mobile phase can dissociate
      loose aggregates, and very large ones can be lost before the column. So
      the monomer fraction returned here is an upper bound.
    - Monomer is not simply everything that is not aggregate. SEC also resolves
      LMW fragments, which the source figure does not report, so m slightly
      overstates monomer.
    """
    hmw = np.asarray(hmw_percent, dtype=float)
    m = 1 - hmw / 100
    if hmw_at_t0 is not None:
        m = m / (1 - hmw_at_t0 / 100)
    return m

def fit_order_and_rate(t, m, nu_fixed=None):
    """Fit m0, k and optionally nu to one isothermal series.

    Returns a dict of parameters and their standard errors, taken from the
    square roots of the covariance diagonal. Never returns a point estimate
    without its error.

    m0 is always fitted, following the decision in hmw_to_monomer to keep the
    t=0 value as data rather than as a divisor.

    nu_fixed pins the apparent order instead of fitting it. Use it when the data
    cannot identify an order, which is the case at low conversion: at a few
    percent converted, (1-x)**nu is approximately 1 - nu*x, so every order
    predicts the same line. On the 40 C rituximab arm (2.3% conversion) fitting
    nu freely returns nu = -57 +/- 29, a physically meaningless value with an
    error bar larger than itself, while k drops to less than half its pinned
    value. That is what an unidentifiable parameter does to the ones beside it.

    Starting guesses come from the data rather than being hardcoded, so they
    carry whatever time unit t uses. k0 is the first-order straight-line
    estimate, which lands within a factor of a few for any order.
    """
    t = np.asarray(t, dtype=float)
    m = np.asarray(m, dtype=float)

    span = t[-1] - t[0]
    k0 = -np.log(m[-1] / m[0]) / span
    k0 = max(k0, 1e-8)

    if nu_fixed is None:
        model = lambda tt, m0, k, nu: monomer_fraction(tt, k, nu, m0=m0)
        p0, names = [m[0], k0, 2.0], ["m0", "k", "nu"]
    else:
        model = lambda tt, m0, k: monomer_fraction(tt, k, nu_fixed, m0=m0)
        p0, names = [m[0], k0], ["m0", "k"]

    popt, pcov = curve_fit(model, t, m, p0=p0, maxfev=20000)
    perr = np.sqrt(np.diag(pcov))

    out = dict(zip(names, popt))
    out.update({n + "_err": e for n, e in zip(names, perr)})
    if nu_fixed is not None:
        out["nu"], out["nu_err"] = nu_fixed, 0.0
    return out

def transform_diagnostics(t, m):
    """Return m, ln(m) and 1/m against t, for the straight-line test.

    ln(m) straight means nu = 1; 1/m straight means nu = 2. The slope of the
    straight one gives k.
    """
    raise NotImplementedError("Phase 3")


def drifting_k_check(t, m, nu_assumed=1.0):
    """Fit k separately in each window, assuming nu_assumed throughout.

    A k that marches steadily one way across windows means the assumed order is
    wrong. A diagnostic for Phase 4, not a fit.
    """
    raise NotImplementedError("Phase 3")
