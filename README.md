# mAb Formulation Stability Predictor

Predicting monoclonal antibody aggregation and shelf life from accelerated
stability data — and quantifying where that prediction stops being trustworthy.

## Result

Fitting **six months** of accelerated SEC aggregation data at 5, 25 and 40 °C
predicted the **36-month** aggregate level at 5 °C storage to within the
resolution of the measurement, against long-term data withheld from every
stage of the fit.

| | |
|---|---|
| Activation energy | $E_a = 80 \pm 31\ \mathrm{kJ\,mol^{-1}}$ |
| Predicted at 36 months | 0.58 % aggregate |
| Measured at 36 months (held out) | 0.60 % aggregate |
| 95 % prediction band | factor of 4.7 either way |
| Held-out points inside the band | 6 of 6 |

![Prediction against held-out data](figures/fig1_prediction_vs_heldout.png)

**Figure 1.** Long-term aggregation at 5 °C predicted from six months of
accelerated data. A first-order monomer-loss model was fitted to SEC aggregate
data at 5, 25 and 40 °C, digitized from Kuzman et al. (2021), Fig. 3a. Weighted
Arrhenius regression gave $E_a = 80 \pm 31\ \mathrm{kJ\,mol^{-1}}$, from which
$k$ at 5 °C was inferred and extrapolated to 36 months (solid line). The shaded
region is the 95 % prediction band propagated from the uncertainty in $E_a$.
Open circles are the 5 °C points used in the fit; filled circles are long-term
measurements withheld from all fitting. The $t = 0$ point is common to both.

## How it works

1. **Digitize** published accelerated-stability figures into CSV.
2. **Convert** % aggregate to monomer fraction, $m = 1 - \mathrm{HMW}/100$.
3. **Fit** $m(t) = \left[m_0^{1-\nu} + (\nu-1)kt\right]^{1/(1-\nu)}$ at each
   temperature, returning every parameter with its standard error.
4. **Regress** $\ln k$ against $1/T$, weighted by $\sigma_{\ln k} = \sigma_k/k$,
   to get $E_a$ and its uncertainty.
5. **Extrapolate** to 5 °C with a prediction band from the lever arm
   $\sigma_{\ln k}(T) \approx (\sigma_{E_a}/R)\,|1/T - 1/\bar{T}|$.
6. **Validate** against held-out long-term measurements.

## Why the uncertainty is the point

![Arrhenius fit with uncertainty](figures/fig2_arrhenius.png)

**Figure 2.** Arrhenius fit of monomer-loss rate constants. Error bars are
$\sigma_{\ln k} = \sigma_k/k$. The band narrows at the centroid of the measured
temperatures and flares away from it.

Three findings that qualify the headline result:

**Only one arm carries information.** Conversion over six months was 0.1, 0.2
and 2.3 percentage points at 5, 25 and 40 °C, giving relative errors on $k$ of
110 %, 107 % and 10 %. Two of the three rate constants are not distinguishable
from zero. Weighted, the 40 °C point carries roughly ten times the influence of
the other two combined — a three-point line held up by one point.

**The 25 °C arm disagrees with Arrhenius.** Its rate constant is only 1.35×
that at 5 °C, where $E_a \approx 80\ \mathrm{kJ\,mol^{-1}}$ predicts about 10×.
The Arrhenius residual there is $-1.42$ in $\ln k$, a factor of four. At 0.2 %
conversion there is no rate to measure.

**The reaction order is unidentifiable.** Fitting $\nu$ freely on the 40 °C arm
returns $\nu = -57 \pm 29$ — physically meaningless, with an error bar larger
than itself — while $k$ drops to under half its pinned value. At a few percent
conversion $(1-x)^\nu \approx 1 - \nu x$, so every order predicts the same line.
$\nu$ is therefore fixed at 1, matching the published treatment. This is a
measured justification, not an assumption.

**The validation data is coarse.** Held-out values fall on 0.3, 0.5, 0.5, 0.5
and 0.6 %, reported to roughly 0.1 percentage points, against a total 36-month
change of 0.3. The prediction agrees as closely as the data can resolve; no
finer claim is supportable.

## What this does not do

- Simulation and curve fitting against published data. No wet-lab work.
- The DLVO module (`src/mabstab/dlvo.py`) is scaffolded but not implemented.
  When it is, it will return a **relative** colloidal rate modifier only:
  classical DLVO assumes smooth, evenly charged spheres, and a mAb is a ~10 nm
  Y-shaped molecule with patchy charge whose Debye length at ordinary ionic
  strength is a fraction of its own width.
- SEC under-reports aggregate, and does not resolve LMW fragments here, so the
  monomer fraction used is an upper bound.
- **Nothing here sets a shelf life.** Per ICH Q1 (adopted 17 November 2026,
  superseding ICH Q1A–Q1F and Q5C), accelerated data for biologicals supports
  product understanding; real-time data at the intended storage condition
  establishes shelf life.

## Data

Five CSVs in `data/raw/`, digitized with WebPlotDigitizer from Kuzman et al.
(2021), Fig. 3a. Per-file provenance — panel, axes, and digitizing notes — is in
[`data/README.md`](data/README.md).

Digitizing error was measured rather than assumed: the $t=0$ marker, digitized
four times across two panels, gave 0.313, 0.313, 0.297 and 0.298 %, bounding the
error at about 0.015 percentage points.

## Install

```
python -m venv .venv
.venv\Scripts\activate          # Windows
source .venv/bin/activate       # macOS / Linux
pip install -r requirements.txt
```

## Use

```python
import sys; sys.path.insert(0, "src")
import numpy as np
from mabstab.data import load_series
from mabstab.kinetics import hmw_to_monomer, fit_order_and_rate
from mabstab.arrhenius import fit_activation_energy, prediction_band

files = {5: "05C", 25: "25C", 40: "40C"}
fits = {}
for T_C, tag in files.items():
    t, pct = load_series(f"data/raw/rituximab_sec_agg_{tag}.csv")
    fits[T_C] = fit_order_and_rate(t, hmw_to_monomer(pct), nu_fixed=1.0)

T_K = np.array([278.15, 298.15, 313.15])
k   = np.array([fits[T]["k"]     for T in (5, 25, 40)])
err = np.array([fits[T]["k_err"] for T in (5, 25, 40)])

arr  = fit_activation_energy(T_K, k, err)
band = prediction_band(278.15, T_K, arr["Ea"], arr["Ea_err"], arr["lnA"])

print(f"Ea = {arr['Ea']/1000:.0f} +/- {arr['Ea_err']/1000:.0f} kJ/mol")
print(f"k(5 C) = {float(band['k']):.2e} /month, band x/÷ {float(band['factor']):.1f}")
```

## Repository layout

```
data/raw/          digitized CSVs, never edited by hand
data/README.md     provenance for every file
src/mabstab/       the model
  data.py          CSV loading
  kinetics.py      monomer loss, apparent order, rate constants
  arrhenius.py     activation energy, extrapolation, prediction bands
  dlvo.py          colloidal barrier (scaffolded, not implemented)
tests/             sanity checks and analytical limits
figures/           publication figures, PNG and vector PDF
notebooks/         demo notebook
```

## Status

Kinetics, Arrhenius fitting and validation are complete. The DLVO module, the
`time_to_spec` and `curvature_check` functions, and the test suite are
scaffolded with specifications in their docstrings but not yet implemented.

## References

1. Kuzman, D., Bunc, M., Ravnik, M., Reiter, F., Žagar, L. & Bončina, M.
   Long-term stability predictions of therapeutic monoclonal antibodies in
   solution using Arrhenius-based kinetics. *Scientific Reports* **11**, 20534
   (2021). https://doi.org/10.1038/s41598-021-99875-9
2. ICH Q1, Stability Testing of Drug Substances and Drug Products, adopted
   17 November 2026.
3. Roberts, C. J. Therapeutic protein aggregation: mechanisms, design, and
   control. *Trends in Biotechnology* **32**(7), 372–380 (2014).
   doi:10.1016/j.tibtech.2014.05.005
4. Rohatgi, A. WebPlotDigitizer. https://automeris.io