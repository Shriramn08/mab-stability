# mAb Formulation Stability Predictor

Predicting monoclonal antibody aggregation and shelf life from accelerated
stability data, and showing where that prediction stops being trustworthy.

> Status: in progress. Sections marked TODO are not done yet.

## What this does

Takes %HMW (high molecular weight species, by SE-HPLC) against time at several
temperatures, and returns:

- an apparent reaction order and a rate constant at each temperature
- an Arrhenius activation energy with its uncertainty
- an extrapolated rate at 5 C storage, with a confidence band
- a predicted time to the %HMW specification limit
- a sensitivity analysis showing how the prediction degrades with extrapolation
  distance, including the curved-Arrhenius failure mode

A simplified DLVO treatment maps formulation conditions (pH relative to pI,
ionic strength via the Debye length) onto a relative colloidal rate modifier.

## What this does not do

- Simulation and curve fitting against published data. No wet lab work.
- DLVO here treats the antibody as a smooth, evenly charged sphere. A real mAb
  is about 10 nm, Y-shaped, flexible and charged in patches. The module gives
  direction and rough size, not an absolute rate constant.
- A fitted apparent order is a diagnostic, not a count of molecules.
- Per ICH Q1 (adopted 17 November 2026, superseding ICH Q1A-Q1F and Q5C),
  accelerated data supports a shelf life claim; real-time data at the intended
  storage condition establishes it. Nothing here sets a shelf life.

## Install

    python -m venv .venv
    source .venv/Scripts/activate
    pip install -r requirements.txt

## Use

TODO

## Data

Digitized from figures in open-access papers. See data/README.md for the source
of every file, including figure panel and DOI.

## Results

TODO

## References

TODO
