# Data provenance

Every file in raw/ is digitized from a figure in a published paper. Nothing here
is measured, simulated, or edited by hand after digitizing.

Tool: WebPlotDigitizer (https://automeris.io), AGPL v3, runs in the browser.

| File | Paper | DOI | Figure | What was read off | Notes |
|---|---|---|---|---|---|
| _example.csv_ | _Author, 2021_ | _10.xxxx/xxxxx_ | _Fig 3a_ | _% aggregate by SEC vs time, 25 C_ | _axes linear_ |

## Digitizing checklist

1. Screenshot the panel at the largest size the PDF allows.
2. Calibrate on two known points per axis, using gridlines or tick labels.
3. Note whether either axis is logarithmic before clicking any data.
4. Export CSV into raw/, named for what it is.
5. Add the row above.
6. Re-plot the CSV against the original figure before using it. Digitizing
   errors are silent and survive into the final number.
