# Star simulator

Run `run_all` in MATLAB from this directory. Tested with R2024b, Image Processing Toolbox and Signal Processing Toolbox. Figures are saved in `output/`.

- Figs. 3–5 use the first cross scan. At fixed θ = 0, the four-point estimate is 1.070630 and the minimum of the two-ratio residual in Fig. 5 is 1.071600.
- Fig. 6 uses the second calibration. Point 13 sets the origin for the other 24 grid points. The RMS is 24.289 µrad at full precision, or 24.292 µrad using 2.453 px × 9.903 µrad/px.
- Fig. 7 uses the third calibration. Matching and QUEST use single-frame centroids before display scaling. The two boresight errors are 11.57 and 11.91 µrad.
