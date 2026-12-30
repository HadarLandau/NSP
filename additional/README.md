# Numerical supplement

This directory accompanies Supplementary Tables S1–S3 of “Geometric multiscale analysis via nonstationary subdivision schemes”. The checks reuse the Figure 7 sampling model and mask formulas of the main paper. They run independently of the network example.

## Reproducing the checks

Use a copy of the folder. The script writes CSV files with the same names as the recorded outputs. The CPU measurements depend on the machine, software, and system load.

    python -m pip install -r requirements.txt
    python referee_checks.py
    python arc_ranking.py

The tables in the numerical supplement use the archived CSV values. A Python 3.12 environment was used. The file environment.txt records the environment for the original run. The numerical scripts set common thread counts to one before importing NumPy.

## Contents

- compare.py contains the masks and full-period Fourier inverse used for Table 1 in the main paper.
- referee_checks.py implements the supplementary experiments and diagnostics.
- localization.csv contains the energy shares behind Table S1. The full period is used. Reported shares are fractions. Multiply by 100 for percentages. Samples are indexed from 1 in the paper, with the first sample treated as site 0 for decimation. The finest prescribed quarter is 65 through 128. The fitted circle uses all points and the radial residual, separately from the pyramid. The effects of added noise are conditional on a single input shape. The two noise strengths use scaled versions of the same independent normal draws, with the same perturbations across all methods.
- arc_ranking.py produces arc_ranking.csv for Table S1, using the same draws as localization.csv. On the finest grid, one-based sites 2, 4, ..., 256 correspond to odd sites in zero-based numbering. For each method the scores are the norms of the residuals at these 128 sites. Of these, 32 are in the prescribed quarter and 96 are outside. The script computes the AUC within each realization, checks it independently by pairwise comparison and then averages across realizations. It reports fractions on the scale from zero to one.
- truncation.csv contains the three methods and four thresholds for Table S2. Filtering uses the finite centered taps to compute the convolutional residual and wraparound convolution on the actual grids for the transforms. All reconstruction errors use the maximum Euclidean error over the finest sites.
- cpu.csv gives process CPU time in microseconds, including the 25th and 75th percentiles of nine batch averages and the tap counts. Setup and analysis are measured separately. The original MATLAB implementation and the exact Fourier calculation have different operation counts. The timings refer to the direct Python implementation only.
- legacy_geometry.csv provides a separate reconstruction of the sample-selection rules for the older plots. It uses five repeats, takes the central period and removes 11 sites per side for Figures 4 through 6. Figure 7 uses the whole central period. These calculations use the simplified masks and Python arithmetic. Last digits can differ from MATLAB, particularly for zero residuals. They are excluded from Tables S1 to S3.

OpenAI Codex (GPT-6, OpenAI) assisted with writing and checking code and preparing this document. No call to an AI model is involved in computing the arrays or timings.
