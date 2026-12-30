# Paired comparison for Figures 8 and 9 and Table 1

These files accompany “Geometric multiscale analysis via nonstationary subdivision schemes”. One seeded fit supplies every network result. Figures 8 and 9 and the middle group of Table 1 use the same 128 ordered points at the center (4,6). The other 1,000 test centers are held out and use the same weights. There is no additional fit or estimate of training variability.

## Replay

Use the saved arrays for a direct reproduction. Run the following commands in an extracted copy of this directory. The reference environment used Python 3.12.16 on Linux, NumPy 2.3.5 and SciPy 1.17.0. The scripts set common numerical thread counts to one. No network download or GPU is needed once the dependencies are installed.

    python -m pip install -r requirements.txt
    python compare.py
    python verify.py
    python figure.py
    python radial.py

The last two commands generate Figures 8 and 9. They use pdfLaTeX with TikZ, standalone and Latin Modern. The PDFs and standalone TeX sources are included. The numerical checks do not depend on TeX. The scripts overwrite derived outputs in the working copy.

For a quick check of the displayed prediction using NumPy alone, run

    python compare.py --csv prediction128.csv

The same command accepts any 128-row CSV with an x,y header, one ordered point per row. The first point is site 0. Do not repeat the first point at the end.

To repeat the fit, run the following in a separate copy before the replay commands. It replaces the weights, prediction and log.

    python train.py
    python export_matlab.py

Two fits in the reference environment yielded identical prediction and center-level CSV files. Last digits and optimization paths may vary across numerical libraries. The archived weights and ordered samples define the reported comparison.

## Data and implementation

- model.npz contains the fitted parameter vector and 1,001 test centers. The first center (4,6) is kept separate from the 1,000 additional centers. prediction128.csv records the corresponding first prediction in uncentered coordinates to double precision.
- training_log.csv records each accepted step, the damping used, any rejected trials and solver status. A positive CG status denotes an inexact update at the iteration limit. Acceptance is based on an actual decrease in the objective.
- results.csv contains the full-grid mean and maximum at each level, in the order trigonometric, frozen, cubic. The block called circle128 is an additional control. Table 1 uses the circle256, prediction_4_6 and 1000_center_average blocks. The extra average of maxima is the arithmetic mean of the per-center maxima.
- paired_per_center.csv contains all three measurements per level and test center, with each method's maximum. It excludes (4,6). The ratios in contrast.csv divide the two center averages. Counts in this file compare the means separately at each center.
- plotted_data.csv contains the unscaled Euclidean norms at the odd sites used in Figure 8. The plot uses a factor of 100 and offsets the stems to avoid overlap. The circle panel subtracts (4,6) from the prediction and the trigonometric coarse approximation.
- radial_data.csv gives centered point coordinates and signed squared-radius residuals for Figure 9. The first two columns of the figure follow the formulas in run_fig9.m and NSP_2D_get_samples.m for the two prescribed perturbations. The last column uses prediction128.csv after subtracting (4,6). The horizontal axis labels use i=1,...,128, with i=1 corresponding to prediction site j=0.
- paired_model.mat and replay_paired.m provide an optional MATLAB check by direct cyclic solves without training or a neural network toolbox. Run replay_paired from this folder. The exported matrices were round-trip checked in Python. The MATLAB routine has not been executed in MATLAB.
- verify.py checks gradients and Gauss–Newton products by directional differences. It tests the initial and held-out split, monotonic decrease of the objective, translation invariance, the clean-circle formula and reproduction. It independently assembles periodic matrices from the original a,b mask formulas and solves them without FFT for all 1,001 test predictions. The largest absolute discrepancy in the reference run was below 3.8e-14.

## Model

The random stream is NumPy default_rng with seed 20261230. We draw 10,000 independent uniform centers in [0,10]^2, initialize four weight matrices in input-to-output order from Glorot uniform distributions with zero biases, and then draw 1,000 test centers from the same distribution. The network maps the two center coordinates to the interleaved coordinates of 128 points on a unit circle sampled counterclockwise from angle zero. Each input and target coordinate is shifted by 5 and divided by 5. The hidden layers have 32, 32 and 16 tanh units with a linear output layer. All 6,032 parameters, including biases, enter the penalty.

The solver minimizes one half of 0.999 times the mean squared normalized coordinate error plus 0.001 times the mean squared parameter value. Each inexact Levenberg–Marquardt step uses conjugate gradients with relative tolerance 1e-6 and at most 25 iterations. Damping begins at 1e-3, increases tenfold after rejection and decreases by a factor of three after acceptance, with a floor of 1e-12. Training stops after 35 accepted full-batch steps.

## Transform and interpretation

Each method starts with exactly the same array, keeps the even phase, solves its own even refinement system on the periodic coarse grid and forms the fine-grid residual. There is no thresholding, padding or index removal. All sites, including the zero even details up to rounding, enter the denominator of the mean. The finest level has 128 points for the network and 256 for the exact circle. Table 1 terminates at four coarse points. Its level index satisfies N = 4 * 2**level, where N counts the sites before the step N to N/2. The finest-to-coarsest order for predictions is 128, 64, 32, 16, 8. The figures that display multiscale details stop at 16 sites. In Figure 8, display levels 1, 2, 3 correspond to N = 32, 64, 128. Extending to coarser levels leaves these results unchanged. The periodic inverse is evaluated by Fourier division. When the grid has four coarse sites, the even taps at offsets -2 and 2 are added at the same site in both direct implementations.

For a single 8-to-4 step on the exact circle, the frozen mean is (1-80*sqrt(2)/123)/2, approximately 0.04009. The value 0.04024 in the table includes the preceding decimations from 256 points. The trigonometric mask reproduces the exact circle in both cases. On the 1,000 extra network predictions, the ratio of frozen to trigonometric averages at N=8 is 7.81049. All 1,000 paired means are smaller with the trigonometric mask at that step.

The frozen variant sets v=1 at every level. The cubic B-spline has even row (1,6,1)/8 and odd row (1,1)/2. This comparison measures the residual of each transform on a common input. The prediction itself is unchanged.

OpenAI Codex (GPT-6) assisted with the development of the computation, plotting code and verification. The numerical calculations use deterministic algorithms given the stored inputs and fitted weights. Neither the numerical arrays nor the plotted coordinates depend on model calls at replay time.
