# Geometric multiscale analysis via nonstationary subdivision schemes

**Hadar Landau, Wael Mattar and Nir Sharon** · [Paper on arXiv](https://arxiv.org/abs/2507.09668)

This repository contains the MATLAB and Python code for the numerical experiments in the revised paper and its supplement. The pyramid transform represents an ordered sequence of points by a coarse approximation and detail coefficients at successive scales. The experiments compare a level-dependent trigonometric scheme with two stationary schemes and examine how the details respond to geometric perturbations.

## Find a figure or table

The numbering below follows the revised manuscript. **Use [paired/](paired/README.md) for Figures 8 and 9 and Table 1.** All three use the same fitted network. The earlier MATLAB network experiments remain in [src/](src/) for readers of previous versions.

| Result | Experiment | Run | Saved results |
| --- | --- | --- | --- |
| Figure 1 | Pyramid diagram | Drawn in the manuscript | No numerical data |
| Figures 2–3 | Decimation filters and circle refinement | [run_fig2.m](src/run_fig2.m), [run_fig3.m](src/run_fig3.m) | MATLAB plots |
| Figures 4–7 | A unit circle, oscillatory perturbations and a perturbed arc | [run_fig4.m](src/run_fig4.m), [run_fig5.m](src/run_fig5.m), [run_fig6.m](src/run_fig6.m), [run_fig7.m](src/run_fig7.m) | MATLAB plots |
| Figure 8 | Multiscale details of a network prediction | [figure.py](paired/figure.py) | [Plot](paired/paired_prediction.pdf) · [Data](paired/plotted_data.csv) |
| Figure 9 | Radial errors for two perturbations and the same prediction | [radial.py](paired/radial.py) | [Plot](paired/radial.pdf) · [Data](paired/radial_data.csv) |
| Table 1 | Trigonometric, frozen and cubic B-spline masks | [compare.py](paired/compare.py) | [Means and maxima](paired/results.csv) · [Ratios](paired/contrast.csv) |
| Table S1 | Localization on the perturbed arc of Figure 7 | [referee_checks.py](additional/referee_checks.py), [arc_ranking.py](additional/arc_ranking.py) | [Energy shares](additional/localization.csv) · [ROC AUC](additional/arc_ranking.csv) |
| Table S2 | Filter truncation and reconstruction errors | [referee_checks.py](additional/referee_checks.py) | [Errors and filter lengths](additional/truncation.csv) |
| Table S3 | Filter construction and analysis times | [referee_checks.py](additional/referee_checks.py) | [CPU times](additional/cpu.csv) · [Environment](additional/environment.txt) |

## Reproduce the Python results

Start in the repository root. Use a working copy because the scripts overwrite derived files, including the recorded CPU timings. The reference environment used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 on Linux. Both Python directories use the same dependencies.

```sh
python -m pip install -r paired/requirements.txt
python paired/compare.py
python paired/verify.py
python additional/referee_checks.py
python additional/arc_ranking.py
```

The network comparison uses [saved weights and test centers](paired/model.npz), so no training or GPU is needed. The supplementary experiments run independently of the network. CPU times vary by machine and system load.

**Check Table 1.** In [results.csv](paired/results.csv), the three blocks in the paper correspond to `circle256`, `prediction_4_6` and `1000_center_average`. The additional `circle128` rows provide a consistency check. At the step from 8 to 4 sites, the ratio of the frozen mean to the trigonometric mean over the 1,000 test centers is approximately 7.81. The column `N` counts sites before decimation.

### Redraw Figures 8 and 9

The two PDFs are included. To regenerate them, install pdfLaTeX with TikZ, the standalone class and Latin Modern, then run the following commands from the repository root.

```sh
python paired/figure.py
python paired/radial.py
```

Both figures use the same [128 ordered points](paired/prediction128.csv) predicted for the center (4, 6). See the [network experiment instructions](paired/README.md) for optional retraining and an independent MATLAB check. The [supplement instructions](additional/README.md) describe the noise realizations, localization measures, thresholds and timing protocol.

## Reproduce Figures 2–7 in MATLAB

The original MATLAB experiments were developed on Linux with MATLAB R2024b Update 4. From the repository root, add the source directory to the MATLAB path and run the script for the desired figure. For example, the following commands reproduce the perturbed circle in Figure 7.

```matlab
addpath('src')
run_fig7
```

The original network scripts `run_fig8.m`, `run_fig9.m` and `run_fig10.m` use the Deep Learning Toolbox R2024b. They correspond to earlier experiments, including a separate 32-point model. The revised paper uses one 128-point model throughout.

## Citation and license

If you use this code, please cite Hadar Landau, Wael Mattar and Nir Sharon, [*Geometric multiscale analysis via nonstationary subdivision schemes*](https://arxiv.org/abs/2507.09668), arXiv:2507.09668.

The code is distributed under the [Apache License 2.0](LICENSE).
