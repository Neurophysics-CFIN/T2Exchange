# Kärger model with compartmental T2 differences: MATLAB code

Code for all numerical results and figures of

> S. N. Jespersen, *Kärger model with compartmental T2 differences: exact results and effective models* (manuscript in preparation).

## Run

```matlab
run_all                 % checks, all experiments and all figures
```

Each script also runs on its own from this folder. Figures go to `../figs` (PDF), simulation results to `../data`. The noise simulation takes most of the time (about a minute with 10 parallel workers) and is skipped when `../data/cortex_noise.mat` exists; delete that file to repeat it.

Requires the Optimization Toolbox (`lsqnonlin`) and MATLAB R2022a or newer. The Parallel Computing Toolbox is optional. Tested in R2026b.

## Scripts

One script per row of the table of numerical experiments in Methods. Each prints the computed values next to those quoted in the paper, marked `ok` or `DIFFERS`.

| Script | Content | Output | LaTeX label |
|---|---|---|---|
| `verify_model` | every closed form and the simulator against direct evaluation | printed | `sec:tools` |
| `fig_pulse_sequence` | timing schematic | `Figure-1.pdf` | `fig:pulse` |
| `exp1_effective_model` | two compartments, nine parameter sets of Jensen (2026) | table, `fig2_accuracy.pdf` | `tab:jensen`, `fig:accuracy` |
| `exp2_parameter_dependence` | closed forms versus exchange rate, fractions, echo time | `fig1_bias.pdf` | `fig:bias` |
| `fig_regime_diagram` | where the slow-exchange, fast-exchange and long-echo limits hold, with the cases of experiments 1, 5 and 6 | `fig7_regimes.pdf` | `fig:regimes` |
| `exp3_three_compartments` | direction dependence | `fig3_three_pool.pdf` | `fig:three` |
| `exp4_smex_single_te` | relaxation-free SMEX fits, narrow pulses | `smex-diffusion-times.pdf` | `fig:smex` |
| `exp5a_cortex_noise_simulation` | noise propagation, cortical protocol | `cortex_noise.mat` | |
| `exp5b_cortex` | noise-free fits, slow-exchange variant, figure | `fig4_tenexi.pdf` | `fig:tenexi` |
| `exp6_white_matter` | no-exchange multi-echo fits to signals with exchange | `fig5_teddi.pdf` | `fig:teddi` |
| `exp7_te_coupling` | echo time coupled to diffusion time | `fig6_te_coupling.pdf` | `fig:tecoupling` |

File names match those in `main.tex`, not the order of the figures.

## Functions

| Package | Content |
|---|---|
| `+km` | the model: exact signals and cumulants, effective parameters, closed forms, SMEX and white-matter signals |
| `+fitting` | bounded least squares with several starting points, Rician mean, SMEX fit for the cortical protocol |
| `+protocol` | the two published acquisition protocols |
| `+plots` | figure formatting (`paperFig`, modelled on `viz.pubFig`), panel titles, colours, box plots, export |
| `+util` | project folders, comparison with quoted values |

Good places to start reading: `km.signalExact` (the exact signal), `km.effective` (effective fractions and rates for any number of compartments) and `km.twoComp` (closed forms for two).

## Conventions

- Units: ms, um^2/ms, ms/um^2. Rates are in 1/ms in the code and in 1/s when printed or plotted.
- `R(m,n)` is the rate from compartment `n` to `m`; columns sum to zero.
- Signals are 1 at `te = 0` and `b = 0`. `km.smex` instead returns the signal divided by the `b = 0` signal at the same echo time.
- In SMEX, compartment 1 is the neurites; `f_e = 1 - f_n`.
- Labels such as `eq:Rapp` in the comments are the equation labels in `main.tex`.
