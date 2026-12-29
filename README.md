# KargerT2

These MATLAB simulations show how compartmental T₂ differences bias water exchange measurements in diffusion MRI and how exchange can mask T₂ differences.

Code accompanying Sune N. Jespersen, *Water exchange and compartmental T₂ in diffusion MRI: exact results and effective parameters of the Kärger model*.

## Quick start

In MATLAB R2022a or later, open the folder containing `run_all.m`. Save your workspace first as the scripts call `clear`.

```matlab
exp7_te_coupling
```

Varying echo time can reverse the kurtosis slope. With a true exchange rate of 4 s⁻¹, the rate inferred from that slope is **4.1 s⁻¹** at a fixed echo time of 100 ms and **−0.9 s⁻¹** when echo time equals diffusion time plus 40 ms.

## Reproduce the paper

Fitting requires Optimization Toolbox. Parallel Computing Toolbox is optional.

```matlab
run_all              % All checks, experiments and figures
```

For individual results, run `verify_model` to check the analytical expressions or `fig_regime_diagram` to plot the exchange and relaxation regimes.

Figures go to `../figs/` as PDFs. `run_all` reuses `../data/cortex_noise.mat` if present. Run `exp5a_cortex_noise_simulation` to regenerate it.

## Model functions

- `km.signalExact` computes the exact narrow-pulse signal for any number of compartments.
- `km.effective` gives mid-echo fractions and transition rates.
- `km.twoComp` evaluates the two-compartment closed forms.

Time is in ms, rates in ms⁻¹, diffusivity in µm²/ms and b-values in ms/µm². Off-diagonal `R(m,n)` gives the rate from `n` to `m`. Columns sum to zero.
