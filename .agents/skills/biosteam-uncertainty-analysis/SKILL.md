---
name: biosteam-uncertainty-analysis
description: Run uncertainty and sensitivity analyses of a BioSTEAM system with bst.Model (parameters with distributions, indicators, Monte Carlo sampling, Spearman correlations, single-point sensitivity). Use when asked how results vary with assumptions, which parameters matter most, or to evaluate scenarios.
---

# Uncertainty and sensitivity analysis

Reference tutorial (also in `docs/tutorial/`):
[Uncertainty_and_sensitivity](https://biosteam.readthedocs.io/en/latest/tutorial/Uncertainty_and_sensitivity.html);
API: [evaluation](https://biosteam.readthedocs.io/en/latest/API/evaluation/index.html).

## Workflow

1. Build and simulate the system (and TEA, if economic indicators are needed).
2. Create `model = bst.Model(system)`.
3. Register **indicators** (outputs) with `@model.indicator(units=...)` (`model.metric` is an alias).
4. Register **parameters** (inputs) with `@model.parameter(...)`: a setter function plus `bounds`, `baseline`, `distribution` ('uniform', 'triangular', or a chaospy distribution), `units`, and `element`. Pass `coupled=True` when the parameter changes mass or energy balances (so the system is resimulated).
5. Check the baseline with `model(model.get_baseline_scenario())`.
6. Sample (`model.sample(N, rule='L')` for Latin hypercube), load samples (`model.load_samples(samples, sort=True)`), and `model.evaluate()`. Results are in `model.table` (a DataFrame).
7. Analyze: `model.spearman_r()` (rank correlations), `model.single_point_sensitivity()`, and plots in `bst.plots`.

Each sample is a full system simulation, so evaluations can be slow for complete biorefineries: start with a small `N`, use `notify=` to monitor progress, use `file=` and `autosave=` to save intermediate results, and run one evaluation at a time.

## Example

```python
import biosteam as bst
import numpy as np
bst.F.set_flowsheet('uncertainty_example')
bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
feed = bst.Stream('feed', Water=900, Ethanol=100, units='kg/hr', price=0.05)
H1 = bst.HXutility('H1', ins=feed, T=370) # Between bubble (364 K) and dew (372 K) points
F1 = bst.Flash('F1', ins=H1-0, outs=['vapor', 'liquid'], P=101325, Q=0)
system = bst.System('sys', path=[H1, F1], operating_hours=8000)
system.simulate()

model = bst.Model(system)

@model.indicator(units='kg/hr')
def ethanol_recovered(): 
    return F1.vapor.imass['Ethanol']

@model.indicator(units='USD/yr')
def utility_cost(): 
    return system.utility_cost

@model.parameter(element=H1, units='K', bounds=(366, 374), distribution='uniform', coupled=True)
def set_heater_temperature(T):
    H1.T = T

@model.parameter(element=feed, units='USD/kg', bounds=(0.04, 0.06), baseline=0.05, distribution='triangular')
def set_feed_price(price):
    feed.price = price

print(model(model.get_baseline_scenario()))  # Indicators at baseline
np.random.seed(1234)                         # Reproducible samples
samples = model.sample(N=20, rule='L')
model.load_samples(samples, sort=True)
model.evaluate()
print(model.table.describe())                # Parameters and indicators of all samples
rho, p = model.spearman_r()                  # Spearman's rank correlation (and p-values)
print(rho)
```

## Interpreting results

- `model.table` columns are a MultiIndex of (element, name with units); use `indicator.index` (e.g., `ethanol_recovered.index`) to select a column.
- Spearman's rho near ±1 means the indicator rises (falls) consistently with the parameter; parameters with |rho| below ~0.1 have little influence.
- Failed simulations give NaN indicators; set `model.exception_hook = 'raise'` while debugging to see the error, or `'warn'` to continue.
- To compare scenarios, deactivate parameters (`set_heater_temperature.active = False`), set them to fixed values, and evaluate again.

## Checklist

- Every parameter setter changes the model (verify by evaluating a sample at the bounds).
- `coupled=True` on parameters that affect mass or energy balances; uncoupled parameters (e.g., prices) do not resimulate the system.
- Indicators return floats with units given; baseline indicators match a regular simulation.
- Sample size reported and justified (e.g., convergence of mean and percentiles with increasing N).
