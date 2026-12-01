---
name: biosteam-convergence
description: Diagnose and fix convergence problems in BioSTEAM systems (recycle loops that do not converge, inaccurate recycle results, process specifications that need upstream units, and phase equilibrium or energy balance failures). Use when System.simulate raises a convergence error, warns about high convergence error, or gives results that change between simulations.
---

# Recycle convergence

Reference tutorial (also in `docs/tutorial/`):
[Convergence](https://biosteam.readthedocs.io/en/latest/tutorial/Convergence.html);
see also [Process_specifications](https://biosteam.readthedocs.io/en/latest/tutorial/Process_specifications.html).

## How systems converge

A `bst.System` solves recycle streams iteratively (algorithm 'Sequential modular' with the 'Aitken' method by default). A recycle is converged when the change in each component's molar flow is below **either** the absolute (`System.default_molar_tolerance`, 1 kmol/hr) or the relative (`System.default_relative_molar_tolerance`, 1%) tolerance, and the temperature change is below its tolerances. With `System.strict_convergence = True` (default), a system that reaches `maxiter` (`System.default_maxiter`, 200) raises an error.

## Diagnose

1. Read the error or `system.show()`: it reports the highest convergence error by component in the recycle stream and the number of loops.
2. Inspect the loop as text: `print(system.diagram(format='ascii-txt', display=False, edit_labels=False))`; recycles are in `system.get_all_recycles()`.
3. Check each unit in the loop for problems that are not numerical: missing or zero feeds, splits that send everything back, reactions that accumulate a chemical with no outlet (a component with no exit grows every iteration), or specifications that fight each other.
4. Debug a unit in isolation: set its inlets, call `unit.simulate()`, and check `unit.show()` and mass balances (`unit.mol_in`, `unit.mol_out`).

## Fix

```python
import biosteam as bst
bst.F.set_flowsheet('convergence_example')
bst.settings.set_thermo(['Water'], cache=True)
feed = bst.Stream('feed', Water=1)
recycle = bst.Stream('recycle')
M1 = bst.Mixer('M1', ins=[feed, recycle])
F1 = bst.Flash('F1', ins=M1-0, outs=['vapor', 'liquid'], Q=feed.Hvap, P=101325)
S1 = bst.Splitter('S1', ins=F1-1, outs=[recycle, 'product'], split=0.1)
system = bst.System.from_units('sys', [M1, F1, S1])

# Tighter tolerances for small flows (defaults are sized for industrial flows)
system.set_tolerance(mol=1e-9, rmol=1e-9, maxiter=300)
system.simulate()
system.show()

# Try another solver; list(bst.System.available_methods) shows all options
system.set_tolerance(method='wegstein')
system.empty_recycles() # Restart from empty recycle streams
system.simulate()
```

Other options, roughly in order of preference:

- **Better initial guesses**: set recycle stream flows to reasonable values (or `system.empty_recycles()` to restart) before simulating.
- **Process specifications that change upstream feeds**: rerun the affected units inside the specification, or (as a last resort) set `system.N_runs = 2`.
- **Phenomena-oriented algorithms** for tightly coupled separations: `system.set_tolerance(algorithm='Phenomena based')`; compare results with the default algorithm.
- **Thermodynamics**: phase equilibrium failures may need a different property package (e.g., `ideal=True` for nonpolar mixtures, an equation of state such as `bst.SRKMixture` at high pressure); see the Thermodynamics tutorials.
- **Tracking**: `system.track_convergence(True)` records convergence variables for analysis.

Avoid loosening tolerances to make an error disappear; report the remaining convergence error if results are used.

## Checklist

- The recycle is physically reasonable (every component has an exit).
- `system.simulate()` converges from empty recycles with the final settings.
- Results are insensitive to tighter tolerances (resimulate with smaller `mol`/`rmol` and compare key indicators).
- Overall mass balance closes: compare total feed and product mass flows (`sum(i.F_mass for i in system.feeds)` and `sum(i.F_mass for i in system.products)`), accounting for reactions.
