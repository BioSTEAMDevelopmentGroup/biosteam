---
name: biosteam-process-modeling
description: Build, simulate, and report a BioSTEAM process model (thermo, streams, unit operations, systems, TEA). Use when creating or modifying a flowsheet or biorefinery, reading simulation results, or computing economic indicators such as minimum selling price, NPV, or IRR.
---

# Process modeling with BioSTEAM

Reference tutorials (also in `docs/tutorial/`):
[Getting_started](https://biosteam.readthedocs.io/en/latest/tutorial/Getting_started.html),
[Creating_a_System](https://biosteam.readthedocs.io/en/latest/tutorial/Creating_a_System.html),
[-pipe-_notation](https://biosteam.readthedocs.io/en/latest/tutorial/-pipe-_notation.html),
[Process_specifications](https://biosteam.readthedocs.io/en/latest/tutorial/Process_specifications.html),
[Techno-economic_analysis](https://biosteam.readthedocs.io/en/latest/tutorial/Techno-economic_analysis.html),
[Gotchas](https://biosteam.readthedocs.io/en/latest/tutorial/Gotchas.html).

## Workflow

1. **Set thermo first.** Every stream and unit uses the thermo that was set when it was created.
2. **Create feeds** with flow rates (kmol/hr by default; pass `units='kg/hr'` for mass), temperature `T` (K), pressure `P` (Pa), and `price` (USD/kg).
3. **Create unit operations**, connecting them with streams. `unit-0` is the first outlet of `unit`; `unit.outs[1]` is the second.
4. **Create the system** with `bst.System(ID, path=[...])` or `bst.System.from_units(ID, units)` (recycles are found automatically). Set `operating_hours` (hr/yr) for yearly results.
5. **Simulate** with `system.simulate()`, then inspect results as text (see below).
6. **TEA (optional):** subclass `bst.TEA`, create it with the system, then solve for prices or IRR.

```python
import biosteam as bst
bst.F.set_flowsheet('example_process') # Isolate IDs from other models
bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)

feed = bst.Stream('feed', Water=900, Ethanol=100, units='kg/hr', price=0.05)
recycle = bst.Stream('recycle')
M1 = bst.Mixer('M1', ins=[feed, recycle])
H1 = bst.HXutility('H1', ins=M1-0, T=370) # Heat to 370 K (partially vaporizes)
F1 = bst.Flash('F1', ins=H1-0, outs=['vapor', 'liquid'], P=101325, Q=0) # Adiabatic flash
S1 = bst.Splitter('S1', ins=F1-1, outs=[recycle, 'bottoms'], split=0.2) # 20% of each chemical to outs[0]
F1.vapor.price = 0.8 # Product price [USD/kg]

system = bst.System.from_units('example_sys', [M1, H1, F1, S1], operating_hours=8000)
system.simulate()
print(system.diagram(format='ascii-txt', display=False, edit_labels=False))
```

## Reading results as text

```python
F1.vapor.show(flow='kg/hr', composition=True) # One stream
F1.show()                                       # Unit inlets and outlets
F1.results()                                    # DataFrame: utilities, design results, costs
system.show()                                   # System summary
print(system.get_heating_duty())                # kJ/yr (requires operating_hours)
```

For a complete picture, save a machine-readable report and read `index.md` first:

```python
import os, tempfile
folder = os.path.join(tempfile.mkdtemp(), 'report')
system.save_report(folder, machine_readable=True)
print(open(os.path.join(folder, 'index.md'), encoding='utf-8').read())
F1.save_report(os.path.join(folder, 'flash'), machine_readable=True) # One unit operation
```

The folder has `index.md` (summary metrics and a list of files), `flowsheet.txt` (ASCII diagram with full IDs), `stream_table.csv` (source, sink, phase, T, flow, and composition of every stream), and CSV files for utilities, design requirements, reactions, and costs.

## Process specifications

Use specifications to adjust a variable when a unit runs (for example, to meet a target composition):

```python
@H1.add_specification(run=True) # Run the unit after the specification
def heat_to_boiling_point():
    H1.T = H1.ins[0].bubble_point_at_P().T + 5
system.simulate()
```

For a target that depends on downstream results, use `bst.BoundedNumericalSpecification` or a `System` specification; see the Process_specifications tutorial.

## Techno-economic analysis

`bst.TEA` is abstract: subclasses define fixed operating costs in `_FOC` (and optionally `_DPI`, `_TDC`, `_FCI` for direct, depreciable, and fixed capital).

```python
class SimpleTEA(bst.TEA):
    def _FOC(self, FCI):
        return 0.05 * FCI # Maintenance, labor, insurance, etc. [USD/yr]

tea = SimpleTEA(
    system, IRR=0.10, duration=(2025, 2045), depreciation='MACRS7', 
    income_tax=0.21, operating_days=333, lang_factor=4, 
    construction_schedule=(0.4, 0.6), startup_months=0, startup_FOCfrac=0, 
    startup_VOCfrac=0, startup_salesfrac=0, WC_over_FCI=0.05, 
    finance_interest=0, finance_years=0, finance_fraction=0,
)
print(tea.solve_price(F1.vapor)) # Minimum selling price [USD/kg] at the given IRR
print(tea.NPV, tea.TCI)          # [USD]
tea.show()
```

Global economic settings: `bst.settings.CEPCI` (cost index year), `bst.settings.electricity_price` [USD/kWh], and utility agents (`bst.settings.get_heating_agent('low_pressure_steam')`, `bst.settings.get_cooling_agent('cooling_water')`).

## Existing biorefineries

Complete models are in the `biorefineries` package (`Bioindustrial-Park/`); see the [biorefineries API](https://biosteam.readthedocs.io/en/latest/API/biorefineries/index.html). For example:

```
import biorefineries.cane as cane
br = cane.Biorefinery('S1') # Sugarcane to ethanol
br.sys.show()               # All units, streams, and systems are attributes
```

Loading and simulating a biorefinery is heavy; run one at a time.

## Checklist

- Thermo set before streams; `bst.F.set_flowsheet(...)` used to avoid ID clashes.
- Prices set on feeds and products that affect TEA.
- `system.simulate()` completes without convergence errors (see the `biosteam-convergence` skill).
- Results checked through text outputs (`show`, `results`, machine-readable reports), not only diagrams.
