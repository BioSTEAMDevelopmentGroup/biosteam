---
name: biosteam-custom-unit
description: Create or modify a BioSTEAM unit operation (a bst.Unit subclass) with mass and energy balances, design requirements, utilities, and purchase costs. Use when a process needs equipment that BioSTEAM does not provide, or when changing how an existing unit is simulated, designed, or costed.
---

# Creating a unit operation

Reference tutorials (also in `docs/tutorial/`):
[Inheriting_from_Unit](https://biosteam.readthedocs.io/en/latest/tutorial/Inheriting_from_Unit.html),
[Creating_a_Unit](https://biosteam.readthedocs.io/en/latest/tutorial/Creating_a_Unit.html),
[Unit API](https://biosteam.readthedocs.io/en/latest/API/Unit.html).
Before writing a new unit, check whether one exists in `biosteam/units/` (e.g., `bst.Flash`, `bst.HXutility`, `bst.MixTank`, `bst.StorageTank`, `bst.Pump`, `bst.BinaryDistillation`, `bst.MultiStageEquilibrium`) and subclass it if it is close.

## Anatomy of a `bst.Unit` subclass

| Member | Purpose |
| --- | --- |
| `_N_ins`, `_N_outs` | Number of inlets and outlets (default 1 each). |
| `_ins_size_is_fixed`, `_outs_size_is_fixed` | Set to False for a variable number of streams. |
| `_units` | Units of measure of `design_results` items (e.g., `{'Area': 'm^2'}`). |
| `_F_BM_default` | Default bare-module factors by purchase cost item. |
| `auxiliary_unit_names` | Attribute names of auxiliary units (pumps, heat exchangers, ...). |
| `_init(self, ...)` | Parameters of the unit. **Define `_init`, not `__init__`.** |
| `_run(self)` | Mass and energy balances: set the outlet streams from the inlets. |
| `_design(self)` | Design requirements (`self.design_results`), utilities, and number of units in parallel. |
| `_cost(self)` | Itemized purchase costs (`self.baseline_purchase_costs`) and cost factors. |

Utilities are added in `_design` (or `_run`): `self.add_heat_utility(duty, T)` for heating or cooling duty [kJ/hr] at operating temperature T [K], and `self.add_power_utility(power)` for electricity [kW]. Fees and credits for utility streams (e.g., chemicals priced in `bst.stream_prices`) use `self.define_utility(name, stream)`.

## Example: partial boiler

```python
import biosteam as bst
from math import ceil

class Boiler(bst.Unit):
    """
    Partially boil the feed.
    
    Parameters
    ----------
    ins :
        Inlet fluid.
    outs :
        * [0] Vapor product.
        * [1] Liquid product.
    V : float
        Molar vapor fraction.
    P : float
        Operating pressure [Pa].
    
    """
    _N_ins = 1
    _N_outs = 2
    _units = {'Area': 'm^2'}
    
    def _init(self, V, P):
        self.V = V
        self.P = P
    
    def _run(self):
        vapor, liquid = self.outs
        stream = self.feed.copy()
        stream.vle(V=self.V, P=self.P)
        vapor.copy_like(stream['g'])
        liquid.copy_like(stream['l'])
    
    def _design(self):
        T_operation = self.outs[0].T
        duty = self.H_out - self.H_in # [kJ/hr]
        heat_utility = self.add_heat_utility(duty, T_operation)
        dT = heat_utility.inlet_utility_stream.T - T_operation
        U = 8176.699 # Heat transfer coefficient [kJ/hr/m^2/K]
        A = duty / (U * dT)
        N = ceil(A / 743.224) # Maximum area per unit [m^2]
        self.design_results['Area'] = A / N
        self.parallel['Boiler'] = N # Cost of N boilers in parallel
    
    def _cost(self):
        A = self.design_results['Area']
        # Long-tube vertical boiler; Seider et al. (2016), Table 22.32
        self.baseline_purchase_costs['Boiler'] = bst.settings.CEPCI * 3.086 * A ** 0.55
        self.F_BM['Boiler'] = 2.45

bst.F.set_flowsheet('custom_unit_example')
bst.settings.set_thermo(['Water'], cache=True)
B1 = Boiler('B1', ins=bst.Stream('water', Water=300), outs=('steam', 'condensate'), V=0.5, P=101325)
B1.simulate()
B1.show()
print(B1.results())
```

## Costing with the `cost` decorator

For equipment scaled from a reference cost, use `bst.units.decorators.cost` instead of writing `_cost`. The cost is `cost * (S_actual / S) ** n` scaled by the CEPCI ratio; `kW` scales the power requirement and `BM` is the bare-module factor.

```python
from biosteam.units.decorators import cost

@cost('Flow rate', 'Shredder', units='kg/hr', cost=2.5e6, CE=567.3,
      n=0.6, S=500e3, kW=3000, BM=1.39)
class Shredder(bst.Unit): 
    pass # Without `_run`, the single outlet copies the single inlet

shredder = Shredder('shredder', ins=bst.Stream('slurry', Water=1e5, units='kg/hr'))
shredder.simulate()
print(shredder.results())
```

When combining the decorator with an existing unit, call `self._decorated_design()` in `_design` and `self._decorated_cost()` in `_cost` after `super()` calls.

## Auxiliary units

Compose units from existing ones with `self.auxiliary(name, cls, ins=..., outs=..., **kwargs)` in `_init`, list the names in `auxiliary_unit_names`, and call each auxiliary's `_run`, `_design`, and `_cost` from the parent's methods (see the HeatedTank example in the Inheriting_from_Unit tutorial). Their utilities and costs are included in the parent's results.

## Checklist

- Mass is conserved: compare `unit.mol_in` and `unit.mol_out` (or `unit.F_mass_in`, `unit.F_mass_out`) unless reactions are modeled.
- Every `design_results` item has units in `_units`; every purchase cost item has a bare-module factor.
- NumPy-style docstring listing inlets and outlets by index and all `_init` parameters.
- A doctest or test that checks stream results and `unit.results()`; inspect results as text with `unit.show()`, `unit.results()`, or `unit.save_report(machine_readable=True)`.
- New tests go in `tests/` and are called from the module's `if __name__ == '__main__':` block.
