# AGENTS.md

Guidance for AI coding agents (Claude, Codex, Gemini, Copilot, Cursor, and others) working in the BioSTEAM repository.

## What BioSTEAM is

BioSTEAM is an open-source Python platform for the design, simulation, techno-economic analysis (TEA), and life-cycle assessment (LCA) of chemical processes. A model is built from:

- **Thermo** (`bst.settings.set_thermo`): the chemicals and property packages used by all streams.
- **Streams** (`bst.Stream`): material flows with temperature, pressure, phase, and price.
- **Unit operations** (`bst.Unit` subclasses such as `bst.Mixer`, `bst.Flash`, `bst.HXutility`): mass and energy balances (`_run`), design (`_design`), and purchase costs (`_cost`).
- **Systems** (`bst.System`): the network of units, solved by converging recycle streams.
- **TEA** (`bst.TEA` subclasses): cash flow analysis (NPV, IRR, minimum selling price).
- **Models** (`bst.Model`): uncertainty and sensitivity analyses over parameters and indicators.

## Repository layout

| Path | Contents |
| --- | --- |
| `biosteam/` | The `biosteam` package (units, systems, TEA, evaluation, reports, ASCII and graphviz diagrams). |
| `thermosteam/` | Git submodule: the thermodynamic engine (`Chemical`, `Stream`, `Thermo`, equilibrium, reactions). |
| `Bioindustrial-Park/` | Git submodule: the `biorefineries` package with complete biorefinery models (`biorefineries.cane`, `biorefineries.cornstover`, ...). |
| `How2STEAM/` | Git submodule: workshop notebooks and exercises. |
| `hensmith/` | Git submodule: heat exchanger network synthesis. |
| `docs/` | Sphinx sources of the online documentation (tutorial notebooks in `docs/tutorial/`, API pages in `docs/API/`). |
| `tests/` | Test modules (`test_*.py`). Doctests in `biosteam/` and notebooks are also tested. |

Submodules may have uncommitted work of their own; do not modify them unless the task is about them.

## Documentation

The online documentation covers biosteam, thermosteam, and the Bioindustrial-Park biorefineries:

- Home: https://biosteam.readthedocs.io/en/latest/
- Tutorials: `https://biosteam.readthedocs.io/en/latest/tutorial/<Name>.html`, where `<Name>` is a notebook name in `docs/tutorial/`. Most useful:
  - [Getting_started](https://biosteam.readthedocs.io/en/latest/tutorial/Getting_started.html), [Creating_a_System](https://biosteam.readthedocs.io/en/latest/tutorial/Creating_a_System.html), [Gotchas](https://biosteam.readthedocs.io/en/latest/tutorial/Gotchas.html)
  - [Inheriting_from_Unit](https://biosteam.readthedocs.io/en/latest/tutorial/Inheriting_from_Unit.html), [Process_specifications](https://biosteam.readthedocs.io/en/latest/tutorial/Process_specifications.html), [Convergence](https://biosteam.readthedocs.io/en/latest/tutorial/Convergence.html)
  - [Techno-economic_analysis](https://biosteam.readthedocs.io/en/latest/tutorial/Techno-economic_analysis.html), [Uncertainty_and_sensitivity](https://biosteam.readthedocs.io/en/latest/tutorial/Uncertainty_and_sensitivity.html), [Life_cycle_assessment](https://biosteam.readthedocs.io/en/latest/tutorial/Life_cycle_assessment.html)
  - Thermodynamics: [Thermodynamics](https://biosteam.readthedocs.io/en/latest/tutorial/Thermodynamics.html), [Phase_equilibrium](https://biosteam.readthedocs.io/en/latest/tutorial/Phase_equilibrium.html), [Stoichiometric_reactions](https://biosteam.readthedocs.io/en/latest/tutorial/Stoichiometric_reactions.html)
- API: https://biosteam.readthedocs.io/en/latest/API/index.html (thermosteam classes under `API/thermosteam/`, biorefineries under `API/biorefineries/`).

The same content is available locally: notebooks in `docs/tutorial/`, API pages in `docs/API/`, and docstrings in the source. Prefer the local copy when it may be newer than the published documentation.

## Setup

```
git submodule update --init
pip install -e thermosteam -e . -e Bioindustrial-Park
pip install -r requirements_test.txt
```

## Running code and tests

- Simulations of complete biorefineries are CPU and memory intensive. **Run one heavy Python process at a time**; do not launch several biorefinery simulations or test suites in parallel.
- `pytest.ini` runs doctests and notebooks (`--doctest-modules --nbval`) in addition to test modules. Run only what is relevant:
  - One test module: `python -m pytest tests/test_system_coverage.py -q`
  - Doctests of one module: `python -m pytest --doctest-modules biosteam/_system.py -q`
  - One test: `python -m pytest tests/test_unit.py -q -k test_unit_save_report`
- Numeric outputs in doctests and notebooks drift as models and data change. When an output changes for an expected reason, update the expected output directly instead of rerunning the whole suite.

## Conventions

- **Test modules run all of their tests**: every `tests/test_*.py` module ends with an `if __name__ == '__main__':` block that calls each test function. Do not use pytest-only fixtures in these modules; build the objects inside each test.
- In tests, isolate flowsheets with `bst.F.set_flowsheet('<unique name>')` and set thermo with `bst.settings.set_thermo([...], cache=True)`.
- Use NumPy-style docstrings. Document new parameters and behavior; doctests are the preferred tests for unit operations.
- Subclasses of `bst.Unit` define `_init` (not `__init__`) for their parameters, and `_run`, `_design`, and `_cost` for simulation, design, and costing.
- Keep thermodynamic models separate: do not merge different models (for example, UNIFAC and modified UNIFAC) into shared kernels or shared object creation.
- Keep the copyright header at the top of each module.

## Inspecting results as text

Graphviz diagrams and xlsx reports are hard for agents to read. Use the text-based outputs instead:

- `system.save_report('report', machine_readable=True)` saves a folder with `index.md` (summary and list of files), `flowsheet.txt` (ASCII diagram with full IDs), and one CSV file per table (stream table, utilities, design requirements, costs, ...). Read `index.md` first.
- `unit.save_report(machine_readable=True)` does the same for a single unit operation.
- `system.diagram(format='ascii-txt', display=False, edit_labels=False)` returns the ASCII flowsheet as text with full unit and stream IDs.
- `system.show()`, `unit.show()`, `stream.show()` print summaries; `unit.results()` returns a DataFrame of utilities, design results, and costs.

## Gotchas

- Set thermo (`bst.settings.set_thermo`) before creating streams or units; streams keep the thermo they were created with.
- IDs are registered in the current flowsheet (`bst.main_flowsheet`); creating an object with an existing ID replaces the old one (with a warning).
- Systems raise errors when recycles do not converge (`System.strict_convergence`). See the `biosteam-convergence` skill.
- Default prices and economic settings (`bst.settings.CEPCI`, `bst.settings.electricity_price`, utility agent prices) are global; set them explicitly in models that depend on them.

## Skills

Task-specific instructions are in `.agents/skills/` (SKILL.md format). **Before starting a task that matches one of these skills, read its SKILL.md file and follow it**, even if your tool does not load skills automatically:

| Skill file | Use when |
| --- | --- |
| `.agents/skills/biosteam-process-modeling/SKILL.md` | Creating or modifying a flowsheet or biorefinery, reading simulation results, or computing economic indicators (minimum selling price, NPV, IRR). |
| `.agents/skills/biosteam-custom-unit/SKILL.md` | Creating a unit operation (`bst.Unit` subclass) or changing how a unit is simulated, designed, or costed. |
| `.agents/skills/biosteam-uncertainty-analysis/SKILL.md` | Analyzing how results vary with assumptions, which parameters matter most, or evaluating scenarios with `bst.Model`. |
| `.agents/skills/biosteam-convergence/SKILL.md` | A system raises a convergence error, warns about high convergence error, or gives results that change between simulations. |
