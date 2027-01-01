# Nuclide Decay: educational inventory estimate

This prototype estimates a nuclide inventory and nuclear energy release for a
user-specified nuclide mixture and prescribed neutron spectrum. It models two
stages: irradiation (neutron-induced reactions and radioactive decay), followed
by decay-only cooling. It does **not** calculate a neutron field and is not a
reactor simulator, operating tool, prediction for plant operation, or safety
analysis.

The result is one deterministic, first-pass educational estimate based only on
the pathways and values present in the selected dataset. Missing or unusable
pathways appear in `data_gaps` as not modeled due to missing data; they are not
interpreted as physically impossible. The included data are synthetic test
values, not evaluated nuclear data and must not be used for physical estimates.

## Run

Requires Python 3. No third-party packages are used.

```sh
python3 nuclide_decay.py --input examples/input.json --dataset examples/dataset.json
python3 -m unittest discover -s tests -v
```

The CLI writes `flowcharts.md` next to `nuclide_decay.py`, replacing any
existing file. Open it on GitHub to render the two Mermaid diagrams. It
reports data gaps on standard error and returns exit status 2 for invalid
input, calculation failures, or file errors. `examples/expected_output.json`
records the complete Python API result for the bundled example.
Malformed UTF-8 and duplicate JSON object keys are rejected.

## Input specification

Inputs are UTF-8 JSON objects. All durations use seconds. `sample_mass_g` must
be positive. `mixture` must contain one or more distinct nuclide identifiers
with nonnegative `mass_fraction` values that sum to one within `1e-6`. Mixture
entries are **specific nuclides on a mass basis**, not elements; elemental
isotope abundances are never inferred.

`neutron_spectrum` is required and uses absolute, bin-integrated flux, not a
normalized shape. Each entry has a strictly increasing, positive representative
`energy_mev` and nonnegative `flux_n_cm2_s` in that energy bin. Flux has units
of neutrons per cm² per second. At least one energy bin is required; zero-flux
bins are permitted. Reaction cross sections are in barns and are linearly
interpolated at these energies only within their tabulated range. There is no
extrapolation.

Example input:

```json
{
  "sample_mass_g": 10.0,
  "mixture": [
    {"nuclide": "U-235", "mass_fraction": 0.05},
    {"nuclide": "U-238", "mass_fraction": 0.95}
  ],
  "neutron_spectrum": [
    {"energy_mev": 0.0253, "flux_n_cm2_s": 1e24}
  ],
  "irradiation_duration_s": 1.0,
  "cooling_duration_s": 2.0
}
```

Fractions, durations, fluxes, cross sections, yields, branches, masses, and
energies must be finite and nonnegative (sample mass, atomic mass, and spectrum
energy must be positive). Invalid or ambiguous inputs are rejected rather than
silently changed.

## Dataset specification

The dataset JSON has a string `name`, string `version`, and a `nuclides` array.
Each nuclide record contains:

- `id`: unique nuclide identifier; `atomic_mass_u`: positive atomic mass in u.
- `half_life_s`: positive half-life in seconds or `null` for a stable nuclide.
- `decay_data_available`: boolean; `decay_modes`: array of
  `{type, branch_fraction, products, energy_mev}` records. `type` is a
  required nonempty string such as `alpha` or `beta`; existing datasets must
  add it to every decay mode. Decay branches must sum to
  one for a radioactive nuclide when decay data are available. An empty
  `products` array represents an untracked sink.
- `reaction_data_available`: boolean; `reactions`: array of records with a
  `channel`, `cross_section_barns` table (`energy_mev`, `sigma_barns` points),
  `products`, and optional `energy_mev`.
- Each product is `{nuclide, yield}`, where yield is the number of product
  nuclides per pathway event. Each optional pathway `energy_mev` is the
  dataset-supplied energy released per event.

Available decay modes are first-order pathways. A reaction rate is the sum over
input bins of flux × interpolated cross section, with 1 barn = 1e-24 cm².
Pathways with unsupported cross-section energy ranges, unavailable decay or
reaction records, unrecognized products, or missing energy are listed in
`data_gaps`. Missing energy does not disable inventory production, but makes
the corresponding stage energy summary incomplete. A pathway with an unknown
positive-yield product is omitted as a whole, so it does not consume its parent
or add an energy contribution.

## Results and conventions

The first flowchart shows irradiation, including both reactions and decay; the
second shows decay during cooling. Each nuclide appears once per chart, with
its total mass in grams at the end of that stage, including contributions from
all pathways. Arrows are labeled with the process and percentage of parent
atoms that underwent it during that stage. The denominator is all parent
atoms available during the stage: its starting inventory plus all atoms
produced during the stage, including recycled atoms and product yields. A
zero denominator is shown as `N/A`. The same event percentage appears on
every product arrow for a multi-product pathway; the arrow also shows that
product's yield per event. Product-free pathways lead to untracked sinks.

The `calculate(input_data, dataset)` Python API continues to return detailed
inventories in atoms, moles, and grams, elapsed times, both Mermaid flowcharts,
modeled pathway rates, energy contributions and event counts by pathway and
stage, energy totals, dataset name/version, assumptions, and data gaps.
`flowchart` remains an alias for the irradiation chart. No supported pathways
or small inventories are hidden.

Energy values are the dataset's nuclear energy released per event (MeV),
converted to joules; they are **not** estimates of heat deposited in the
material. Escaping particles and neutrinos are not corrected for. A process
contribution is counted when that event occurs, so daughter decay energy is
additional energy from a separate event rather than a duplicate of its parent
reaction. No activity or decay-heat estimate is provided.

The calculation solves the constant-rate linear inventory system with a
scaling-and-squaring Taylor matrix exponential. This prototype uses a closed
network of all supported products reachable from the starting nuclides. Input
flux is held constant for irradiation and disabled for the cooling stage.

## Synthetic example and expected results

`examples/dataset.json` is a deliberately simplified uranium decay example.
It includes 5% `U-235` and 95% `U-238`, plus their direct daughter products
`Th-231` and `Th-234`. It is not an evaluated nuclear dataset. The bundled
input uses 10 g total and the documented 0.0253 MeV neutron spectrum for one
second, followed by two seconds of decay-only cooling. Expected inventory and
energy totals are in `examples/expected_output.json`.

## Handoff and known limitations

The example documents the adapter format, but a sourced, versioned, evaluated
dataset and its known gaps must be selected before interpreting any physical
result. The calculation is a linear first-pass model with prescribed
constant-spectrum irradiation, no transport or self-shielding, and no energy
deposition model. It is not suitable for plant operation, licensing, safety
decisions, or prediction.
