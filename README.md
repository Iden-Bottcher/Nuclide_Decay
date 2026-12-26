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

The CLI writes JSON to standard output and returns exit status 2 with an error
on invalid input or dataset. `examples/expected_output.json` records key
expected values from the bundled example's complete output.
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
  "mixture": [{"nuclide": "Nuclide-A", "mass_fraction": 1.0}],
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
  `{branch_fraction, products, energy_mev}` records. Decay branches must sum to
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

Output inventories are provided at reactor exit and after cooling in atoms,
moles, and grams, with elapsed time in seconds. The output includes a Mermaid
pathway flowchart, all modeled pathway rates, energy contributions and event
counts by pathway and stage, stage totals and an irradiation-plus-cooling
total, the dataset name/version, assumptions, and data gaps. No pathways or
small inventories are hidden.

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

`examples/dataset.json` deliberately labels its illustrative values synthetic.
It demonstrates `Nuclide-A` converting to `Nuclide-B` under irradiation and
`Nuclide-B` decaying to `Nuclide-C`; it is not a real nuclide dataset. The
bundled input uses 10 g of `Nuclide-A`, 1 barn at a flux of 1e24 n/cm²/s for
one second, then two seconds of cooling. Expected inventory and energy totals
are in `examples/expected_output.json`. In particular, the reaction appears
only in the irradiation energy contributions, `Nuclide-B` continues to decay
during cooling, and the reported energy totals include both stages.

## Handoff and known limitations

The example documents the adapter format, but a sourced, versioned, evaluated
dataset and its known gaps must be selected before interpreting any physical
result. The calculation is a linear first-pass model with prescribed
constant-spectrum irradiation, no transport or self-shielding, and no energy
deposition model. It is not suitable for plant operation, licensing, safety
decisions, or prediction.
