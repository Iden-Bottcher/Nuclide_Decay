#!/usr/bin/env python3
"""Educational nuclide inventory estimator for a prescribed neutron field."""

import argparse
import html
import json
import math
from pathlib import Path
import re
import sys

AVOGADRO = 6.02214076e23
MEV_TO_J = 1.602176634e-13
FRACTION_TOLERANCE = 1e-6
IDENTIFIER = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.+-]*$")


class InputError(ValueError):
    """Raised when an input or dataset cannot be used."""


def _finite_number(value, label, minimum=None):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise InputError(f"{label} must be a number")
    value = float(value)
    if not math.isfinite(value) or (minimum is not None and value < minimum):
        qualifier = f" greater than or equal to {minimum}" if minimum is not None else ""
        raise InputError(f"{label} must be finite and{qualifier}")
    return value


def _identifier(value, label):
    if not isinstance(value, str) or not IDENTIFIER.fullmatch(value):
        raise InputError(f"{label} must be a non-empty nuclide identifier")
    return value


def _load_json(path):
    def reject_duplicate_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise InputError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    try:
        with open(path, encoding="utf-8") as source:
            return json.load(source, object_pairs_hook=reject_duplicate_keys)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise InputError(f"cannot read JSON file {path}: {error}") from error


def _validate_dataset(dataset):
    if not isinstance(dataset, dict) or not isinstance(dataset.get("name"), str) or not isinstance(dataset.get("version"), str):
        raise InputError("dataset must include string name and version fields")
    records = dataset.get("nuclides")
    if not isinstance(records, list):
        raise InputError("dataset nuclides must be a list")

    nuclides = {}
    for record in records:
        if not isinstance(record, dict):
            raise InputError("each dataset nuclide must be an object")
        name = _identifier(record.get("id"), "dataset nuclide id")
        if name in nuclides:
            raise InputError(f"duplicate dataset nuclide: {name}")
        mass = _finite_number(record.get("atomic_mass_u"), f"{name} atomic_mass_u", 0)
        if mass == 0:
            raise InputError(f"{name} atomic_mass_u must be greater than zero")
        for flag in ("decay_data_available", "reaction_data_available"):
            if not isinstance(record.get(flag), bool):
                raise InputError(f"{name} {flag} must be true or false")
        half_life = record.get("half_life_s")
        if half_life is not None:
            half_life = _finite_number(half_life, f"{name} half_life_s", 0)
            if half_life == 0:
                raise InputError(f"{name} half_life_s must be greater than zero or null")
        for key in ("decay_modes", "reactions"):
            if not isinstance(record.get(key), list):
                raise InputError(f"{name} {key} must be a list")
        for mode in record["decay_modes"]:
            if not isinstance(mode, dict):
                raise InputError(f"{name} decay modes must be objects")
            if not isinstance(mode.get("type"), str) or not mode["type"].strip():
                raise InputError(f"{name} decay mode type must be a non-empty string")
        if record["decay_data_available"] and half_life is not None:
            modes = record["decay_modes"]
            if not modes:
                raise InputError(f"{name} has a half-life but no decay modes")
            branches = []
            for mode in modes:
                branches.append(_finite_number(mode.get("branch_fraction"), f"{name} branch_fraction", 0))
                _validate_products(mode, name)
                _validate_optional_energy(mode, name)
            if abs(sum(branches) - 1.0) > FRACTION_TOLERANCE:
                raise InputError(f"{name} decay branch fractions must sum to one")
        for reaction in record["reactions"]:
            if not isinstance(reaction, dict):
                raise InputError(f"{name} reactions must be objects")
            if not isinstance(reaction.get("channel"), str) or not reaction["channel"]:
                raise InputError(f"{name} reaction channel must be a non-empty string")
            _validate_products(reaction, name)
            _validate_optional_energy(reaction, name)
            points = reaction.get("cross_section_barns")
            if not isinstance(points, list):
                raise InputError(f"{name} reaction cross_section_barns must be a list")
            previous_energy = -1.0
            for point in points:
                if not isinstance(point, dict):
                    raise InputError(f"{name} cross-section points must be objects")
                energy = _finite_number(point.get("energy_mev"), f"{name} cross-section energy_mev", 0)
                sigma = _finite_number(point.get("sigma_barns"), f"{name} sigma_barns", 0)
                if energy <= previous_energy:
                    raise InputError(f"{name} cross-section energies must be strictly increasing")
                previous_energy = energy
        nuclides[name] = record
    return nuclides


def _validate_products(mode, parent):
    products = mode.get("products")
    if not isinstance(products, list):
        raise InputError(f"{parent} pathway products must be a list")
    for product in products:
        if not isinstance(product, dict):
            raise InputError(f"{parent} pathway products must be objects")
        _identifier(product.get("nuclide"), f"{parent} product nuclide")
        _finite_number(product.get("yield"), f"{parent} product yield", 0)


def _validate_optional_energy(pathway, parent):
    if pathway.get("energy_mev") is not None:
        _finite_number(pathway["energy_mev"], f"{parent} energy_mev", 0)


def _validate_input(data, nuclides):
    if not isinstance(data, dict):
        raise InputError("input must be a JSON object")
    mass = _finite_number(data.get("sample_mass_g"), "sample_mass_g", 0)
    if mass == 0:
        raise InputError("sample_mass_g must be greater than zero")
    mixture = data.get("mixture")
    if not isinstance(mixture, list) or not mixture:
        raise InputError("mixture must be a non-empty list")
    fractions = {}
    for entry in mixture:
        if not isinstance(entry, dict):
            raise InputError("each mixture entry must be an object")
        name = _identifier(entry.get("nuclide"), "mixture nuclide")
        if name not in nuclides:
            raise InputError(f"mixture nuclide {name} is absent from the dataset")
        if name in fractions:
            raise InputError(f"mixture nuclide {name} is listed more than once")
        fractions[name] = _finite_number(entry.get("mass_fraction"), f"{name} mass_fraction", 0)
    if abs(sum(fractions.values()) - 1.0) > FRACTION_TOLERANCE:
        raise InputError(f"mixture mass fractions must sum to one within {FRACTION_TOLERANCE:g}")

    spectrum = data.get("neutron_spectrum")
    if not isinstance(spectrum, list) or not spectrum:
        raise InputError("neutron_spectrum must be a non-empty list of absolute-flux bins")
    previous_energy = -1.0
    for point in spectrum:
        if not isinstance(point, dict):
            raise InputError("each neutron spectrum bin must be an object")
        energy = _finite_number(point.get("energy_mev"), "spectrum energy_mev", 0)
        if energy == 0:
            raise InputError("spectrum energy_mev must be greater than zero")
        _finite_number(point.get("flux_n_cm2_s"), "spectrum flux_n_cm2_s", 0)
        if energy <= previous_energy:
            raise InputError("spectrum energies must be strictly increasing")
        previous_energy = energy
    irradiation = _finite_number(data.get("irradiation_duration_s"), "irradiation_duration_s", 0)
    cooling = _finite_number(data.get("cooling_duration_s"), "cooling_duration_s", 0)
    if not math.isfinite(irradiation + cooling):
        raise InputError("irradiation and cooling durations have a non-finite sum")
    return mass, fractions, spectrum, irradiation, cooling


def _interpolate(points, energy):
    if not points or energy < points[0]["energy_mev"] or energy > points[-1]["energy_mev"]:
        return None
    for point in points:
        if energy == point["energy_mev"]:
            return point["sigma_barns"]
    for left, right in zip(points, points[1:]):
        if left["energy_mev"] < energy < right["energy_mev"]:
            ratio = (energy - left["energy_mev"]) / (right["energy_mev"] - left["energy_mev"])
            return left["sigma_barns"] + ratio * (right["sigma_barns"] - left["sigma_barns"])
    return None


def _build_network(initial, nuclides, spectrum):
    order = list(initial)
    known = set(order)
    pathways = []
    gaps = []
    for parent in order:
        record = nuclides[parent]
        half_life = record["half_life_s"]
        if not record["decay_data_available"]:
            gaps.append(f"{parent} decay pathways not modeled due to missing data")
        elif half_life is not None:
            decay_constant = math.log(2) / half_life
            for mode in record["decay_modes"]:
                pathway = {
                    "parent": parent,
                    "process": mode["type"],
                    "kind": "decay",
                    "rate_s-1": decay_constant * mode["branch_fraction"],
                    "products": mode["products"],
                    "energy_mev_per_event": mode.get("energy_mev"),
                }
                if _add_products(pathway, nuclides, known, order, gaps):
                    pathways.append(pathway)
                    if pathway["energy_mev_per_event"] is None:
                        gaps.append(
                            f"{parent} {pathway['process']} energy not modeled due to missing data"
                        )

        if not record["reaction_data_available"]:
            gaps.append(f"{parent} neutron-induced pathways not modeled due to missing data")
            continue
        for reaction in record["reactions"]:
            weighted_cross_section = 0.0
            missing_bins = []
            for point in spectrum:
                sigma = _interpolate(reaction["cross_section_barns"], point["energy_mev"])
                if sigma is None:
                    if point["flux_n_cm2_s"] > 0:
                        missing_bins.append(point["energy_mev"])
                else:
                    weighted_cross_section += sigma * point["flux_n_cm2_s"] * 1e-24
            if missing_bins:
                bins = ", ".join(f"{energy:g} MeV" for energy in missing_bins)
                gaps.append(
                    f"{parent} ({reaction['channel']}) at {bins} not modeled due to missing cross-section data"
                )
            if not math.isfinite(weighted_cross_section):
                raise InputError(f"{parent} ({reaction['channel']}) reaction rate is not finite")
            if weighted_cross_section == 0:
                continue
            pathway = {
                "parent": parent,
                "process": reaction["channel"],
                "kind": "reaction",
                "rate_s-1": weighted_cross_section,
                "products": reaction["products"],
                "energy_mev_per_event": reaction.get("energy_mev"),
            }
            if _add_products(pathway, nuclides, known, order, gaps):
                pathways.append(pathway)
                if pathway["energy_mev_per_event"] is None:
                    gaps.append(
                        f"{parent} ({reaction['channel']}) energy not modeled due to missing data"
                    )
    return order, pathways, sorted(set(gaps))


def _add_products(pathway, nuclides, known, order, gaps):
    unknown_products = [
        product["nuclide"]
        for product in pathway["products"]
        if product["yield"] > 0 and product["nuclide"] not in nuclides
    ]
    for name in unknown_products:
        gaps.append(
            f"{pathway['parent']} {pathway['process']} product {name} not modeled due to missing data"
        )
    if unknown_products:
        return False
    for product in pathway["products"]:
        name = product["nuclide"]
        if product["yield"] > 0 and name not in known:
            known.add(name)
            order.append(name)
    return True


def _matrix_multiply(left, right):
    size = len(left)
    result = [[0.0] * size for _ in range(size)]
    for row in range(size):
        for pivot, value in enumerate(left[row]):
            if value:
                for column, other in enumerate(right[pivot]):
                    if other:
                        result[row][column] += value * other
    return result


def _matrix_exponential(matrix):
    size = len(matrix)
    norm = max((sum(abs(value) for value in row) for row in matrix), default=0.0)
    if not math.isfinite(norm):
        raise InputError("pathway rates are too large for a finite calculation")
    if norm == 0:
        return [[1.0 if row == column else 0.0 for column in range(size)] for row in range(size)]
    scaling = max(0, math.ceil(math.log2(norm / 0.5))) if norm > 0.5 else 0
    divisor = math.ldexp(1.0, scaling)
    scaled = [[value / divisor for value in row] for row in matrix]
    result = [[1.0 if row == column else 0.0 for column in range(size)] for row in range(size)]
    term = [[1.0 if row == column else 0.0 for column in range(size)] for row in range(size)]
    for index in range(1, 100):
        term = _matrix_multiply(term, scaled)
        for row in range(size):
            for column in range(size):
                term[row][column] /= index
                result[row][column] += term[row][column]
        term_norm = max((sum(abs(value) for value in row) for row in term), default=0.0)
        result_norm = max((sum(abs(value) for value in row) for row in result), default=1.0)
        if term_norm <= 1e-16 * result_norm:
            break
    else:
        raise ArithmeticError("matrix exponential did not converge")
    for _ in range(scaling):
        result = _matrix_multiply(result, result)
        if any(not math.isfinite(value) for row in result for value in row):
            raise InputError("pathway rates and duration produce a non-finite result")
    return result


def _propagate(inventory, nuclides, pathways, duration, enabled_kinds):
    active = [
        (index, pathway) for index, pathway in enumerate(pathways)
        if pathway["kind"] in enabled_kinds
        and (pathway["kind"] != "reaction" or nuclides[pathway["parent"]]["reaction_data_available"])
    ]
    names = list(inventory)
    indexes = {name: index for index, name in enumerate(names)}
    count = len(names)
    size = count + 2 * len(active)
    matrix = [[0.0] * size for _ in range(size)]
    for pathway_index, (_, pathway) in enumerate(active):
        parent_index = indexes[pathway["parent"]]
        rate = pathway["rate_s-1"]
        matrix[parent_index][parent_index] -= rate
        for product in pathway["products"]:
            name = product["nuclide"]
            if name in indexes:
                matrix[indexes[name]][parent_index] += rate * product["yield"]
        event_row = count + 2 * pathway_index
        matrix[event_row][parent_index] = rate
        energy = pathway["energy_mev_per_event"]
        if energy is not None:
            matrix[event_row + 1][parent_index] = rate * energy

    vector = [inventory[name] for name in names] + [0.0] * (2 * len(active))
    if duration > 0 and size:
        scaled_matrix = [[value * duration for value in row] for row in matrix]
        if any(not math.isfinite(value) for row in scaled_matrix for value in row):
            raise InputError("duration and pathway rates produce a non-finite calculation")
        exponential = _matrix_exponential(scaled_matrix)
        vector = [
            sum(exponential[row][column] * vector[column] for column in range(size))
            for row in range(size)
        ]
    if any(not math.isfinite(value) for value in vector):
        raise InputError("pathway rates and duration produce a non-finite inventory or energy")

    inventory_scale = max((abs(value) for value in inventory.values()), default=0.0)
    for index in range(count):
        if vector[index] < 0:
            if vector[index] < -1e-12 * inventory_scale:
                raise ArithmeticError("numerical propagation produced a negative inventory")
            vector[index] = 0.0
    contributions = []
    events = [0.0] * len(pathways)
    for index, (pathway_index, pathway) in enumerate(active):
        event_count = vector[count + 2 * index]
        events[pathway_index] = max(event_count, 0.0)
        energy = pathway["energy_mev_per_event"]
        contributions.append({
            "nuclide": pathway["parent"],
            "process": pathway["process"],
            "kind": pathway["kind"],
            "events": max(event_count, 0.0),
            "energy_mev_per_event": energy,
            "energy_mev": max(vector[count + 2 * index + 1], 0.0) if energy is not None else None,
        })
    return {name: vector[index] for name, index in indexes.items()}, contributions, events


def _inventory_report(inventory, nuclides):
    return {
        name: {
            "atoms": atoms,
            "moles": atoms / AVOGADRO,
            "mass_g": atoms / AVOGADRO * nuclides[name]["atomic_mass_u"],
        }
        for name, atoms in inventory.items()
    }


def _flowchart(order, pathways, starting_inventory, ending_inventory, nuclides, events, enabled_kinds):
    available = {name: [starting_inventory[name]] for name in order}
    for pathway, count in zip(pathways, events):
        if pathway["kind"] in enabled_kinds:
            for product in pathway["products"]:
                if product["yield"] > 0:
                    available[product["nuclide"]].append(count * product["yield"])
    available = {name: math.fsum(amounts) for name, amounts in available.items()}
    if any(not math.isfinite(amount) for amount in available.values()):
        raise ArithmeticError("pathway production produces a non-finite available inventory")

    lines = ["flowchart LR"]
    for index, name in enumerate(order):
        mass = ending_inventory[name] / AVOGADRO * nuclides[name]["atomic_mass_u"]
        if not math.isfinite(mass):
            raise ArithmeticError("pathway propagation produces a non-finite inventory mass")
        lines.append(f'  n{index}["{html.escape(name)}<br/>{mass:.8g} g"]')
    indexes = {name: index for index, name in enumerate(order)}
    for pathway_index, (pathway, count) in enumerate(zip(pathways, events)):
        if pathway["kind"] not in enabled_kinds:
            continue
        denominator = available[pathway["parent"]]
        percentage = f"{count / denominator * 100:.8g}%" if denominator else "N/A"
        process = (
            html.escape(pathway["process"])
            .replace("|", "&#124;")
            .replace("`", "&#96;")
            .replace("\n", " ")
            .replace("\r", " ")
        )
        kind = " decay" if pathway["kind"] == "decay" else ""
        targets = [p for p in pathway["products"] if p["yield"] > 0]
        if not targets:
            sink = f"s{pathway_index}"
            lines.append(f'  {sink}["Untracked sink"]')
            lines.append(
                f'  n{indexes[pathway["parent"]]} -->|"{process}{kind}: {percentage}"| {sink}'
            )
        for product in targets:
            lines.append(
                f'  n{indexes[pathway["parent"]]} -->|"{process}{kind}: {percentage}; '
                f'yield {product["yield"]:.8g}"| n{indexes[product["nuclide"]]}'
            )
    return "\n".join(lines)


def calculate(input_data, dataset):
    nuclides = _validate_dataset(dataset)
    sample_mass, fractions, spectrum, irradiation, cooling = _validate_input(input_data, nuclides)
    order, pathways, gaps = _build_network(fractions, nuclides, spectrum)
    inventory = {
        name: sample_mass * fractions[name] / nuclides[name]["atomic_mass_u"] * AVOGADRO
        for name in fractions
    }
    if any(not math.isfinite(amount) for amount in inventory.values()):
        raise InputError("sample mass produces a non-finite initial inventory")
    for name in order:
        inventory.setdefault(name, 0.0)

    exit_inventory, irradiation_energy, irradiation_events = _propagate(
        inventory, nuclides, pathways, irradiation, {"decay", "reaction"}
    )
    cooled_inventory, cooling_energy, cooling_events = _propagate(
        exit_inventory, nuclides, pathways, cooling, {"decay"}
    )

    def energy_summary(contributions):
        known = [item["energy_mev"] for item in contributions if item["energy_mev"] is not None]
        return {
            "contributions": contributions,
            "total_energy_released_mev": sum(known),
            "total_energy_released_j": sum(known) * MEV_TO_J,
            "complete": len(known) == len(contributions),
        }

    assumptions = [
        "First-pass educational estimate; not a neutron-transport calculation, reactor simulator, operating tool, or safety analysis.",
        "Input mass fractions specify individual nuclides; elemental natural isotope abundances are not inferred.",
        "Neutron spectrum values are absolute, bin-integrated fluxes in n/cm2/s at representative energies in MeV.",
        "Cross sections are linearly interpolated only within their tabulated energy range; no extrapolation is performed.",
        "Reported energy is dataset Q/decay energy released per event, not energy deposited as heat; escaping particles and neutrinos are not corrected.",
        "All supported pathways are shown; no pathway or inventory filtering is applied.",
        "The constant input neutron spectrum is applied only during irradiation; cooling is decay-only.",
        "Constant pathway rates are propagated with a scaling-and-squaring Taylor matrix exponential; inventories are not filtered.",
    ]
    irradiation_summary = energy_summary(irradiation_energy)
    cooling_summary = energy_summary(cooling_energy)
    total_energy_mev = (
        irradiation_summary["total_energy_released_mev"]
        + cooling_summary["total_energy_released_mev"]
    )
    flowcharts = {
        "irradiation": _flowchart(
            order, pathways, inventory, exit_inventory, nuclides, irradiation_events,
            {"decay", "reaction"},
        ),
        "cooling": _flowchart(
            order, pathways, exit_inventory, cooled_inventory, nuclides, cooling_events,
            {"decay"},
        ),
    }
    return {
        "estimate_type": "first-pass educational estimate",
        "dataset": {"name": dataset["name"], "version": dataset["version"]},
        "units": {"inventory": "atoms, mol, g", "energy": "MeV and J", "time": "s"},
        "elapsed_time_s": {"reactor_exit": irradiation, "after_cooling": irradiation + cooling},
        "inventory": {
            "reactor_exit": _inventory_report(exit_inventory, nuclides),
            "after_cooling": _inventory_report(cooled_inventory, nuclides),
        },
        "pathways": [
            {
                "from": pathway["parent"],
                "process": pathway["process"],
                "kind": pathway["kind"],
                "rate_s-1": pathway["rate_s-1"],
                "products": pathway["products"],
                "energy_mev_per_event": pathway["energy_mev_per_event"],
            }
            for pathway in pathways
        ],
        "flowchart": flowcharts["irradiation"],
        "flowcharts": flowcharts,
        "energy": {
            "irradiation": irradiation_summary,
            "cooling": cooling_summary,
            "total_energy_released_mev": total_energy_mev,
            "total_energy_released_j": total_energy_mev * MEV_TO_J,
        },
        "data_gaps": gaps,
        "assumptions": assumptions,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="path to the documented JSON calculation input")
    parser.add_argument("--dataset", required=True, help="path to a nuclide dataset JSON file")
    args = parser.parse_args(argv)
    try:
        result = calculate(_load_json(args.input), _load_json(args.dataset))
        output = Path(__file__).resolve().with_name("flowcharts.md")
        output.write_text(
            "# Nuclide flowcharts\n\n"
            "## Irradiation (reactor exit)\n\n"
            f"```mermaid\n{result['flowcharts']['irradiation']}\n```\n\n"
            "## Cooling (after cooling)\n\n"
            f"```mermaid\n{result['flowcharts']['cooling']}\n```\n",
            encoding="utf-8",
        )
    except (InputError, ArithmeticError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    for gap in result["data_gaps"]:
        print(f"data gap: {gap}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
