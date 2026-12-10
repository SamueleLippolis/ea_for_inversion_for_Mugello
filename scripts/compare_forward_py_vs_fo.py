#!/usr/bin/env python3
"""Compare Python and Fortran forward-model outputs for configured sources."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from earthquake_forward_model import (
    SourceModelParameters,
    evaluate_forward_model,
    load_intensity_observations,
)


FORTRAN_PARAMETER_ORDER = (
    "latitude", "longitude", "strike", "rake", "dip", "depth",
    "length_plus", "mach_plus", "samples", "s_velocity",
    "sampling_interval", "seismic_moment", None, "length_minus", None,
    "mach_minus",
)


def extract_fortran_kernel(source: Path, destination: Path,
                           near_field_geometry: str) -> None:
    lines = source.read_text().splitlines(keepends=True)
    marker = next(i for i, line in enumerate(lines)
                  if line.lower().startswith("      real function feps"))
    kernel = "".join(lines[marker:])
    if near_field_geometry == "latitude":
        old = "111.117*cos((vpar(2)*d2r))"
        if kernel.count(old) != 1:
            raise ValueError("cannot locate the Fortran near-field coordinate expression")
        kernel = kernel.replace(old, "111.117*cos((vpar(1)*d2r))")
    elif near_field_geometry != "legacy_longitude":
        raise ValueError(f"unknown near_field_geometry: {near_field_geometry}")
    destination.write_text(kernel)


def read_fortran_results(path: Path) -> tuple[tuple[int, ...], tuple[float, ...],
                                               tuple[float, ...]]:
    lines = path.read_text().splitlines()
    summary = lines[0].split()
    count = int(summary[2])
    rows = [line.split() for line in lines[1:]]
    if len(rows) != count:
        raise RuntimeError(f"Fortran reported {count} sites but wrote {len(rows)}")
    return (
        tuple(int(row[3]) for row in rows),
        tuple(float(row[4]) for row in rows),
        tuple(float(row[5]) for row in rows),
    )


def summarize(values: list[float]) -> dict[str, float | int]:
    if not values:
        raise ValueError("cannot summarize an empty set of differences")
    return {
        "count": len(values),
        "mean": statistics.fmean(values),
        "median": statistics.median(values),
        "std_population": statistics.pstdev(values),
    }


def difference_summary(python_values: list[float],
                       fortran_values: list[float]) -> dict[str, dict[str, float | int]]:
    differences = [py - ft for py, ft in zip(python_values, fortran_values)]
    return {
        "signed_python_minus_fortran": summarize(differences),
        "absolute_error": summarize([abs(value) for value in differences]),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config", type=Path,
        default=ROOT / "configs/compare_forward_py_vs_fo/whittier_sources.json")
    parser.add_argument(
        "--output", type=Path,
        default=ROOT / "results/comparison_forward_py_vs_fo.json")
    parser.add_argument("--compiler", default="gfortran")
    args = parser.parse_args()

    compiler = shutil.which(args.compiler)
    if compiler is None:
        parser.error(f"Fortran compiler '{args.compiler}' was not found")

    config = json.loads(args.config.read_text())
    intensity_law = config.get("intensity_law", 2)
    if intensity_law != 2:
        parser.error("the Fortran reference driver supports intensity_law 2 only")
    forward_settings = config["forward_settings"]
    geometry = forward_settings.get("near_field_geometry", "legacy_longitude")
    data_path = Path(config["data_file"])
    if not data_path.is_absolute():
        data_path = ROOT / data_path
    if not data_path.is_file():
        parser.error(f"observation-site data file does not exist: {data_path}")
    observations = load_intensity_observations(data_path)
    if not observations:
        parser.error(f"observation-site data file contains no sites: {data_path}")

    model_entries = config["models"]
    if not isinstance(model_entries, list) or not model_entries:
        parser.error("config must contain a nonempty 'models' list")
    names = [entry["name"] for entry in model_entries]
    if any(not isinstance(name, str) or not name for name in names):
        parser.error("each model must have a nonempty string name")
    if len(names) != len(set(names)):
        parser.error("model names must be unique")

    comparisons = []
    all_differences: dict[str, list[float]] = {
        "intensity": [],
        "distance_km": [],
        "kf": [],
    }
    with tempfile.TemporaryDirectory(prefix="forward-py-vs-fo-") as temporary:
        build = Path(temporary)
        kernel = build / "pqu7_kernel.f"
        executable = build / "fortran_reference"
        output = build / "reference.txt"
        fortran_source = ROOT / "fortran_part/fortran_code/pqu7v2.f"
        extract_fortran_kernel(fortran_source, kernel, geometry)
        subprocess.run([
            compiler, "-O0", "-std=legacy", "-ffixed-line-length-none",
            str(ROOT / "scripts/fortran_reference_driver.f"), str(kernel),
            "-o", str(executable),
        ], check=True)

        for entry in model_entries:
            name = entry["name"]
            model_values = entry["model"]
            model = SourceModelParameters(**model_values, **forward_settings)
            python_result = evaluate_forward_model(
                model, observations, intensity_law=intensity_law)
            fortran_arguments = [
                "0" if parameter is None else str(
                    getattr(model, parameter) if parameter in forward_settings else
                    model_values[parameter])
                for parameter in FORTRAN_PARAMETER_ORDER
            ]
            subprocess.run(
                [str(executable), str(data_path), str(output), *fortran_arguments,
                 "2" if model.intensity_rounding == "truncate" else "1"],
                check=True,
                cwd=ROOT,
                capture_output=True,
            )
            (fortran_intensities, fortran_distances,
             fortran_kf) = read_fortran_results(output)
            if len(fortran_intensities) != len(observations):
                raise RuntimeError(
                    f"{name}: Fortran returned {len(fortran_intensities)} sites; "
                    f"Python used {len(observations)}")

            python_intensities = list(python_result.predicted_intensities)
            python_distances = list(python_result.distances_km)
            python_kf = list(python_result.kinematic_values)
            intensity_stats = difference_summary(
                [float(value) for value in python_intensities],
                [float(value) for value in fortran_intensities])
            distance_stats = difference_summary(
                python_distances, list(fortran_distances))
            kf_stats = difference_summary(python_kf, list(fortran_kf))
            for key, python_values, fortran_values in (
                ("intensity", python_intensities, fortran_intensities),
                ("distance_km", python_distances, fortran_distances),
                ("kf", python_kf, fortran_kf),
            ):
                all_differences[key].extend(
                    float(py) - float(ft)
                    for py, ft in zip(python_values, fortran_values))

            sites = []
            for index, (site, py_intensity, fo_intensity, py_distance, fo_distance,
                        py_kf, fo_kf) in enumerate(zip(
                            observations, python_intensities, fortran_intensities,
                            python_distances, fortran_distances, python_kf,
                            fortran_kf), 1):
                sites.append({
                    "site": index,
                    "latitude": site.latitude,
                    "longitude": site.longitude,
                    "python_intensity": py_intensity,
                    "fortran_intensity": fo_intensity,
                    "intensity_difference_python_minus_fortran":
                        py_intensity - fo_intensity,
                    "intensity_absolute_error": abs(py_intensity - fo_intensity),
                    "python_distance_km": py_distance,
                    "fortran_distance_km": fo_distance,
                    "distance_difference_km_python_minus_fortran":
                        py_distance - fo_distance,
                    "python_kf": py_kf,
                    "fortran_kf": fo_kf,
                    "kf_difference_python_minus_fortran": py_kf - fo_kf,
                })

            comparisons.append({
                "name": name,
                "paper_basis": entry.get("basis"),
                "model": model_values,
                "statistics": {
                    "predicted_intensity": intensity_stats,
                    "distance_km": distance_stats,
                    "kinematic_value_kf": kf_stats,
                },
                "sites": sites,
            })
            absolute_intensity_errors = [
                abs(py - fo) for py, fo in zip(python_intensities, fortran_intensities)
            ]
            print(
                f"{name}: {len(sites)} sites; "
                f"intensity MAE={statistics.fmean(absolute_intensity_errors):.6g}; "
                f"max intensity error={max(absolute_intensity_errors)}")

    report = {
        "comparison_type": "Python and Fortran forward predictions on identical source models",
        "config_file": str(args.config),
        "data_file": str(data_path),
        "fortran_source": "fortran_part/fortran_code/pqu7v2.f",
        "source_reference": config.get("source_reference"),
        "forward_settings": forward_settings,
        "intensity_law": intensity_law,
        "error_definition": "Python output minus Fortran output at the same observation site",
        "standard_deviation": "population standard deviation (ddof=0)",
        "site_count": len(observations),
        "model_count": len(comparisons),
        "overall_statistics": {
            "predicted_intensity": {
                "signed_python_minus_fortran": summarize(all_differences["intensity"]),
                "absolute_error": summarize(
                    [abs(value) for value in all_differences["intensity"]]),
            },
            "distance_km": {
                "signed_python_minus_fortran": summarize(
                    all_differences["distance_km"]),
                "absolute_error": summarize(
                    [abs(value) for value in all_differences["distance_km"]]),
            },
            "kinematic_value_kf": {
                "signed_python_minus_fortran": summarize(all_differences["kf"]),
                "absolute_error": summarize(
                    [abs(value) for value in all_differences["kf"]]),
            },
        },
        "all_predicted_intensities_match": all(
            value == 0 for value in all_differences["intensity"]),
        "comparisons": comparisons,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"report: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
