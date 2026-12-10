#!/usr/bin/env python3
"""Run one earthquake forward-model evaluation."""

from pathlib import Path
import argparse
import csv
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import (
    SourceModelParameters,
    evaluate_forward_model,
    load_intensity_observations,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config", type=Path,
        default=ROOT / "configs/whittier_sources.json")
    parser.add_argument(
        "--output", type=Path,
        default=ROOT / "results/whittier/forward_model.csv")
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    data_path = Path(config["data_file"])
    if not data_path.is_absolute():
        data_path = ROOT / data_path
    model = config["model"] if "model" in config else (
        config["models"][0]["model"] | config.get("forward_settings", {}))
    result = evaluate_forward_model(
        SourceModelParameters(**model),
        load_intensity_observations(data_path),
        intensity_law=config.get("intensity_law", 2))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["longitude", "latitude", "observed", "predicted", "distance_km", "kf"])
        for site, predicted, distance, kf in zip(result.observations,
                                                  result.predicted_intensities,
                                                  result.distances_km,
                                                  result.kinematic_values):
            writer.writerow([site.longitude, site.latitude, site.intensity, predicted, distance, kf])
    print(f"sites: {len(result.observations)}")
    print(f"sum-of-squares residual: {result.residual:.0f}")
    print(f"results: {args.output}")


if __name__ == "__main__":
    main()
