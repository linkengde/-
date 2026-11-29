#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Audit measured I(t), separated arc/contact voltages, and source metadata.

No synthetic waveform is generated. A terminal-voltage trace is never treated
as arc voltage without an explicit, documented voltage-partition step.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _number(row: dict[str, str], key: str, line: int, required: bool) -> float | None:
    raw = row.get(key, "")
    if raw is None or raw.strip() == "":
        if required:
            raise ValueError(f"CSV line {line}: required value {key!r} is blank")
        return None
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValueError(f"CSV line {line}: {key!r} is not numeric: {raw!r}") from exc
    if not math.isfinite(value):
        raise ValueError(f"CSV line {line}: {key!r} must be finite")
    return value


def _integrate(time_s: list[float], power_W: list[float]) -> float:
    return math.fsum(
        0.5 * (power_W[i] + power_W[i + 1]) * (time_s[i + 1] - time_s[i])
        for i in range(len(time_s) - 1)
    )


def audit(waveform: Path, metadata_path: Path) -> dict:
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    with waveform.open("r", newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or []
        if not {"time_s", "current_A"}.issubset(columns):
            raise ValueError("CSV must contain time_s and current_A columns")
        rows = list(reader)
    if len(rows) < 2:
        raise ValueError("At least two synchronized waveform samples are required")

    time_s: list[float] = []
    current_A: list[float] = []
    arc_voltage_V: list[float | None] = []
    contact_voltage_V: list[float | None] = []
    contact_resistance_ohm: list[float | None] = []
    terminal_voltage_V: list[float | None] = []
    for line, row in enumerate(rows, start=2):
        time_s.append(_number(row, "time_s", line, True))
        current_A.append(_number(row, "current_A", line, True))
        arc_voltage_V.append(_number(row, "arc_voltage_V", line, False))
        contact_voltage_V.append(_number(row, "contact_voltage_V", line, False))
        contact_resistance_ohm.append(_number(row, "contact_resistance_ohm", line, False))
        terminal_voltage_V.append(_number(row, "terminal_voltage_V", line, False))

    intervals = [time_s[i + 1] - time_s[i] for i in range(len(time_s) - 1)]
    if any(dt <= 0 for dt in intervals):
        raise ValueError("time_s must be strictly increasing; sort/repair the measured file first")
    median_dt = sorted(intervals)[len(intervals) // 2]
    max_gap_ratio = max(intervals) / median_dt

    arc_complete = all(value is not None for value in arc_voltage_V)
    terminal_complete = all(value is not None for value in terminal_voltage_V)
    contact_voltage_complete = all(value is not None for value in contact_voltage_V)
    contact_resistance_complete = all(value is not None for value in contact_resistance_ohm)

    result: dict = {
        "status": "BLOCKED",
        "waveform_file": str(waveform),
        "waveform_sha256": _sha256(waveform),
        "metadata_file": str(metadata_path),
        "metadata_sha256": _sha256(metadata_path),
        "sample_count": len(rows),
        "time_start_s": time_s[0],
        "time_end_s": time_s[-1],
        "duration_s": time_s[-1] - time_s[0],
        "median_sample_interval_s": median_dt,
        "median_sampling_rate_hz": 1.0 / median_dt,
        "maximum_gap_to_median_interval_ratio": max_gap_ratio,
        "nonuniform_sampling": max(abs(dt - median_dt) for dt in intervals) > 1.0e-6 * median_dt,
        "voltage_columns": {
            "arc_voltage_complete": arc_complete,
            "contact_voltage_complete": contact_voltage_complete,
            "contact_resistance_complete": contact_resistance_complete,
            "terminal_voltage_complete": terminal_complete,
        },
        "warnings": [],
        "missing_metadata": [],
    }
    if max_gap_ratio > 5.0:
        result["warnings"].append(
            "A sampling gap exceeds 5× the median interval; inspect acquisition dropout before resampling."
        )
    try:
        declared_rate = float(metadata.get("sampling_rate_hz"))
    except (TypeError, ValueError):
        declared_rate = math.nan
    if math.isfinite(declared_rate) and declared_rate > 0:
        rate_discrepancy = abs(declared_rate - 1.0 / median_dt) / (1.0 / median_dt)
        result["declared_vs_measured_sampling_rate_relative_difference"] = rate_discrepancy
        if rate_discrepancy > 0.01:
            result["warnings"].append(
                "Metadata sampling_rate_hz differs from the median timestamp rate by more than 1%; reconcile the time base."
            )
    if any(value is not None for value in terminal_voltage_V) and not arc_complete:
        result["warnings"].append(
            "Terminal voltage is present without a complete separate arc_voltage_V trace; terminal voltage was not used as arc voltage."
        )

    if arc_complete:
        arc_power = [i * float(u) for i, u in zip(current_A, arc_voltage_V)]
        negative_power_count = sum(power < 0.0 for power in arc_power)
        arc_energy = _integrate(time_s, arc_power)
        result["arc_electrical"] = {
            "power_integral_net_J": arc_energy,
            "peak_instantaneous_power_W": max(arc_power),
            "minimum_instantaneous_power_W": min(arc_power),
            "negative_instantaneous_power_sample_count": negative_power_count,
        }
        if negative_power_count:
            result["warnings"].append(
                "Some I×U_arc samples are negative under the recorded sign convention; verify polarity before interpreting net energy."
            )
        eta = metadata.get("heat_partition_eta")
        eta_basis = str(metadata.get("heat_partition_eta_basis", "")).strip()
        if eta is not None:
            eta = float(eta)
            if not math.isfinite(eta) or not 0.0 <= eta <= 1.0:
                raise ValueError("metadata heat_partition_eta must be finite and within [0, 1]")
            if eta_basis:
                result["arc_electrical"]["absorbed_arc_energy_J"] = eta * arc_energy
                result["arc_electrical"]["heat_partition_eta"] = eta
                result["arc_electrical"]["heat_partition_eta_basis"] = eta_basis
            else:
                result["arc_electrical"]["absorbed_arc_energy_J"] = None
                result["warnings"].append("η has a value but no documented evidence/basis; absorbed thermal energy remains undefined.")
        else:
            result["arc_electrical"]["absorbed_arc_energy_J"] = None

    if contact_voltage_complete:
        contact_power = [i * float(u) for i, u in zip(current_A, contact_voltage_V)]
        result["contact_electrical"] = {
            "method": "I(t) × separately measured contact_voltage_V",
            "power_integral_net_J": _integrate(time_s, contact_power),
            "negative_instantaneous_power_sample_count": sum(p < 0.0 for p in contact_power),
        }
    elif contact_resistance_complete:
        contact_power = [i * i * float(r) for i, r in zip(current_A, contact_resistance_ohm)]
        result["contact_electrical"] = {
            "method": "I(t)^2 × measured contact_resistance_ohm(t)",
            "power_integral_net_J": _integrate(time_s, contact_power),
            "negative_instantaneous_power_sample_count": 0,
        }
    else:
        result["contact_electrical"] = {
            "method": None,
            "power_integral_net_J": None,
            "note": "No complete, separately identified contact voltage or resistance history was supplied.",
        }

    needed_metadata = {
        "experiment_id": "identify the experiment/run",
        "sampling_rate_hz": "record the acquisition rate",
        "current_sensor_and_location": "identify sensor and circuit location",
        "voltage_sense_points": "identify voltage probe endpoints",
        "voltage_partition_method": "document direct arc-voltage measurement or terminal-voltage separation",
        "current_voltage_sign_convention": "state polarities and synchronized power sign convention",
        "time_synchronization_method": "document I/U channel synchronization",
        "current_uncertainty_fraction": "provide current calibration uncertainty",
        "arc_voltage_uncertainty_fraction": "provide voltage calibration uncertainty",
        "heat_partition_eta": "provide or calibrate the electrode heat fraction",
        "heat_partition_eta_basis": "cite calibration or experimental basis for η",
        "arc_footprint_measurement_or_calibration": "provide spatial arc footprint basis",
        "arc_radius_history_file": "provide measured or calibrated arc-radius history, or document a constant radius",
        "actual_contact_geometry_source": "provide measured contact dimensions",
        "initial_temperature_K": "provide the measured initial temperature",
        "external_cooling_and_mount_boundary_source": "document the external thermal boundary",
        "rve_macro_location_m": "identify the physical macro location used for RVE extraction",
        "validation_observables_source": "identify measured validation observables",
    }
    result["missing_metadata"] = [
        {"field": key, "needed_for": explanation}
        for key, explanation in needed_metadata.items()
        if metadata.get(key) in (None, "", [])
    ]
    if not str(metadata.get("contact_resistance_history_source", "")).strip():
        if contact_voltage_complete or contact_resistance_complete:
            result["missing_metadata"].append({
                "field": "contact_resistance_history_source",
                "needed_for": "cite the measurement/calibration source for contact heating data",
            })
        else:
            result["missing_metadata"].append({
                "field": "contact_voltage_V or contact_resistance_ohm",
                "needed_for": "provide contact heating data or document why contact Joule heat is absent",
            })
    if contact_voltage_complete:
        raw = metadata.get("contact_voltage_uncertainty_fraction")
        try:
            contact_uncertainty = float(raw)
        except (TypeError, ValueError):
            contact_uncertainty = math.nan
        if not math.isfinite(contact_uncertainty) or contact_uncertainty < 0:
            result["missing_metadata"].append({
                "field": "contact_voltage_uncertainty_fraction",
                "needed_for": "provide a finite nonnegative contact-voltage uncertainty",
            })
    try:
        sampling_rate = float(metadata.get("sampling_rate_hz"))
    except (TypeError, ValueError):
        sampling_rate = math.nan
    if not math.isfinite(sampling_rate) or sampling_rate <= 0:
        if not any(item["field"] == "sampling_rate_hz" for item in result["missing_metadata"]):
            result["missing_metadata"].append({
                "field": "sampling_rate_hz", "needed_for": "must be a finite positive acquisition rate"})
    for key in ("current_uncertainty_fraction", "arc_voltage_uncertainty_fraction"):
        raw = metadata.get(key)
        try:
            uncertainty = float(raw)
        except (TypeError, ValueError):
            uncertainty = math.nan
        if not math.isfinite(uncertainty) or uncertainty < 0 or uncertainty > 1:
            if not any(item["field"] == key for item in result["missing_metadata"]):
                result["missing_metadata"].append({
                    "field": key, "needed_for": "must be a finite relative uncertainty in [0, 1]"})
    if not arc_complete:
        result["blocking_reasons"] = [
            "A complete, separately identified arc_voltage_V waveform is required to calculate arc electrical energy."
        ]
    elif result["missing_metadata"]:
        result["blocking_reasons"] = [
            "Electrical waveform is present, but source calibration/mapping metadata are incomplete."
        ]
    else:
        result["status"] = "WAVEFORM_AND_SOURCE_METADATA_READY_FOR_REVIEW"
        result["blocking_reasons"] = []
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--waveform", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = audit(args.waveform, args.metadata)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "duration_s": result["duration_s"],
                      "sample_count": result["sample_count"],
                      "blocking_reasons": result.get("blocking_reasons", [])},
                     ensure_ascii=False, indent=2))
    return 0 if result["status"] == "WAVEFORM_AND_SOURCE_METADATA_READY_FOR_REVIEW" else 2


if __name__ == "__main__":
    raise SystemExit(main())
