"""Conservative time-history extraction from macro r-z fields to one RVE face."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class RVEBoundaryHistory:
    mode: str
    time_s: np.ndarray
    values: np.ndarray
    units: str
    macro_location_m: tuple[float, float]
    face_name: str
    source_boundary: str

    def validate(self):
        if self.mode not in {"dirichlet_temperature", "neumann_heat_flux"}:
            raise ValueError("boundary mode must prescribe temperature OR normal heat flux")
        if self.values.shape != self.time_s.shape or np.any(~np.isfinite(self.values)):
            raise ValueError("mapped values must be a finite one-dimensional time series")
        if self.time_s.ndim != 1 or len(self.time_s) < 2 or np.any(np.diff(self.time_s) <= 0):
            raise ValueError("mapping times must be strictly increasing")
        expected = "K" if self.mode == "dirichlet_temperature" else "W/m^2"
        if self.units != expected:
            raise ValueError(f"{self.mode} values must use {expected}")
        return self


def _bracket(centers: np.ndarray, value: float):
    if value < centers[0] or value > centers[-1]:
        raise ValueError("requested RVE location lies outside macro cell centers; no extrapolation is allowed")
    hi = int(np.searchsorted(centers, value, side="right"))
    if hi == 0:
        return 0, 0, 0.0
    if hi >= centers.size:
        return centers.size - 1, centers.size - 1, 0.0
    lo = hi - 1
    fraction = (value - centers[lo]) / (centers[hi] - centers[lo])
    return lo, hi, float(fraction)


def bilinear_sample_history(r_centers_m, z_centers_m, history, radius_m: float, z_m: float):
    field = np.asarray(history, dtype=float)
    rc, zc = np.asarray(r_centers_m, dtype=float), np.asarray(z_centers_m, dtype=float)
    if field.ndim != 3 or field.shape[1:] != (rc.size, zc.size):
        raise ValueError("history shape must be [time, radial cell, axial cell]")
    ir0, ir1, wr = _bracket(rc, float(radius_m))
    iz0, iz1, wz = _bracket(zc, float(z_m))
    v00, v10 = field[:, ir0, iz0], field[:, ir1, iz0]
    v01, v11 = field[:, ir0, iz1], field[:, ir1, iz1]
    radial_low = (1.0 - wr) * v00 + wr * v10
    radial_high = (1.0 - wr) * v01 + wr * v11
    return (1.0 - wz) * radial_low + wz * radial_high


def map_macro_history(time_s, r_centers_m, z_centers_m, temperature_history_K,
                      radius_m: float, z_m: float, face_name: str,
                      mode: str, heat_flux_history_in_W_m2=None,
                      source_boundary: str = "macro_extracted") -> RVEBoundaryHistory:
    """Sample one boundary history and enforce mutually exclusive BC semantics."""
    times = np.asarray(time_s, dtype=float)
    if times.ndim != 1 or len(times) < 2 or np.any(~np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("macro output times must be finite and strictly increasing")
    if mode == "dirichlet_temperature":
        if heat_flux_history_in_W_m2 is not None:
            # Heat flux may be retained in macro output, but cannot also be applied as an RVE BC.
            prescribed_flux = np.asarray(heat_flux_history_in_W_m2)
            if prescribed_flux.size:
                raise ValueError("RVE boundary cannot prescribe both temperature and heat flux")
        values = bilinear_sample_history(r_centers_m, z_centers_m,
                                         temperature_history_K, radius_m, z_m)
        result = RVEBoundaryHistory(mode, times, values, "K", (radius_m, z_m),
                                    face_name, source_boundary)
    elif mode == "neumann_heat_flux":
        if heat_flux_history_in_W_m2 is None:
            raise ValueError("Neumann mapping requires a macro normal heat-flux history")
        values = bilinear_sample_history(r_centers_m, z_centers_m,
                                         heat_flux_history_in_W_m2, radius_m, z_m)
        result = RVEBoundaryHistory(mode, times, values, "W/m^2", (radius_m, z_m),
                                    face_name, source_boundary)
    else:
        raise ValueError("mode must be dirichlet_temperature or neumann_heat_flux")
    if result.values.shape != times.shape:
        raise ValueError("macro temperature and flux histories must have the same number of time samples")
    return result.validate()


def mapped_energy_J(history: RVEBoundaryHistory, face_area_m2: float) -> float:
    """Integrate mapped inward flux once over a declared RVE boundary face."""
    history.validate()
    if history.mode != "neumann_heat_flux":
        raise ValueError("temperature boundaries do not define an independent source energy")
    if face_area_m2 <= 0 or not np.isfinite(face_area_m2):
        raise ValueError("face area must be finite and positive")
    return float(np.trapezoid(history.values, history.time_s) * face_area_m2)


def validate_nonoverlapping_windows(windows):
    """Reject repeated or overlapping macro→RVE injection intervals."""
    ordered = sorted((float(start), float(end)) for start, end in windows)
    if any(not np.isfinite(a + b) or b <= a for a, b in ordered):
        raise ValueError("mapping windows must be finite positive intervals")
    for previous, current in zip(ordered[:-1], ordered[1:]):
        if current[0] < previous[1] - 1.0e-15:
            raise ValueError("macro heat history windows overlap and would apply energy more than once")
    return ordered
