"""Result dataclasses for the etna public API.

Defines `SimResult` and `MeshData` per design spec sections 3.2 and 3.3.
This module must not import from the top-level `etna` package (or
`etna.api.device`) at runtime, to avoid an import cycle once
`etna/__init__.py` re-exports these names alongside `DeviceConfig`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from etna.api.device import DeviceConfig


# Half-width (um) of the window around the abrupt epi/n+ step excluded from the peak
# field: the nm-scale Debye spike there is a property of the step doping, not of the
# depletion field. Shared by run_all, etna.export and etna.viz so all report one number.
INTERFACE_SPIKE_WINDOW_UM = 0.1


def peak_field_1d(x_um, E, config) -> "tuple[float, float, bool] | None":
    """(peak |E| V/cm, its depth um, interface_excluded) of a 1D field profile.

    Nodes within ``INTERFACE_SPIKE_WINDOW_UM`` of the two abrupt doping steps (the
    p+/n- junction and, with an n+ layer, the epi/n+ interface) are excluded
    (``interface_excluded=True``): the nm-scale spike there depends on the mesh and on
    the field estimator (2D shows none), so it is not a resolved physical peak. None if
    no finite value.
    """
    x = np.asarray(x_um, dtype=float)
    y = np.asarray(E, dtype=float)
    if not x.size or x.size != y.size:
        return None
    keep = np.isfinite(y)
    excluded = False
    steps = [config.substrate_thickness_um]
    if getattr(config, "nplus_thickness_um", None):
        steps.append(config.substrate_thickness_um + config.epi_thickness_um)
    if True:
        window = np.ones_like(x, dtype=bool)
        for x_step in steps:
            window &= np.abs(x - x_step) > INTERFACE_SPIKE_WINDOW_UM
        if (keep & window).any():
            keep &= window
            excluded = True
    if not keep.any():
        return None
    i = int(np.argmax(np.where(keep, y, -np.inf)))
    return float(y[i]), float(x[i]), excluded


# Quantity and unit of the primary axes, by ``sim_type``: (x label, y label). One table
# for ``SimResult.x_label`` / ``y_label``, the ``run_all`` key figures and its JSON.
# Bias follows the facade sign convention (reverse bias negative). A sim_type that is
# not listed has no fixed axes (its facade docstring says what x and y are).
AXIS_LABELS = {
    "cv": ("Bias (V)", "Capacitance (F)"),
    "cce": ("Bias (V)", "CCE (fraction, 0-1)"),
    "field": ("Depth (um)", "Electric field (V/cm)"),
    "damage": ("Proton fluence (p/cm^2)", "CCE (fraction, 0-1)"),
    "dark_current": ("Bias (V)", "Dark current (A)"),
    "dark_current_vs_T": ("Temperature (K)", "Dark current (A)"),
    "temperature": ("Temperature (K)", "CCE (fraction, 0-1)"),
    "flash": ("Dose rate (Gy/s)", "Steady-state CCE (fraction, 0-1)"),
    "transient": ("Dose rate (Gy/s)", "Transient CCE (fraction, 0-1)"),
    "microdosimetry": ("Lineal energy y (keV/um)", "y d(y)"),
}


@dataclass
class MeshData:
    """Node-aligned mesh snapshot of a solved device (filled by ``run_field``).

    Built by ``run_field`` from the solved state: on the devsim path via
    ``devsim.get_node_model_values()``, on the 2D engine path from
    ``etna.core.engine2d.dark_state_2d`` (same node order). Consumers
    (``app.components.geometry_viewer.build_geometry_figure``, the field CSV
    export) read it and never call devsim. All coordinates are in cm. In 1D
    ``x_coords`` is the depth; in 2D ``x_coords`` is lateral and ``y_coords``
    is the depth.

    ``regions``: one dict per mesh region, ``{"name", "x_min", "x_max",
    "y_min", "y_max"}`` (cm; ``y_min`` / ``y_max`` are None in 1D); the
    geometry viewer outlines them in 2D. ``contacts``: one dict per contact,
    ``{"name", "position"}`` with ``position`` the contact's DEPTH in cm (x in
    1D, y in 2D: anode 0, cathode at the device's total length); the geometry
    viewer draws them as lines at that depth. Both may be empty lists.
    """

    x_coords: np.ndarray  # node x coordinates (cm): depth in 1D, lateral in 2D
    y_coords: "np.ndarray | None"  # node y = depth coordinates (cm), None for 1D
    # "NetDoping", "Potential", "ElectricField"; run_field also fills "Electrons" and
    # "Holes" (cm^-3). Consumers must treat the carrier densities as optional.
    node_values: dict[str, np.ndarray]
    regions: list[dict]  # [{name, x_min, x_max, y_min, y_max}] (cm)
    contacts: list[dict]  # [{name, position}] (position = depth, cm)


@dataclass
class SimResult:
    """Uniform simulation result envelope returned by run_cv/run_cce/run_field/..."""

    config: "DeviceConfig"
    sim_type: str  # "cv" | "cce" | "field" | "damage" | ...
    x: np.ndarray  # primary axis (bias, depth, fluence, ...)
    y: np.ndarray  # primary output
    metadata: dict = field(default_factory=dict)  # sim-type-specific extras
    mesh: "MeshData | None" = None  # populated after build, used by geometry viewer

    def _axis_label(self, i: int) -> "str | None":
        labels = AXIS_LABELS.get(self.sim_type)
        if labels is None:
            return None
        if self.sim_type == "field" and (
            self.mesh is not None and self.mesh.y_coords is not None
        ):
            return None  # 2D field: x / y are empty, the map is in ``mesh``
        if self.sim_type == "damage" and i == 0:
            if self.metadata.get("particle") == "neutron":
                return "Neutron fluence (n/cm^2)"
        return labels[i]

    def summary(self) -> str:
        """One line: type, point count, the range of each axis with its unit, solver.

        ``print(result)`` shows the full dataclass (config and every array); this is
        the short form for a log line or a notebook cell.
        """

        def _range(values, label, fallback):
            a = np.asarray(values, dtype=float).ravel()
            a = a[np.isfinite(a)]
            name = label or fallback
            return f"{name}: {a.min():.4g} .. {a.max():.4g}" if a.size else f"{name}: -"

        n = int(np.size(self.x))
        parts = [f"{self.sim_type}: {n} point{'s' if n != 1 else ''}"]
        if n:
            parts += [_range(self.x, self.x_label, "x"), _range(self.y, self.y_label, "y")]
        elif self.mesh is not None:
            parts.append(f"2D map on {np.size(self.mesh.x_coords)} mesh nodes (see .mesh)")
        md = self.metadata
        if md.get("solver"):
            parts.append(f"solver: {md['solver']}")
        if md.get("truncated"):
            parts.append("TRUNCATED before the requested end bias")
        if md.get("validated_domain") is False:
            parts.append("outside the engine/devsim cross-check box")
        if md.get("error"):
            parts.append(f"error: {md['error']}")
        return "; ".join(parts)

    @property
    def x_label(self) -> "str | None":
        """Quantity and unit of ``x`` (e.g. "Bias (V)"); None if the type has no fixed axes."""
        return self._axis_label(0)

    @property
    def y_label(self) -> "str | None":
        """Quantity and unit of ``y`` (e.g. "Capacitance (F)"); None if not fixed."""
        return self._axis_label(1)
