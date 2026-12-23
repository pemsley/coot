# coot_commands/commands/settings.py
#
# Copyright 2026 Jordan Dialpuri, Medical Research Council Laboratory of Molecular Biology
#
# This file is part of Coot
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published
# by the Free Software Foundation; either version 3 of the License, or (at
# your option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.

"""Adjust and read back Coot settings.

The word *set* is reserved for these settings commands, so an action like
refining or deleting never starts with it.
"""

from __future__ import annotations

from typing import Optional, Any

from coot_commands.registry import command
from coot_commands.types import (as_int, as_float, resolve_map, require_map,
                                 resolve_model, active_map, first_difference_map,
                                 resolve_colour, COLOURS, ArgType, ACTIVE_MAP_NOTE, CommandError)

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Settings"

PREFERENCES_BONDS_THICKNESS = 8
PREFERENCES_MAP_RADIUS = 10
PREFERENCES_MAP_ISOLEVEL_INCREMENT = 11
PREFERENCES_DIFF_MAP_ISOLEVEL_INCREMENT = 12
PREFERENCES_MAP_SAMPLING_RATE = 13
PREFERENCES_FONT_SIZE = 28


def _save_preference(preference: int, value: Any) -> None:
    """Record and save a preference, as the Preferences dialog does (src/coot-preferences.h)."""
    if not coot.use_graphics_interface_state():
        return
    if isinstance(value, int):
        coot.preferences_internal_change_value_int(preference, value)
    else:
        coot.preferences_internal_change_value_float(preference, float(value))
    coot.save_preferences()

def _positive(value: float, what: str, upper: Optional[float] = None) -> float:
    if value <= 0 or (upper is not None and value >= upper):
        limit = f" and less than {upper:g}" if upper is not None else ""
        raise CommandError(f"the {what} must be more than 0{limit}, got {value:g}")
    return value


def _read(getter: str) -> Optional[Any]:
    """Return the current value from a Coot getter, or ``None`` if unavailable."""
    if coot is None:
        return None
    fn = getattr(coot, getter, None)
    return fn() if fn is not None else None


def _draw() -> None:
    if coot is not None:
        coot.graphics_draw()


@command(template="set bond thickness [to] {value}",
         examples=["set bond thickness to 4", "set bond thickness 3"],
         category=CATEGORY,
         arg_types={"value": ArgType.NUMBER},
         synonyms={"to": ["="]},
         notes="Line/stick thickness for model bonds, in pixels. "
               "A whole number; the default is 5.")
def set_bond_thickness(value: str) -> str:
    """Set the default bond (stick) thickness."""
    t = int(_positive(as_int(value, "bond thickness"), "bond thickness"))
    if coot is not None:
        coot.set_default_bond_thickness(t)
        _save_preference(PREFERENCES_BONDS_THICKNESS, t)
    _draw()
    return f"Set bond thickness to {t}"


@command(template="get [the] bond thickness",
         examples=["get the bond thickness"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_bond_thickness(**_: Optional[str]) -> str:
    """Report the current default bond thickness."""
    value = _read("get_default_bond_thickness")
    if value is None:
        return "Bond thickness is unavailable (no Coot API)"
    return f"Bond thickness is {value}"


@command(template="set font size [to] {value}",
         examples=["set font size to 2", "set font size 3"],
         category=CATEGORY,
         arg_types={"value": ArgType.NUMBER},
         synonyms={"to": ["="]},
         notes="Size of on-screen labels: 1 (small), 2 (medium) or 3 (large).")
def set_font_size(value: str) -> str:
    """Set the on-screen label font size."""
    size = int(_positive(as_int(value, "font size"), "font size"))
    if coot is not None:
        coot.set_font_size(size)
        _save_preference(PREFERENCES_FONT_SIZE, size)
    _draw()
    return f"Set font size to {size}"


@command(template="get [the] font size",
         examples=["get the font size"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_font_size(**_: Optional[str]) -> str:
    """Report the current on-screen label font size."""
    value = _read("get_font_size")
    if value is None:
        return "Font size is unavailable (no Coot API)"
    return f"Font size is {value}"


@command(template="set map radius [to] {value}",
         examples=["set map radius to 20", "set map radius 15"],
         category=CATEGORY,
         arg_types={"value": ArgType.NUMBER},
         synonyms={"to": ["="]},
         notes="Radius, in Angstroms, of the sphere of density drawn around "
               "the screen centre. Larger radii are slower to contour.")
def set_map_radius(value: str) -> str:
    """Set the map display radius (Angstroms)."""
    r = _positive(as_float(value, "map radius"), "map radius", 1000)
    if coot is not None:
        coot.set_map_radius(r)
        _save_preference(PREFERENCES_MAP_RADIUS, r)
    _draw()
    return f"Set map radius to {r:g} A"


@command(template="get [the] map radius",
         examples=["get the map radius"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_map_radius(**_: Optional[str]) -> str:
    """Report the current map display radius."""
    value = _read("get_map_radius")
    if value is None:
        return "Map radius is unavailable (no Coot API)"
    return f"Map radius is {value:g} A"


@command(template="set map sampling [rate] [to] {value}",
         examples=["set map sampling rate to 1.8", "set map sampling 2"],
         category=CATEGORY,
         arg_types={"value": ArgType.NUMBER},
         synonyms={"to": ["="]},
         notes="Finer sampling (higher rate) makes smoother maps at the cost "
               "of memory; typical values are 1.5-2.5. The rate is only read "
               "when a map is created from structure factors, so this has no "
               "effect on maps already loaded - to smooth one of those, use "
               "'make a smoother copy of map N'.")
def set_map_sampling_rate(value: str) -> str:
    """Set the map sampling rate for maps read from now on."""
    rate = _positive(as_float(value, "map sampling rate"), "map sampling rate")
    if coot is not None:
        coot.set_map_sampling_rate(rate)
        _save_preference(PREFERENCES_MAP_SAMPLING_RATE, rate)
    return (f"Set map sampling rate to {rate:g} - this applies to maps read "
            "from now on; for a map that is already loaded, try "
            "'make a smoother copy of map N'")


@command(template="get [the] map sampling [rate]",
         examples=["get the map sampling rate"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_map_sampling_rate(**_: Optional[str]) -> str:
    """Report the current map sampling rate."""
    value = _read("get_map_sampling_rate")
    if value is None:
        return "Map sampling rate is unavailable (no Coot API)"
    return f"Map sampling rate is {value:g}"


@command(template="set contour step [to] {value}",
         examples=["set contour step to 0.1", "set contour step 0.05"],
         category=CATEGORY,
         arg_types={"value": ArgType.NUMBER},
         synonyms={"to": ["="]},
         notes="How much a scroll changes the contour level of a normal "
               "(non-difference) map. See 'set difference map contour step' "
               "for difference maps.")
def set_contour_step(value: str) -> str:
    """Set the contour-level scroll step for normal maps."""
    step = _positive(as_float(value, "contour step"), "contour step")
    if coot is not None:
        coot.set_iso_level_increment(step)
        _save_preference(PREFERENCES_MAP_ISOLEVEL_INCREMENT, step)
    return f"Set contour step to {step:g}"


@command(template="get [the] contour step",
         examples=["get the contour step"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_contour_step(**_: Optional[str]) -> str:
    """Report the contour-level scroll step for normal maps."""
    value = _read("get_iso_level_increment")
    if value is None:
        return "Contour step is unavailable (no Coot API)"
    return f"Contour step is {value:g}"


@command(template="set difference map contour step [to] {value}",
         examples=["set difference map contour step to 0.1",
                   "set difference map contour step 0.05"],
         category=CATEGORY,
         arg_types={"value": ArgType.NUMBER},
         synonyms={"to": ["="], "difference": ["diff"]},
         notes="How much a scroll changes the contour level of a difference "
               "map.")
def set_diff_contour_step(value: str) -> str:
    """Set the contour-level scroll step for difference maps."""
    step = _positive(as_float(value, "difference map contour step"), "difference map contour step")
    if coot is not None:
        coot.set_diff_map_iso_level_increment(step)
        _save_preference(PREFERENCES_DIFF_MAP_ISOLEVEL_INCREMENT, step)
    return f"Set difference map contour step to {step:g}"


@command(template="get [the] difference map contour step",
         examples=["get the difference map contour step"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"], "difference": ["diff"]})
def get_diff_contour_step(**_: Optional[str]) -> str:
    """Report the contour-level scroll step for difference maps."""
    value = _read("get_diff_map_iso_level_increment")
    if value is None:
        return "Difference map contour step is unavailable (no Coot API)"
    return f"Difference map contour step is {value:g}"


@command(template=["set contour level [to] {value} [{sigma=sigma}]",
                   "set contour level [of|for] map {map} [to] {value} [{sigma=sigma}]"],
         examples=["set contour level to 1.5 sigma",
                   "set contour level of map 1 to 0.3",
                   "set contour level of map 1 to 2 sigma"],
         category=CATEGORY,
         arg_types={"map": ArgType.MAP, "value": ArgType.NUMBER},
         synonyms={"to": ["="]},
         notes="Sets the contour level of a map, in absolute units by "
               "default or in sigma when the value ends with 'sigma'. "
               + ACTIVE_MAP_NOTE)
def set_contour_level(value: str, map: Optional[str] = None,
                      sigma: Optional[str] = None) -> str:
    """Set the contour level of a map (absolute, or in sigma)."""
    imol = require_map(resolve_map(map))
    level = as_float(value, "contour level")
    if sigma and level <= 0:
        raise CommandError(f"the contour level in sigma must be more than 0, got {level:g}")
    if coot is not None:
        if sigma:
            coot.set_contour_level_in_sigma(imol, level)
        else:
            coot.set_contour_level_absolute(imol, level)
    _draw()
    unit = " sigma" if sigma else ""
    return f"Set contour level of map {imol} to {level:g}{unit}"


@command(template=["get [the] contour level",
                   "get [the] contour level [of|for] map {map}"],
         examples=["get the contour level of map 1"],
         category=CATEGORY,
         arg_types={"map": ArgType.MAP},
         synonyms={"get": ["what's", "show"]},
         notes=ACTIVE_MAP_NOTE)
def get_contour_level(map: Optional[str] = None) -> str:
    """Report the current contour level of a map."""
    imol = require_map(resolve_map(map))
    if coot is None:
        return "Contour level is unavailable (no Coot API)"
    absolute = coot.get_contour_level_absolute(imol)
    sigma = coot.get_contour_level_in_sigma(imol)
    return f"Contour level of map {imol} is {absolute:g} ({sigma:g} sigma)"


def _colour_text(rgb) -> str:
    for name, known in COLOURS.items():
        if all(abs(a - b) < 0.01 for a, b in zip(rgb, known)):
            return name
    return "(" + ", ".join(f"{c:.2g}" for c in rgb) + ")"


@command(template=["set [the] [selection] halo colour [to] {r} {g} {b}",
                   "set [the] [selection] halo colour [to] {colour}"],
         examples=["set the halo colour to yellow", "set the halo colour to 0.2 0.8 1"],
         category=CATEGORY,
         arg_types={"colour": ArgType.COLOUR, "r": ArgType.NUMBER, "g": ArgType.NUMBER, "b": ArgType.NUMBER},
         notes="Colour of the halos drawn around the atoms of the current selection, by name "
               "(e.g. yellow, cyan) or as three 0-1 RGB values. The default is pink, "
               "1 0.35 0.75.")
def set_halo_colour(colour: Optional[str] = None, r: Optional[str] = None,
                    g: Optional[str] = None, b: Optional[str] = None) -> str:
    """Set the colour of the selection halos."""
    if r is not None and g is not None and b is not None:
        rgb = (as_float(r, "red"), as_float(g, "green"), as_float(b, "blue"))
    else:
        rgb = resolve_colour(colour)
    if not all(0 <= c <= 1 for c in rgb):
        raise CommandError("colour values must be between 0 and 1")
    if coot is not None:
        coot.set_selection_halo_colour(*rgb)
    return f"Set halo colour to {_colour_text(rgb)}"


@command(template="get [the] [selection] halo colour",
         examples=["get the halo colour"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_halo_colour(**_: Optional[str]) -> str:
    """Report the colour of the selection halos."""
    value = _read("selection_halo_colour_py")
    if value is None:
        return "Halo colour is unavailable (no Coot API)"
    return f"Halo colour is {_colour_text(value)}"


@command(template="set [the] selection style [to] {style=halos|outline}",
         examples=["set the selection style to outline", "set selection style halos"],
         category=CATEGORY,
         arg_types={"style": ("halos", "outline")},
         synonyms={"halos": ["balls", "spheres"], "outline": ["outlines"]},
         notes="How the current selection is highlighted: translucent halos around its atoms "
               "(the default), or a green outline like the one around the active residue.")
def set_selection_style(style: str) -> str:
    """Choose halos or an outline for the current selection."""
    if coot is not None:
        coot.set_selection_style(style)
    return f"Set selection style to {style}"


@command(template="get [the] selection style",
         examples=["get the selection style"],
         category=CATEGORY,
         synonyms={"get": ["what's", "show"]})
def get_selection_style(**_: Optional[str]) -> str:
    """Report how the current selection is highlighted."""
    value = _read("selection_style")
    if value is None:
        return "Selection style is unavailable (no Coot API)"
    return f"Selection style is {value}"


_UPDATING_NOTE = (
    "Coot's auto-updating maps recompute the 2Fo-Fc and difference maps from "
    "the reflection data as you edit the model, so density follows the atoms. "
    "Needs the refinement map (a map with reflection data attached) and a "
    "difference map to be loaded - 'load tutorial' or opening an MTZ provides "
    "both. Only one updating-maps session can run at a time.")


def start_updating_maps(imol_model: Optional[int] = None, imol_data: Optional[int] = None,
                        imol_diff: Optional[int] = None) -> str:
    """Wire up auto-updating maps for the active model, or raise.

    Public because 'load tutorial' turns updating maps on; it raises
    :class:`CommandError` when the molecules it needs are not there.
    """
    if imol_model is None:
        imol_model = resolve_model()
    if imol_data is None:
        imol_data = active_map()
    if coot is not None and coot.map_is_difference_map(imol_data) == 1:
        raise CommandError(
            f"map {imol_data} is a difference map; the refinement map must be "
            "the 2Fo-Fc map that carries the reflection data")
    if imol_diff is None:
        imol_diff = first_difference_map()
    if imol_diff is None:
        raise CommandError(
            "no difference map loaded - updating maps needs a difference (Fo-Fc) "
            "map to update; open your data (e.g. 'load tutorial') first")
    if coot is not None:
        coot.set_auto_updating_sfcalc_genmap(imol_model, imol_data, imol_diff)
    return (f"Turned on updating maps: model {imol_model}, data from map "
            f"{imol_data}, updating difference map {imol_diff}")


def _stop_updating_maps() -> str:
    imol_model = resolve_model()
    if coot is not None and hasattr(coot, "stop_updating_molecule"):
        coot.stop_updating_molecule(imol_model)
    return f"Turned off updating maps for model {imol_model}"


@command(template="set updating maps [{state}]",
         examples=["set updating maps on", "set updating maps off"],
         category=CATEGORY,
         arg_types={"state": ("on", "off")},
         synonyms={"maps": ["map"]},
         notes="Turns Coot's auto-updating maps on or off. " + _UPDATING_NOTE)
def set_updating_maps(state: Optional[str] = None) -> str:
    """Turn Coot's auto-updating (sfcalc) maps on or off."""
    if state is not None and state.lower() == "off":
        return _stop_updating_maps()
    return start_updating_maps()


@command(template="stop updating maps",
         examples=["stop updating maps"],
         category=CATEGORY,
         synonyms={"maps": ["map"]},
         notes="Turns off auto-updating maps (same as 'set updating maps "
               "off'). " + _UPDATING_NOTE)
def stop_updating_maps(**_: Optional[str]) -> str:
    """Stop Coot's auto-updating (sfcalc) maps."""
    return _stop_updating_maps()
