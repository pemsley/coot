# coot_commands/commands/view.py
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

"""Commands controlling the view: background, projection, motion, zoom."""

from __future__ import annotations

from typing import Optional

from coot_commands.registry import command
from coot_commands.types import as_float, ArgType, CommandError

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Look"


@command(template="spin [view]",
         examples=["spin"],
         category=CATEGORY,
         notes="Toggles idle spinning; issue again to stop.")
def spin_view(**_: Optional[str]) -> str:
    """Toggle spinning the view."""
    if coot is not None:
        coot.toggle_idle_spin_function()
    return "Toggled spin"


@command(template="rock [view]",
         examples=["rock"],
         category=CATEGORY,
         notes="Toggles idle rocking; issue again to stop.")
def rock_view(**_: Optional[str]) -> str:
    """Toggle rocking the view."""
    if coot is not None:
        coot.toggle_idle_rock_function()
    return "Toggled rock"


@command(template="[use] {mode=orthographic|perspective} [view|projection]",
         examples=["orthographic", "perspective view"],
         category=CATEGORY,
         arg_types={"mode": ("orthographic", "perspective")})
def set_projection(mode: str) -> str:
    """Switch between orthographic and perspective projection."""
    perspective = 1 if mode.lower() == "perspective" else 0
    if coot is not None:
        coot.set_use_perspective_projection(perspective)
    return f"Using {mode.lower()} projection"


@command(template="[toggle] fullscreen",
         examples=["fullscreen"],
         category=CATEGORY,
         notes="Toggles fullscreen; issue again to leave fullscreen.")
def toggle_fullscreen(**_: Optional[str]) -> str:
    """Toggle fullscreen mode."""
    if coot is not None:
        coot.fullscreen()
    return "Toggled fullscreen"


@command(template="[set] zoom [to] {factor}",
         examples=["zoom to 30", "set zoom 50"],
         category=CATEGORY,
         arg_types={"factor": ArgType.NUMBER},
         notes="Larger numbers zoom out. Typical range ~10-100.")
def set_zoom(factor: str) -> str:
    """Set the view zoom factor."""
    f = as_float(factor, "zoom factor")
    if f <= 0:
        raise CommandError(f"zoom factor must be above 0, got {f:g}")
    if coot is not None:
        coot.set_zoom(f)
        coot.graphics_draw()
    return f"Set zoom to {f:g}"


@command(template="[set] autozoom [{state=on|off}]",
         examples=["autozoom on", "autozoom off"],
         category=CATEGORY,
         arg_types={"state": ("on", "off")},
         synonyms={"autozoom": ["autofocus", "auto-focus", "auto focus"]},
         notes="When on (the default), the view follows whatever a command "
               "acts on: centring on the residue and picking a zoom that "
               "fits it, so you can see the assistant work. Turn it off to "
               "keep the view where you put it; the explicit 'zoom to ...' "
               "commands still work either way.")
def set_autozoom(state: Optional[str] = None) -> str:
    """Turn automatic view-following on or off."""
    from coot_commands import focus
    if state is None:
        return ("Autozoom is "
                + ("on" if focus.autozoom_enabled() else "off"))
    enabled = state.lower() == "on"
    focus.set_autozoom(enabled)
    return "Turned autozoom " + ("on" if enabled else "off")
