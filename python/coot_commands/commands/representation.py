# coot_commands/commands/representation.py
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

"""Commands that change how models are drawn: carbon colours, symmetry."""

from __future__ import annotations

from typing import Optional

from coot_commands.registry import command
from coot_commands.types import resolve_model, ArgType, ACTIVE_MODEL_NOTE, CommandError

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Look"


@command(template=["grey carbons", "grey carbons [of|for|in] model {model}"],
         examples=["grey carbons", "grey carbons for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"carbons": ["carbon"]},
         notes="Uses grey for carbon atoms. " + ACTIVE_MODEL_NOTE)
def grey_carbons(model: Optional[str] = None) -> str:
    """Use grey carbon colours for a model."""
    imol = resolve_model(model)
    if coot is not None:
        coot.set_use_grey_carbons_for_molecule(imol, 1)
    return f"Using grey carbons for model {imol}"


@command(template=["coloured carbons", "coloured carbons [of|for|in] model {model}"],
         examples=["coloured carbons", "coloured carbons for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"carbons": ["carbon"]},
         notes="Uses per-element carbon colouring. " + ACTIVE_MODEL_NOTE)
def coloured_carbons(model: Optional[str] = None) -> str:
    """Use element-coloured carbons for a model."""
    imol = resolve_model(model)
    if coot is not None:
        coot.set_use_grey_carbons_for_molecule(imol, 0)
    return f"Using coloured carbons for model {imol}"


# A ribbon/surface representation is added to a model as one or more extra
# "meshes".  Coot's add_molecular_representation() returns 0 regardless of
# what it added, and its remove_molecular_representation() does not touch
# these meshes, so we record the *mesh indices* that each show appended and
# toggle their draw state with set_draw_mesh().  Keyed by (imol, style).
_REPS: dict[tuple[int, str], list[int]] = {}
_SURFACES: dict[int, list[int]] = {}

# secondary_structure_usage: 2 == CALC_SECONDARY_STRUCTURE, so ribbons get
# sensible helices/strands even when the model has no header SS records.
_CALC_SECONDARY_STRUCTURE = 2


def _mesh_count(imol: int) -> int:
    """Number of extra meshes attached to a model.

    draw_mesh_state() returns -1 for an out-of-range index, so we probe
    upward until it does - there is no direct "how many meshes" call.
    """
    n = 0
    while coot.draw_mesh_state(imol, n) != -1:
        n += 1
    return n


def _show_rep(imol: int, style: str, colour_scheme: str, label: str) -> str:
    """Show a ribbon/surface representation, tracking the meshes it adds."""
    if coot is None:
        return f"Showing {label} for model {imol}"
    if not coot.use_graphics_interface_state():
        raise CommandError(f"{label} need the graphics window")
    tracked = _REPS.get((imol, style))
    if tracked:
        for idx in tracked:
            coot.set_draw_mesh(imol, idx, 1)
        return f"Showing {label} for model {imol}"
    before = _mesh_count(imol)
    coot.add_molecular_representation_py(
        imol, "//", colour_scheme, style, _CALC_SECONDARY_STRUCTURE)
    after = _mesh_count(imol)
    if after <= before:
        return f"Could not add {label} to model {imol}"
    _REPS[(imol, style)] = list(range(before, after))
    return f"Showing {label} for model {imol}"


def _hide_rep(imol: int, style: str, label: str) -> str:
    """Hide a previously shown ribbon/surface representation, if any."""
    idxs = _REPS.get((imol, style))
    if not idxs:
        return f"No {label} to hide for model {imol}"
    if coot is not None:
        for idx in idxs:
            coot.set_draw_mesh(imol, idx, 0)
    return f"Hiding {label} for model {imol}"


@command(template=["show ribbons", "show ribbons [of|for|in] model {model}"],
         examples=["show ribbons", "show ribbons for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"ribbons": ["ribbon"]},
         notes="Draws a ribbon (cartoon) representation of the whole model, "
               "coloured by chain. " + ACTIVE_MODEL_NOTE)
def show_ribbons(model: Optional[str] = None) -> str:
    """Show a ribbon representation of a model."""
    imol = resolve_model(model)
    return _show_rep(imol, "Ribbon", "Chain", "ribbons")


@command(template=["hide ribbons", "hide ribbons [of|for|in] model {model}"],
         examples=["hide ribbons", "hide ribbons for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"ribbons": ["ribbon"]},
         notes="Removes the ribbon representation added by 'show ribbons'. "
               + ACTIVE_MODEL_NOTE)
def hide_ribbons(model: Optional[str] = None) -> str:
    """Hide the ribbon representation of a model."""
    imol = resolve_model(model)
    return _hide_rep(imol, "Ribbon", "ribbons")


@command(template=["show surface", "show surface [of|for|in] model {model}"],
         synonyms={"surface": ["molecular surface"]},
         examples=["show surface", "show surface for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Draws a molecular surface for the whole model, coloured by "
               "chain. " + ACTIVE_MODEL_NOTE)
def show_surface(model: Optional[str] = None) -> str:
    """Show a molecular surface of a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Showing molecular surface for model {imol}"
    if not coot.use_graphics_interface_state():
        raise CommandError("a molecular surface needs the graphics window")
    tracked = [obj for obj in _SURFACES.get(imol, []) if not coot.is_closed_generic_object_p(obj)]
    if tracked:
        for obj in tracked:
            coot.set_display_generic_object(obj, 1)
        return f"Showing molecular surface for model {imol}"
    before = coot.number_of_generic_objects()
    coot.make_molecular_surface(imol, "//")
    _SURFACES[imol] = list(range(before, coot.number_of_generic_objects()))
    if not _SURFACES[imol]:
        return f"Could not add molecular surface to model {imol}"
    return f"Showing molecular surface for model {imol}"


@command(template=["hide surface", "hide surface [of|for|in] model {model}"],
         synonyms={"surface": ["molecular surface"]},
         examples=["hide surface", "hide surface for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Removes the molecular surface added by 'show surface'. "
               + ACTIVE_MODEL_NOTE)
def hide_surface(model: Optional[str] = None) -> str:
    """Hide the molecular surface of a model."""
    imol = resolve_model(model)
    if not _SURFACES.get(imol):
        return f"No molecular surface to hide for model {imol}"
    if coot is not None:
        for obj in _SURFACES[imol]:
            coot.set_display_generic_object(obj, 0)
    return f"Hiding molecular surface for model {imol}"


@command(template=["show contact dots", "show contact dots [of|for|in] model {model}"],
         synonyms={"contact dots": ["atom overlaps", "clash dots", "probe dots"]},
         examples=["show contact dots", "show contact dots for model 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Draws all-atom contact dots (clashes and close contacts) for the whole model, "
               "as Validate > Atom Overlaps does. " + ACTIVE_MODEL_NOTE)
def show_contact_dots(model: Optional[str] = None) -> str:
    """Show all-atom contact dots for a model."""
    imol = resolve_model(model)
    if coot is not None:
        if not coot.use_graphics_interface_state():
            raise CommandError("contact dots need the graphics window")
        coot.set_show_contact_dots(1)
        coot.coot_all_atom_contact_dots(imol)
    return f"Showing contact dots for model {imol}"


@command(template="hide contact dots",
         synonyms={"contact dots": ["atom overlaps", "clash dots", "probe dots"]},
         examples=["hide contact dots"],
         category=CATEGORY,
         notes="Hides the contact dots, as the Atom Overlaps toolbar toggle does.")
def hide_contact_dots() -> str:
    """Hide the contact dots."""
    if coot is not None:
        coot.set_show_contact_dots(0)
    return "Hiding contact dots"


@command(template="show symmetry",
         examples=["show symmetry"],
         category=CATEGORY)
def show_symmetry(**_: Optional[str]) -> str:
    """Show symmetry-related molecules."""
    if coot is not None:
        coot.set_show_symmetry_master(1)
    return "Showing symmetry"


@command(template="hide symmetry",
         examples=["hide symmetry"],
         category=CATEGORY)
def hide_symmetry(**_: Optional[str]) -> str:
    """Hide symmetry-related molecules."""
    if coot is not None:
        coot.set_show_symmetry_master(0)
    return "Hiding symmetry"
