# coot_commands/commands/display.py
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

"""Commands that show and hide models and maps."""

from __future__ import annotations

import re
from typing import List, Optional

from coot_commands.registry import command
from coot_commands import residues as res_mod
from coot_commands.types import (resolve_model, resolve_map, ArgType, CommandError,
                                 loaded_maps, loaded_models,
                                 ACTIVE_MODEL_NOTE, ACTIVE_MAP_NOTE)

try:
    import coot
except ImportError:
    coot = None  


CATEGORY = "Look"


@command(template="show model [{model}]",
         examples=["show model 0", "show model"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"show": ["display"]},
         notes=ACTIVE_MODEL_NOTE)
def show_model(model: Optional[str] = None) -> str:
    """Show (display) a model."""
    imol = resolve_model(model)
    if coot is not None:
        coot.set_mol_displayed(imol, 1)
        coot.set_mol_active(imol, 1)
    return f"Showing model {imol}"


@command(template="hide model [{model}]",
         examples=["hide model 0", "hide model"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"hide": ["undisplay"]},
         notes=ACTIVE_MODEL_NOTE)
def hide_model(model: Optional[str] = None) -> str:
    """Hide (undisplay) a model."""
    imol = resolve_model(model)
    if coot is not None:
        coot.set_mol_displayed(imol, 0)
        coot.set_mol_active(imol, 0)
    return f"Hiding model {imol}"


@command(template="show map [{map}]",
         examples=["show map 1", "show map"],
         category=CATEGORY,
         arg_types={"map": ArgType.MAP},
         synonyms={"show": ["display"]},
         notes=ACTIVE_MAP_NOTE)
def show_map(map: Optional[str] = None) -> str:
    """Show (display) a map."""
    imol = resolve_map(map)
    if coot is not None:
        coot.set_map_displayed(imol, 1)
    return f"Showing map {imol}"


@command(template="hide map [{map}]",
         examples=["hide map 1", "hide map"],
         category=CATEGORY,
         arg_types={"map": ArgType.MAP},
         synonyms={"hide": ["undisplay"]},
         notes=ACTIVE_MAP_NOTE)
def hide_map(map: Optional[str] = None) -> str:
    """Hide (undisplay) a map."""
    imol = resolve_map(map)
    if coot is not None:
        coot.set_map_displayed(imol, 0)
    return f"Hiding map {imol}"


_NUMBERS = r"\d+(?:(?:,| and|, and) \d+)*"


def _which(numbers: Optional[str], loaded: List[str], kind: str) -> List[int]:
    """The molecules a plural command acts on: the listed ones, or every loaded one."""
    if not numbers:
        if not loaded:
            raise CommandError(f"no {kind}s are loaded")
        return [int(i) for i in loaded]
    chosen = [int(n) for n in re.findall(r"\d+", numbers)]
    missing = [str(n) for n in chosen if str(n) not in loaded]
    if missing:
        raise CommandError(f"{', '.join(missing)} {'is not a' if len(missing) == 1 else 'are not'} "
                           f"{kind}{'' if len(missing) == 1 else 's'} - loaded {kind}s: "
                           f"{', '.join(loaded) or 'none'}")
    return chosen


def _named(imols: List[int], numbers: Optional[str], kind: str) -> str:
    listed = ", ".join(str(i) for i in imols[:-1]) + (" and " if len(imols) > 1 else "") + str(imols[-1])
    if numbers or len(imols) == 1:
        return f"{kind}{'s' if len(imols) > 1 else ''} {listed}"
    return f"all {len(imols)} {kind}s ({listed})"


def _set_displayed(numbers: Optional[str], models: bool, shown: bool) -> str:
    kind = "model" if models else "map"
    imols = _which(numbers, loaded_models() if models else loaded_maps(), kind)
    for imol in imols:
        if models:
            coot.set_mol_displayed(imol, 1 if shown else 0)
            coot.set_mol_active(imol, 1 if shown else 0)
        else:
            coot.set_map_displayed(imol, 1 if shown else 0)
    return f"{'Showing' if shown else 'Hiding'} {_named(imols, numbers, kind)}"


@command(template="show [all] [the] models [{models=" + _NUMBERS + "}]",
         examples=["show models", "show models 0 and 2"],
         category=CATEGORY,
         synonyms={"show": ["display"]},
         notes="Shows every model, or the ones listed.")
def show_models(models: Optional[str] = None) -> str:
    """Show (display) several models."""
    return _set_displayed(models, True, True)


@command(template="hide [all] [the] models [{models=" + _NUMBERS + "}]",
         examples=["hide models", "hide models 0 and 2"],
         category=CATEGORY,
         synonyms={"hide": ["undisplay"]},
         notes="Hides every model, or the ones listed.")
def hide_models(models: Optional[str] = None) -> str:
    """Hide (undisplay) several models."""
    return _set_displayed(models, True, False)


@command(template="show [all] [the] maps [{maps=" + _NUMBERS + "}]",
         examples=["show maps", "show maps 1 and 3"],
         category=CATEGORY,
         synonyms={"show": ["display"]},
         notes="Shows every map, or the ones listed.")
def show_maps(maps: Optional[str] = None) -> str:
    """Show (display) several maps."""
    return _set_displayed(maps, False, True)


@command(template="hide [all] [the] maps [{maps=" + _NUMBERS + "}]",
         examples=["hide maps", "hide maps 1 and 3"],
         category=CATEGORY,
         synonyms={"hide": ["undisplay"]},
         notes="Hides every map, or the ones listed.")
def hide_maps(maps: Optional[str] = None) -> str:
    """Hide (undisplay) several maps."""
    return _set_displayed(maps, False, False)


@command(template="show [the] (unit cell) [{model}]",
         examples=["show unit cell", "show unit cell 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"unit cell": ["cell"], "show": ["display"]},
         notes="Shows the crystallographic unit cell box for the model. "
               + ACTIVE_MODEL_NOTE)
def show_cell(model: Optional[str] = None) -> str:
    """Show the unit cell of a model."""
    imol = resolve_model(model)
    if coot is not None:
        if coot.has_unit_cell_state(imol) == 0:
            return f"Model {imol} has no unit cell"
        coot.set_show_unit_cell(imol, 1)
    return f"Showing the unit cell of model {imol}"


@command(template="hide [the] (unit cell) [{model}]",
         examples=["hide unit cell", "hide unit cell 0"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         synonyms={"unit cell": ["cell"], "hide": ["undisplay"]},
         notes="Hides the unit cell box for the model. " + ACTIVE_MODEL_NOTE)
def hide_cell(model: Optional[str] = None) -> str:
    """Hide the unit cell of a model."""
    imol = resolve_model(model)
    if coot is not None:
        coot.set_show_unit_cell(imol, 0)
    return f"Hiding the unit cell of model {imol}"


@command(template="show only [the] active",
         examples=["show only active"],
         category=CATEGORY,
         synonyms={"show": ["display"]},
         notes="Hides every model except the active one.")
def display_only_active(**_: Optional[str]) -> str:
    """Show only the active model, hiding the others."""
    if coot is not None:
        coot.display_only_active()
    return "Showing only the active model"


@command(template="show [residue] environment [of|around] [{sel}]",
         examples=["show environment", "show environment of A89"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         synonyms={"show": ["display"]},
         notes="Shows the environment distances (contacts and H-bonds) around one "
               "residue, centring on it. With none named, uses the active residue "
               "(the one at the centre of the screen).")
def show_environment(sel: Optional[str] = None) -> str:
    """Show the environment distances around a residue."""
    if coot is None:
        return "Showing the residue environment"
    by_model = res_mod.residues(sel)
    if res_mod.count(by_model) != 1:
        raise CommandError(f"the environment is shown around one residue, and {sel} is "
                           f"{res_mod.count(by_model)} - name one, e.g. 'show environment of A89'")
    (imol, [spec]), = by_model.items()
    coot.set_go_to_atom_molecule(imol)
    coot.set_go_to_atom_from_res_spec_py(list(spec))
    coot.set_show_environment_distances(1)
    return f"Showing the environment of {res_mod.name(spec)} of model {imol}"


@command(template="hide [residue] environment",
         examples=["hide residue environment", "hide environment"],
         category=CATEGORY,
         synonyms={"hide": ["undisplay"]},
         notes="Hides the residue environment distances.")
def hide_environment(**_: Optional[str]) -> str:
    """Hide the residue environment distances."""
    if coot is not None:
        coot.set_show_environment_distances(0)
    return "Hiding the residue environment"