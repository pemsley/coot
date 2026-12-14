# coot_commands/commands/selection.py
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

"""Named atom selections: PyMOL-style algebra mixed with CIDs.

Registered after every other command module, so these broad patterns only
see text no other command claimed; a handler raises NoMatch when its target
is not a selection.
"""

from __future__ import annotations

import os
from typing import Dict, List, Optional, Tuple

from coot_commands import focus
from coot_commands import residues as res_mod
from coot_commands.registry import command
from coot_commands.types import (ArgType, CommandError, NoMatch, _require_coot,
                                 resolve_colour, resolve_selection,
                                 selection_names)

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Select"

SELECTION_NOTE = ("A selection is a name made with 'create selection', or a description such as "
                  "'residues near the ligand', 'chain A side chains', 'A45 and A50', "
                  "'waters within 3.5 Å of A45', 'Ramachandran outliers in chain B' or a CID like "
                  "'//A/40-50/CA' or '/0/A/45' (the CID model field is the Coot model number).")

_PICK_MODES = {"atom": 0, "residue": 1, "chain": 2}

_STICK_STYLES = {"sticks": 1, "ball and stick": 2}

_MESH_STYLES = {"ribbon": "Ribbon", "cartoon": "Ribbon", "surface": "MolecularSurface"}

_PALETTE: List[Tuple[float, float, float]] = []


def _counts(sel: str) -> Tuple[int, int, List[int]]:
    c = _require_coot()
    specs = c.selection_residue_specs_py(sel) or {}
    n_residues = sum(len(v) for v in specs.values())
    return c.count_atoms_in_selection(sel), n_residues, sorted(specs)


def _plural(n: int, word: str) -> str:
    return f"{n} {word}" + ("" if n == 1 else "s")


def _summary(sel: str) -> str:
    n_atoms, n_residues, models = _counts(sel)
    if n_atoms <= 0:
        return "no atoms"
    where = ("model " if len(models) == 1 else "models ") + ", ".join(str(m) for m in models)
    return f"{_plural(n_atoms, 'atom')} ({_plural(n_residues, 'residue')}) in {where}"


def _cids(sel: str) -> Dict[int, List[str]]:
    return {int(imol): list(cids) for imol, cids in (_require_coot().selection_cids_py(sel) or {}).items()}


def _residue_specs(sel: str) -> Dict[int, list]:
    return {int(imol): list(specs) for imol, specs in (_require_coot().selection_residue_specs_py(sel) or {}).items()}


SELECTION_LANGUAGE_NOTE = (
    "Things: everything, chain A, chains A and B, residues 40 to 50, A40 to A50, A45, histidines, "
    "HIS residues, CA atoms, sulfur atoms, protein, nucleic acid, ligands, carbohydrates, waters, ions, "
    "metals, hydrogens, "
    "main chain, side chains, helices, strands, loops, N-terminus, C-terminus, alternate "
    "conformations, this residue, residues on screen, Ramachandran outliers, rotamer outliers, "
    "clashes, poorly fitting residues, missing atoms, B-factor above 60, occupancy below 1, model 1. "
    "Joining: 'and' between things of the same kind lists them (A45 and A50 is both residues), "
    "otherwise it narrows (chain A and side chains); 'or' and commas add; 'except' removes; "
    "brackets group. Nearby: 'residues near X' (within 5 Å, X excluded), "
    "'residues within 4 Å of X', 'chains containing HEM', 'side chains of residues 40 to 50'. "
    "Starting with 'residues' or 'chains' gives whole residues or chains. ")


def _store(name: str, expression: str) -> None:
    c = _require_coot()
    if c.select_atoms(name, expression) < 0:
        raise CommandError(f"Couldn't select {expression!r}: {c.selection_last_error()}")


@command(template="select {expression}",
         examples=["select residues near the ligand", "select chain A side chains",
                   "select Ramachandran outliers in chain B"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION},
         notes="Replaces the current unnamed selection (sele) and highlights it. Use 'create "
               "selection called NAME with ...' to keep a selection under a name. "
               + SELECTION_LANGUAGE_NOTE + SELECTION_NOTE)
def select(expression: str) -> str:
    """Select atoms and highlight them."""
    _store("sele", expression)
    return f"Selected {_summary('sele')}"


@command(template="create [a] [new] selection called {name} with|from|of {expression}",
         synonyms={"create": ["make"], "called": ["named"], "with": ["containing"]},
         examples=["create selection called site with residues near the ligand",
                   "create a selection called pocket from A40 to A50 and the ligand"],
         category=CATEGORY,
         arg_types={"name": ArgType.NAME, "expression": ArgType.SELECTION},
         notes="Stores the atoms under the name, makes it the current selection and highlights it. "
               "The name can then be used wherever a selection is accepted. "
               + SELECTION_LANGUAGE_NOTE + SELECTION_NOTE)
def create_selection(name: str, expression: str) -> str:
    """Create a named selection."""
    _store(name, expression)
    return f"Created selection {name}: {_summary(name)}"


def _target(name: Optional[str]) -> str:
    target = name or _require_coot().current_selection()
    if target not in selection_names():
        if name:
            raise NoMatch(f"no selection called {name}")
        raise CommandError("Nothing is selected")
    return target


def _changed(n: int, target: str) -> str:
    if n < 0:
        raise CommandError(f"Couldn't change {target}: {_require_coot().selection_last_error()}")
    return f"{target} now has {_summary(target)}"


@command(template="name this selection {name}",
         synonyms={"name": ["call"], "this": ["the", "current"]},
         examples=["name this selection pocket"],
         category=CATEGORY,
         arg_types={"name": ArgType.NAME},
         notes="Keeps the current selection (for example one picked with Ctrl-click) under a name.")
def name_selection(name: str) -> str:
    """Give the current selection a name."""
    c = _require_coot()
    current = _target(None)
    if c.copy_selection(current, name) < 0:
        raise CommandError(f"Couldn't name the selection {name}: {c.selection_last_error()}")
    return f"Named the selection {name}: {_summary(name)}"


@command(template=["add {expression} to [the] selection",
                   "add {expression} to [the] [selection] {name}"],
         examples=["add A50 to the selection", "add waters near the ligand to pocket"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION, "name": ArgType.SELECTION_NAME},
         notes="With 'the selection', adds to the current selection. " + SELECTION_NOTE)
def add_to_selection(expression: str, name: Optional[str] = None) -> str:
    """Add atoms to a selection."""
    target = name or _require_coot().current_selection()
    if name and name not in selection_names():
        raise NoMatch(f"no selection called {name}")
    return _changed(_require_coot().add_to_selection(target, expression), target)


@command(template=["remove {expression} from [the] selection",
                   "remove {expression} from [the] [selection] {name}"],
         synonyms={"remove": ["take"], "from": ["out of"]},
         examples=["remove A50 from the selection", "remove hydrogens from pocket"],
         category=CATEGORY,
         arg_types={"expression": ArgType.SELECTION, "name": ArgType.SELECTION_NAME},
         notes="Only changes the selection; the atoms stay in the model. " + SELECTION_NOTE)
def remove_from_selection(expression: str, name: Optional[str] = None) -> str:
    """Remove atoms from a selection."""
    target = _target(name)
    return _changed(_require_coot().remove_from_selection(target, expression), target)


@command(template=["grow [the] selection by {distance}[Å|a|angstrom|angstroms]",
                   "grow {name} by {distance}[Å|a|angstrom|angstroms]"],
         synonyms={"grow": ["expand", "extend"]},
         examples=["grow the selection by 3 Å", "grow pocket by 2"],
         category=CATEGORY,
         arg_types={"name": ArgType.SELECTION_NAME, "distance": ArgType.NUMBER},
         notes="Adds every residue with an atom within the distance of the selection.")
def grow_selection(distance: str, name: Optional[str] = None) -> str:
    """Grow a selection by whole residues within a distance."""
    target = _target(name)
    return _changed(_require_coot().grow_selection(target, float(distance)), target)


@command(template=["invert [the] selection", "invert {name}"],
         examples=["invert the selection", "invert pocket"],
         category=CATEGORY,
         arg_types={"name": ArgType.SELECTION_NAME})
def invert_selection(name: Optional[str] = None) -> str:
    """Select everything that isn't selected, and nothing that is."""
    target = _target(name)
    return _changed(_require_coot().invert_selection(target), target)


@command(template="deselect [{name}]",
         synonyms={"deselect": ["forget", "forget selection", "clear selection", "clear the selection"]},
         examples=["deselect site", "deselect"],
         category=CATEGORY,
         arg_types={"name": ArgType.SELECTION_NAME},
         notes="With no name, forgets the current selection. The atoms are not changed.")
def deselect(name: Optional[str] = None) -> str:
    """Forget a named selection."""
    c = _require_coot()
    name = name or c.current_selection()
    if name not in selection_names():
        raise CommandError(f"No selection called {name}")
    c.deselect(name)
    return f"Forgot selection {name}"


@command(template="clear [all] selections",
         examples=["clear selections"],
         category=CATEGORY)
def clear_selections() -> str:
    """Forget every named selection."""
    _require_coot().clear_all_selections()
    return "Cleared all selections"


@command(template="list [all] selections",
         synonyms={"list": ["show"]},
         examples=["list selections"],
         category=CATEGORY)
def list_selections() -> str:
    """List the named selections."""
    c = _require_coot()
    names = selection_names()
    if not names:
        return "No selections"
    current = c.current_selection()
    lines = []
    for name in names:
        expression = c.selection_expression_py(name) or "picked with the mouse"
        marker = "*" if name == current else " "
        lines.append(f"{marker} {name}: {_summary(name)} - {expression}")
    return "\n".join(lines)


@command(template="set selection mode [to] {mode=atoms?|residues?|chains?}",
         synonyms={"selection": ["pick", "click"]},
         examples=["set selection mode residues", "set selection mode atoms"],
         category=CATEGORY,
         arg_types={"mode": ("atoms", "residues", "chains")},
         notes="What a Ctrl-click in the graphics adds to or removes from the current selection.")
def set_selection_mode(mode: str) -> str:
    """Choose whether a Ctrl-click selects atoms, residues or chains."""
    key = mode.rstrip("s")
    _require_coot().set_selection_pick_mode(_PICK_MODES[key])
    return f"Ctrl-click now selects {key}s"


_AMINO_ACIDS = frozenset("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET MSE PHE PRO SER THR TRP "
                         "TYR VAL".split())
_NUCLEOTIDES = frozenset("A C G U DA DC DG DT".split())
_WATERS = frozenset(("HOH", "WAT", "DOD"))
_IONS = frozenset("ZN MG CA NA K CL MN FE CU NI CO CD HG IOD BR".split())
_CARBOHYDRATES = frozenset("NAG NDG NGA A2G MAN BMA GLC BGC GAL GLA FUC FUL XYP XYS SIA SLB NGC NGE GCU BDP "
                           "IDR GCS FRU SUC MAL LAT TRE KDO RAM RHA ARA AHR RIB TYV MMA".split())


def _range(chain: str, lo: int, hi: int) -> str:
    span = str(lo) if lo == hi else f"{lo}-{hi}"
    return f"{chain}/{span}" if chain else f"residue{'' if lo == hi else 's'} {span}"


def _ranges(residues: List[Tuple[str, int]]) -> str:
    runs: List[List] = []
    for chain, resno in residues:
        if runs and runs[-1][0] == chain and resno == runs[-1][2] + 1:
            runs[-1][2] = resno
        else:
            runs.append([chain, resno, resno])
    return ", ".join(_range(*run) for run in runs)


def _residue_label(chain: str, resno: int, name: str) -> str:
    return f"{chain}/{resno} {name}" if chain else f"{name} {resno}"


def _describe(sel: str, label: str) -> str:
    c = _require_coot()
    lines = [f"{label}: {_summary(sel)}"]
    by_model = _residue_specs(sel)
    for imol, specs in sorted(by_model.items()):
        groups: Dict[str, list] = {"protein": [], "nucleic acid": [], "carbohydrates": [], "ligands": [],
                                   "ions": [], "waters": []}
        for chain, resno, ins in specs:
            name = c.residue_name(imol, chain, resno, ins) or ""
            group = ("protein" if name in _AMINO_ACIDS else "nucleic acid" if name in _NUCLEOTIDES
                     else "waters" if name in _WATERS else "ions" if name in _IONS
                     else "carbohydrates" if name in _CARBOHYDRATES else "ligands")
            groups[group].append((chain, resno, name))
        prefix = f"model {imol} " if len(by_model) > 1 else ""
        for group, members in groups.items():
            if not members:
                continue
            if group in ("protein", "nucleic acid"):
                detail = _ranges([(chain, resno) for chain, resno, _ in members])
                lines.append(f"  • {prefix}{group}: {_plural(len(members), 'residue')} - {detail}")
            elif group == "waters":
                lines.append(f"  • {prefix}{_plural(len(members), 'water')}")
            else:
                detail = ", ".join(_residue_label(chain, resno, name) for chain, resno, name in members[:10])
                more = f" and {len(members) - 10} more" if len(members) > 10 else ""
                lines.append(f"  • {prefix}{group}: {detail}{more}")
    return "\n".join(lines)


@command(template=["describe [the] selection", "describe [selection] {sel}"],
         synonyms={"describe": ["count", "what's in", "what is in"]},
         examples=["describe the selection", "describe pocket", "describe waters near the ligand"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Lists what a selection contains - protein and nucleic acid as residue ranges, "
               "carbohydrates, ligands and ions by name, waters as a count - without changing anything. "
               "'describe the selection' describes the current selection. " + SELECTION_NOTE)
def describe_selection(sel: Optional[str] = None) -> str:
    """Describe what a selection contains."""
    if not sel:
        target = _target(None)
        return _describe(target, target)
    resolve_selection(sel)
    return _describe(sel, sel if sel in selection_names() else f"{sel[0].upper()}{sel[1:]}")


@command(template="go to [selection] {sel}",
         synonyms={"go to": ["zoom to", "zoom on", "zoom", "centre on", "goto", "show me"]},
         examples=["go to pocket", "go to the selection", "go to residues near the ligand"],
         category="Go to",
         arg_types={"sel": ArgType.SELECTION},
         notes=SELECTION_NOTE)
def zoom_selection(sel: str) -> str:
    """Centre on a selection and zoom out until all of it is on screen."""
    by_model = res_mod.residues(sel)
    c = _require_coot()
    x, y, z, extent = c.selection_centre_and_extent_py(sel)
    if res_mod.count(by_model) == 1:
        (imol, [(chain, resno, ins)]), = by_model.items()
        c.set_go_to_atom_molecule(imol)
        c.set_go_to_atom_from_res_spec_py([chain, resno, ins])
        focus.show_residue(imol, chain, resno, ins)
        if c.count_atoms_in_selection(sel) == 1:
            c.set_rotation_centre(x, y, z)
        c.graphics_draw()
        return f"Centred on {res_mod.name((chain, resno, ins))} of model {imol}"
    c.set_rotation_centre(x, y, z)
    c.set_zoom(focus.zoom_for_extent(extent, focus.PADDING_SPAN))
    c.graphics_draw()
    return f"Centred on {sel}"


@command(template="colour [selection] {sel} {colour}",
         examples=["colour pocket red", "colour chain B side chains orange"],
         category="Look",
         arg_types={"sel": ArgType.SELECTION, "colour": ArgType.COLOUR},
         notes="Switches the model to user-defined colours. " + SELECTION_NOTE)
def colour_selection(sel: str, colour: str) -> str:
    """Colour the atoms of a selection."""
    resolve_selection(sel)
    c = _require_coot()
    rgb = resolve_colour(colour)
    if rgb not in _PALETTE:
        _PALETTE.append(rgb)
    index = _PALETTE.index(rgb)
    c.set_user_defined_colours_py([(i, list(col)) for i, col in enumerate(_PALETTE)])
    for imol, cids in _cids(sel).items():
        c.set_user_defined_atom_colour_by_selection_py(imol, [(cid, index) for cid in cids])
        c.graphics_to_user_defined_atom_colours_all_atoms_representation(imol)
    return f"Coloured {sel} {colour}"


@command(template="show {sel} as [a] {style=sticks|ball-and-stick|ball and stick|ribbon|surface}",
         examples=["show the ligand as sticks", "show chain A as ribbon", "show pocket as a surface"],
         category="Look",
         arg_types={"sel": ArgType.SELECTION, "style": ("sticks", "ribbon", "surface", "ball-and-stick")},
         notes=SELECTION_NOTE)
def show_representation(sel: str, style: str) -> str:
    """Draw a selection as sticks, ball and stick, ribbon or surface."""
    style = style.replace("-", " ")
    resolve_selection(sel)
    c = _require_coot()
    for imol, cids in _cids(sel).items():
        for cid in cids:
            if style in _STICK_STYLES:
                c.additional_representation_by_string(imol, cid, _STICK_STYLES[style], 1, 8.0, 1)
            else:
                c.add_molecular_representation_py(imol, cid, "colorRampChainsScheme", _MESH_STYLES[style], 2)
    c.graphics_draw()
    return f"Showing {style} for {sel}"


@command(template="hide [selection] {sel}",
         examples=["hide waters", "hide hydrogens in chain A"],
         category="Look",
         arg_types={"sel": ArgType.SELECTION},
         notes="Stops drawing the selected atoms; 'show' with the same selection brings back "
               "every hidden atom of those models. " + SELECTION_NOTE)
def hide_selection(sel: str) -> str:
    """Hide the atoms of a selection."""
    resolve_selection(sel)
    c = _require_coot()
    for imol, cids in _cids(sel).items():
        c.add_to_non_drawn_bonds(imol, "||".join(cids))
    c.graphics_draw()
    return f"Hid {sel}"


@command(template="show [selection] {sel}",
         examples=["show hydrogens"],
         category="Look",
         arg_types={"sel": ArgType.SELECTION},
         notes="Draws again every hidden atom of the models in the selection. " + SELECTION_NOTE)
def show_selection(sel: str) -> str:
    """Show hidden atoms again."""
    resolve_selection(sel)
    c = _require_coot()
    models = sorted(_cids(sel))
    for imol in models:
        c.clear_non_drawn_bonds(imol)
    c.graphics_draw()
    return "Showing all atoms of " + ", ".join(f"model {imol}" for imol in models)


@command(template="delete [selection] {sel}",
         synonyms={"delete": ["remove"]},
         examples=["delete pocket", "delete waters within 2 Å of the ligand"],
         category="Build & edit",
         arg_types={"sel": ArgType.SELECTION},
         notes="Deletes the selected atoms from the model (undo brings them back); whole residues "
               "are deleted as residues. Use 'deselect' to forget a selection instead. "
               + SELECTION_NOTE)
def delete_selection(sel: str) -> str:
    """Delete the atoms of a selection from the model."""
    resolve_selection(sel)
    c = _require_coot()
    atoms = {int(imol): list(specs) for imol, specs in (c.selection_atom_specs_py(sel) or {}).items()}
    n_atoms = 0
    for imol, specs in atoms.items():
        by_residue: Dict[tuple, list] = {}
        for spec in specs:
            by_residue.setdefault((spec[0], spec[1], spec[2]), []).append(spec)
        whole = []
        for (chain, resno, ins), residue_atoms in by_residue.items():
            info = c.residue_info_py(imol, chain, resno, ins) or []
            if len(residue_atoms) >= len(info):
                whole.append([chain, resno, ins])
            else:
                for spec in residue_atoms:
                    c.delete_atom(imol, chain, resno, ins, spec[3], spec[4])
        if whole:
            c.delete_residues_py(imol, whole)
        n_atoms += len(specs)
    if sel in selection_names():
        c.deselect(sel)
    return f"Deleted {_plural(n_atoms, 'atom')} in {sel} (undo to restore)"


@command(template="copy [selection] {sel} to|into [a] new model",
         synonyms={"copy": ["extract"], "to": ["as"], "model": ["molecule"]},
         examples=["copy pocket to a new model"],
         category="Files & models",
         arg_types={"sel": ArgType.SELECTION},
         notes=SELECTION_NOTE)
def copy_selection(sel: str) -> str:
    """Copy a selection into a new model."""
    resolve_selection(sel)
    c = _require_coot()
    made = [c.new_molecule_by_atom_selection(imol, "||".join(cids)) for imol, cids in _cids(sel).items()]
    return "Copied " + sel + " to " + ", ".join(f"model {imol}" for imol in made if imol >= 0)


@command(template=r"save {sel} as|to {path=\S+\.(?:pdb|ent|cif|mmcif)}",
         synonyms={"save": ["write"]},
         examples=["save pocket as pocket.pdb", "save chain A side chains to sidechains.cif"],
         category="Files & models",
         arg_types={"sel": ArgType.SELECTION, "path": ArgType.PATH},
         notes="Writes PDB or mmCIF by the file extension. The selection must be in one model. "
               + SELECTION_NOTE)
def save_selection(sel: str, path: str) -> str:
    """Save the atoms of a selection to a coordinates file."""
    resolve_selection(sel)
    c = _require_coot()
    full_path = os.path.expanduser(path)
    n = c.write_selection_to_file(sel, full_path)
    if n < 0:
        raise CommandError(f"Couldn't save {sel}: {c.selection_last_error()}")
    return f"Saved {_plural(n, 'atom')} of {sel} to {full_path}"
