# coot_commands/commands/model_edit.py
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

"""Commands that build and edit the model: add, delete, mutate, rotamer fitting."""

from __future__ import annotations

from typing import Optional

from coot_commands import residues as res_mod
from coot_commands.registry import command
from coot_commands.types import ArgType, CommandError, CONFIRM_NOTE

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Build & edit"

_SEL = {"sel": ArgType.SELECTION}
_NOTE = " " + res_mod.RESIDUES_NOTE + " " + CONFIRM_NOTE


def _per_residue(sel: Optional[str], confirm: Optional[str], verb: str, done: str, act,
                 command: Optional[str] = None, needs_map: bool = False) -> str:
    if coot is None:
        return f"{done} {sel or 'the active residue'}"
    by_model = res_mod.residues(sel)
    if needs_map:
        _refinement_map()
    command = command or (f"{verb} {sel}" if sel else verb)
    return res_mod.check_size(by_model, verb, command, confirm) or res_mod.each(by_model, act, done)


_ONE_LETTER = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
               "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
               "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


def _refinement_map() -> int:
    imol_map = coot.imol_refinement_map()
    if imol_map < 0:
        raise CommandError("no map set for fitting - open a map first")
    return imol_map


@command(template="replace [{sel}] with|to|into {restype=[A-Za-z]{1,3}} [{confirm=confirm}]",
         examples=["replace A72 with ALA", "replace residues 40 to 45 in chain A with GLY",
                   "replace with ALA"],
         category=CATEGORY,
         arg_types=_SEL,
         synonyms={"replace": ["mutate"]},
         notes="Mutates every residue of the selection to the given (1- or 3-letter) type and, "
               "when a refinement map is set, auto-fits the new side chain, as the Mutate menu "
               "does." + _NOTE)
def replace_residue(restype: str, sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Mutate residues to another type and auto-fit them."""
    target = _ONE_LETTER.get(restype.upper(), restype.upper()) if len(restype) == 1 else restype.upper()

    def act(imol, chain, resno, ins):
        where = f"{res_mod.name((chain, resno, ins))} of model {imol}"
        if coot.mutate(imol, chain, resno, ins, target) != 1:
            raise CommandError(f"couldn't mutate {where} to {target}")
        imol_map = coot.imol_refinement_map()
        if imol_map < 0:
            return f"Mutated {where} to {target}"
        coot.auto_fit_best_rotamer(imol, chain, resno, ins, "", imol_map, 1, 2.0)
        if coot.mutate_auto_fit_do_post_refine_state():
            from coot_commands.commands.refine import _immediately
            _immediately(lambda: coot.refine_zone(imol, chain, resno, resno, ""))
        return f"Mutated {where} to {target} and auto-fitted it"
    return _per_residue(sel, confirm, "mutate", f"Mutated to {target}:", act,
                        f"replace {sel or ''} with {target}".replace("  ", " "))


@command(template="add altconf [to] [{sel}] [{confirm=confirm}]",
         examples=["add altconf A72", "add altconf"],
         category=CATEGORY,
         arg_types=_SEL,
         synonyms={"add": ["build"],
                   "altconf": ["altconformer", "altconformation", "alt conformer", "alt conformation"]},
         notes="Adds an alternate conformer to every residue of the selection." + _NOTE)
def add_altconf(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Add alternate conformations to residues."""
    def act(imol, chain, resno, ins):
        where = f"{res_mod.name((chain, resno, ins))} of model {imol}"
        n_before = len(coot.residue_info_py(imol, chain, resno, ins) or [])
        coot.add_alt_conf_py(imol, chain, resno, ins, "", 0)
        if len(coot.residue_info_py(imol, chain, resno, ins) or []) <= n_before:
            raise CommandError(f"couldn't add an alternate conformer to {where}")
        return f"Added an alternate conformer to {where}"
    return _per_residue(sel, confirm, "add altconf to", "Added alternate conformers to", act)


@command(template="autofit [rotamer] [{sel}] [{confirm=confirm}]",
         examples=["autofit A72", "autofit rotamer outliers in chain A", "autofit"],
         category=CATEGORY,
         arg_types=_SEL,
         notes="Auto-fits the best rotamer for every residue of the selection against the "
               "refinement map (open a map first)." + _NOTE)
def autofit_rotamer(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Auto-fit the best rotamer for residues."""
    def act(imol, chain, resno, ins):
        score = coot.auto_fit_best_rotamer(imol, chain, resno, ins, "", _refinement_map(), 1, 2.0)
        return f"Auto-fitted {res_mod.name((chain, resno, ins))} of model {imol} (rotamer score {score:.3g})"
    return _per_residue(sel, confirm, "autofit", "Auto-fitted", act, needs_map=True)


@command(template="backrub [rotamer] [{sel}] [{confirm=confirm}]",
         examples=["backrub A89", "backrub"],
         category=CATEGORY,
         arg_types=_SEL,
         notes="Applies a backrub rotamer fit to every residue of the selection." + _NOTE)
def backrub_residue(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Apply a backrub rotamer fit to residues."""
    def act(imol, chain, resno, ins):
        where = f"{res_mod.name((chain, resno, ins))} of model {imol}"
        if not coot.backrub_rotamer(imol, chain, resno, ins, ""):
            raise CommandError(f"couldn't backrub {where} (backrub needs a refinement map)")
        return f"Backrub-fitted {where}"
    return _per_residue(sel, confirm, "backrub", "Backrub-fitted", act)


@command(template="add OXT [to|on] [{sel}] [{confirm=confirm}]",
         examples=["add OXT to A89", "add OXT to C-termini", "add OXT"],
         category=CATEGORY,
         arg_types=_SEL,
         notes="Adds a terminal OXT oxygen to every residue of the selection (usually "
               "chain C-termini)." + _NOTE)
def add_oxt(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Add terminal OXT atoms to residues."""
    def act(imol, chain, resno, ins):
        where = f"{res_mod.name((chain, resno, ins))} of model {imol}"
        if coot.add_OXT_to_residue(imol, chain, resno, ins) != 1:
            raise CommandError(f"couldn't add OXT to {where}")
        return f"Added OXT to {where}"
    return _per_residue(sel, confirm, "add OXT to", "Added OXT to", act)


@command(template="add terminal residue [to|on|onto] [{sel}] [as {restype=[A-Za-z]{1,3}}] [{confirm=confirm}]",
         examples=["add terminal residue to A89", "add terminal residue",
                   "add terminal residue to A89 as ALA"],
         category=CATEGORY,
         arg_types=_SEL,
         notes="Builds a new residue onto the end of a chain, attached to each terminal "
               "residue of the selection and fitted against the refinement map. The type "
               "defaults to 'auto' (guessed from any sequence); add 'as ALA' to force one."
               + _NOTE)
def add_terminal_residue(sel: Optional[str] = None, restype: Optional[str] = None,
                         confirm: Optional[str] = None) -> str:
    """Add a terminal residue onto the end of a chain."""
    rtype = restype.upper() if restype else "auto"
    suffix = f" ({rtype})" if rtype != "auto" else ""

    def act(imol, chain, resno, ins):
        where = f"{res_mod.name((chain, resno, ins))} of model {imol}"
        if not coot.add_terminal_residue(imol, chain, resno, rtype, 1):
            raise CommandError(f"could not add a terminal residue to {where}")
        return f"Added a terminal residue{suffix} to {where}"
    command = f"add terminal residue to {sel}" if sel else "add terminal residue"
    return _per_residue(sel, confirm, "add terminal residue to", f"Added terminal residues{suffix} to", act,
                        command + (f" as {rtype}" if restype else ""))


@command(template="pepflip [{sel}] [{confirm=confirm}]",
         examples=["pepflip A89", "pepflip"],
         category=CATEGORY,
         arg_types=_SEL,
         notes="Flips the peptide bond following every residue of the selection by 180." + _NOTE)
def pepflip_residue(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Flip the peptides following residues."""
    def act(imol, chain, resno, ins):
        where = f"{res_mod.name((chain, resno, ins))} of model {imol}"
        before = coot.residue_info_py(imol, chain, resno, ins)
        coot.pepflip(imol, chain, resno, ins, "")
        if coot.residue_info_py(imol, chain, resno, ins) == before:
            raise CommandError(f"couldn't flip the peptide at {where}")
        return f"Flipped the peptide at {where}"
    return _per_residue(sel, confirm, "pepflip", "Flipped the peptides at", act)


@command(template="add water [here]",
         examples=["add water here", "add water"],
         category=CATEGORY,
         synonyms={"water": ["waters"], "here": ["at the centre", "at the pointer"]},
         notes="Places a water atom at the screen centre (the pointer "
               "position), like the 'Place Atom At Pointer' tool.")
def add_water(**_: Optional[str]) -> str:
    """Add a water at the screen centre."""
    if coot is not None:
        coot.place_typed_atom_at_pointer("Water")
    return "Added a water at the centre"


@command(template="add monomer {code=\\w+} [here]",
         examples=["add monomer SO4 here", "add monomer GOL"],
         category=CATEGORY,
         synonyms={"monomer": ["solvent", "ligand"], "here": ["at the centre"]},
         notes="Fetches the named monomer from the dictionary and moves it to "
               "the screen centre. Use \"add water\" for a single water atom, "
               "and \"fit ligand\" to search for it in the density instead.")
def add_monomer(code: str) -> str:
    """Add a monomer (by 3-letter code) at the screen centre."""
    comp_id = code.upper()
    if coot is None:
        return f"Added {comp_id} at the centre"
    imol = coot.get_monomer(comp_id)
    if not coot.is_valid_model_molecule(imol):
        imol = coot.get_monomer_molecule_by_network_and_dict_gen(comp_id)
    if not coot.is_valid_model_molecule(imol):
        raise CommandError(f"could not find monomer {comp_id} in the dictionary or the PDBe")
    return f"Added {comp_id} as model {imol} at the centre"
