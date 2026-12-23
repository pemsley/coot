# coot_commands/commands/refine.py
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

"""Commands that run real-space refinement against the refinement map."""

from __future__ import annotations

from typing import Optional

from coot_commands import residues as res_mod
from coot_commands.registry import command
from coot_commands.types import ArgType, CommandError, CONFIRM_NOTE

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Refine"


def _isotropic_b(atom) -> float:
    """B from a residue_info_py atom, which is a list [B, u11, ..., u23] for anisotropic atoms."""
    b = atom[1][1]
    return b[0] if isinstance(b, list) else b


@command(template="refine [the] b-factor|b-factors [of|for|in] [{sel}]",
         synonyms={"refine": ["shiftfield refine"], "b-factors": ["b-values", "b-value", "adps", "adp", "temperature factors",
                                 "temperature factor", "atomic displacement parameters",
                                 "atomic displacement parameter"]},
         examples=["refine b-factors", "refine b-factors of A40 to A50", "refine b-factors of model 0"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Refines atomic B-factors (ADPs) by the shiftfield method against the reflection "
               "data, so the refinement map must come from reflection data. The method works "
               "on the whole model; only the selected residues keep their new B-factors and "
               "every other atom gets its old one back. " + res_mod.RESIDUES_NOTE)
def refine_b_factors(sel: Optional[str] = None) -> str:
    """Refine the atomic B-factors (ADPs) of a selection's residues."""
    if coot is None:
        return f"Refined B-factors of {sel or 'the active residue'}"
    chosen = res_mod.residues(sel)
    if coot.imol_refinement_map() < 0:
        raise CommandError("no map set for refinement - open a map with reflection data first")
    for imol, specs in sorted(chosen.items()):
        keep = set(specs)
        others = [spec for spec in res_mod.residues(f"model {imol}").get(imol, []) if spec not in keep]
        old = [[imol, chain, resno, ins, atom[0][0], atom[0][1], "B", _isotropic_b(atom)]
               for chain, resno, ins in others
               for atom in (coot.residue_info_py(imol, chain, resno, ins) or [])]
        coot.shiftfield_b_factor_refinement(imol)
        if old:
            coot.set_atom_attributes_py(old)
    return f"Refined B-factors of {res_mod.describe(chosen)}"


def _immediately(run) -> None:
    """Run a refinement and accept it straight away, without the accept/reject dialog."""
    replacement_state = coot.refinement_immediate_replacement_state()
    coot.set_refinement_immediate_replacement(1)
    try:
        run()
        coot.accept_regularizement()
    finally:
        if replacement_state == 0:
            coot.set_refinement_immediate_replacement(0)


def _refine_or_regularise(sel: Optional[str], refine: bool, confirm: Optional[str]) -> str:
    verb = "refine" if refine else "regularise"
    if coot is None:
        return f"{verb.capitalize()}d {sel or 'the active residue'}"
    by_model = res_mod.residues(sel)
    if refine and coot.imol_refinement_map() < 0:
        raise CommandError("no map set for refinement - open a map first")
    question = res_mod.check_size(by_model, verb, f"{verb} {sel}" if sel else verb, confirm)
    if question:
        return question
    from coot_commands.focus import autozoom_enabled, show_span
    for imol, specs in sorted(by_model.items()):
        stretch = res_mod.one_stretch(specs)
        if stretch:
            chain, first, last = stretch
            if autozoom_enabled():
                show_span(imol, chain, first, last)
            zone = coot.refine_zone if refine else coot.regularize_zone
            _immediately(lambda: zone(imol, chain, first, last, ""))
        else:
            many = coot.refine_residues_py if refine else coot.regularize_residues_py
            _immediately(lambda: many(imol, [list(spec) for spec in specs]))
    return f"{'Refined' if refine else 'Regularised'} {res_mod.describe(by_model)}"


SPHERE_RADIUS = 4.3


@command(template="refine sphere [around|of|at] [{sel}] [{confirm=confirm}]",
         synonyms={"refine": ["real-space refine"]},
         examples=["refine sphere", "refine sphere around A89", "refine sphere around pocket"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Real-space refines a residue together with everything close to it in "
               "space (Coot's sphere refine). Around several residues, refines every "
               f"residue within {SPHERE_RADIUS:g} A of them. "
               + res_mod.RESIDUES_NOTE + " " + CONFIRM_NOTE)
def refine_sphere(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Real-space refine the sphere of residues around a selection."""
    if coot is None:
        return f"Refined the sphere around {sel or 'the active residue'}"
    centre = res_mod.residues(sel)
    if coot.imol_refinement_map() < 0:
        raise CommandError("no map set for refinement - open a map first")
    if res_mod.count(centre) == 1:
        (imol, [spec]), = centre.items()
        coot.set_go_to_atom_molecule(imol)
        if coot.set_go_to_atom_from_res_spec_py(list(spec)) <= 0:
            raise CommandError(f"no residue {res_mod.name(spec)} in model {imol}")
        _immediately(coot.rsr_sphere_refine)
        return f"Refined the sphere around {res_mod.name(spec)} of model {imol}"
    sphere = res_mod.residues(f"residues within {SPHERE_RADIUS:g} A of ({sel})")
    command = f"refine sphere around {sel}"
    question = res_mod.check_size(sphere, "refine", command, confirm)
    if question:
        return question
    for imol, specs in sorted(sphere.items()):
        _immediately(lambda: coot.refine_residues_py(imol, [list(spec) for spec in specs]))
    return f"Refined the sphere around {sel}: {res_mod.describe(sphere)}"


@command(template="refine [{sel}] [{confirm=confirm}]",
         synonyms={"refine": ["real-space refine"]},
         examples=["refine A45", "refine A40 to A50", "refine chain A",
                   "refine rotamer outliers near the ligand", "refine"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Real-space refines the residues of a selection against the refinement "
               "map. One residue or one unbroken stretch is refined as a zone; anything "
               "else is refined as a set of residues together. "
               + res_mod.RESIDUES_NOTE + " " + CONFIRM_NOTE)
def refine_selection(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Real-space refine a selection's residues."""
    return _refine_or_regularise(sel, True, confirm)


@command(template="regularise [{sel}] [{confirm=confirm}]",
         examples=["regularise A45", "regularise pocket", "regularise"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION},
         notes="Regularises the residues of a selection (geometry only, no map). "
               + res_mod.RESIDUES_NOTE + " " + CONFIRM_NOTE)
def regularize_selection(sel: Optional[str] = None, confirm: Optional[str] = None) -> str:
    """Regularise a selection's residues."""
    return _refine_or_regularise(sel, False, confirm)
