# coot_commands/selection_completion.py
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

"""Tab completion for the plain-English selection language."""

from __future__ import annotations

import re
from typing import Dict, List, Sequence

from coot_commands import types

AMINO_ACIDS = ["alanines", "arginines", "asparagines", "aspartates", "cysteines", "glutamines",
               "glutamates", "glycines", "histidines", "isoleucines", "leucines", "lysines",
               "methionines", "phenylalanines", "prolines", "serines", "threonines", "tryptophans",
               "tyrosines", "valines"]

ELEMENTS = ["carbon", "nitrogen", "oxygen", "sulfur", "phosphorus", "selenium", "zinc", "iron",
            "magnesium", "calcium", "sodium", "potassium", "chlorine", "manganese", "copper",
            "nickel", "cobalt", "iodine", "bromine", "fluorine", "cadmium", "mercury"]

THINGS = ["everything", "nothing", "chain", "chains", "residue", "residues", "atoms", "model",
          "protein", "nucleic acid", "polymer", "ligands", "the ligand", "carbohydrates", "waters",
          "ions", "metals", "hydrogens", "hetatm", "main chain", "side chains", "helices",
          "strands", "loops", "N-terminus", "N-termini", "C-terminus", "C-termini",
          "alternate conformations", "this residue", "Ramachandran outliers", "rotamer outliers",
          "clashes", "poorly fitting residues", "missing atoms", "B-factor", "occupancy", "element",
          "not", "the selection"] + AMINO_ACIDS + ELEMENTS

STARTERS = ["everything", "chain", "residues", "atoms", "protein", "nucleic acid", "ligands", "the ligand",
            "carbohydrates", "waters", "ions", "metals", "hydrogens", "main chain", "side chains", "helices",
            "strands", "loops", "Ramachandran outliers", "rotamer outliers", "clashes", "B-factor", "not",
            "the selection"]

JOINERS = ["and", "or", "except", "near", "within", "containing", "with", "in", "of", "on screen"]

COMPARISONS = ["above", "below", "between", "at least", "at most"]

CONTINUATIONS: Dict[str, List[str]] = {
    "side": ["chains"], "main": ["chain"], "nucleic": ["acid"], "ramachandran": ["outliers"],
    "rotamer": ["outliers"], "alternate": ["conformations"], "poorly": ["fitting residues"],
    "this": ["residue"], "missing": ["atoms"], "on": ["screen"], "at": ["least", "most"],
    "current": ["selection"],
}

LEADS_TO_THING = {"and", "or", "not", "except", "without", "excluding", "near", "to", "containing",
                  "contain", "contains", "with", "in", "of", "from", "plus", "around", "(", ",",
                  "but", "byres", "bychain"}

COMPARED = {"b-factor", "b-factors", "bfactor", "factor", "occupancy", "occupancies"}

NUMBER_NEXT = {"within", "above", "over", "below", "under", "between", "least", "most", "than", "expand"}

ANGSTROMS = {"å", "a", "angstrom", "angstroms"}

STOPS = {"as", "by", "into"}

FILLERS = {"the", "an", "that", "which", "is", "are"}

_NUMBER = re.compile(r"^-?\d+(\.\d+)?(å|a)?$", re.IGNORECASE)
_RESIDUE = re.compile(r"^([a-z0-9]/)?[a-z]?-?\d+[a-z]?$", re.IGNORECASE)


def _words_from_coot() -> Dict[str, List[str]]:
    coot = types.coot
    getter = getattr(coot, "selection_words_py", None) if coot is not None else None
    if getter is None:
        return {}
    try:
        return {str(k): [str(v) for v in vs] for k, vs in (getter() or {}).items()}
    except Exception:
        return {}


def value_words() -> set:
    """Words that name something in the loaded models (chains, residue and atom names, model numbers)."""
    session = _words_from_coot()
    words = {w.lower() for values in session.values() for w in values}
    return words | {m.lower() for m in types.loaded_models()}


def _things(session: Dict[str, List[str]], partial: str) -> List[str]:
    return (THINGS if partial else STARTERS) + session.get("ligand_names", []) + types.selection_names()


def leads_to_thing(words: Sequence[str]) -> bool:
    """Does the last of *words* expect a selection to follow it?"""
    meaningful = [w.lower() for w in words if w.lower() not in FILLERS]
    if not meaningful:
        return True
    prev = meaningful[-1]
    if prev == "to":
        before = meaningful[-2] if len(meaningful) > 1 else ""
        return before in ("close", "next") or bool(_RESIDUE.match(before))
    return prev in LEADS_TO_THING


def _strip_the(candidates: Sequence[str]) -> List[str]:
    return [c[4:] if c.startswith("the ") else c for c in candidates]


def candidates(words: Sequence[str], partial: str) -> List[str]:
    """Words that may follow *words* in a selection, starting with *partial*."""
    lowered = [w.lower() for w in words]
    meaningful = [w for w in lowered if w not in FILLERS]
    prev = meaningful[-1] if meaningful else ""
    prev2 = meaningful[-2] if len(meaningful) > 1 else ""
    after_the = bool(lowered) and lowered[-1] == "the"
    session = _words_from_coot()

    if prev in STOPS or (prev == "to" and not leads_to_thing(words)):
        options = []
    elif leads_to_thing(words):
        options = _things(session, partial)
    elif prev in CONTINUATIONS:
        options = CONTINUATIONS[prev]
    elif prev == "chain":
        options = session.get("chains", [])
    elif prev == "chains":
        options = session.get("chains", []) + ["containing", "near", "with", "within", "in"]
    elif prev in ("residue", "residues"):
        options = ["named", "near", "within", "containing", "with", "in", "of", "on screen"]
    elif prev in ("atom", "atoms") and prev2 not in ("missing",):
        options = ["named", "near", "within", "in", "of"]
    elif prev in ("named", "called"):
        if prev2 in ("atom", "atoms"):
            options = session.get("atom_names", [])
        else:
            options = session.get("residue_names", [])
    elif prev in ("model", "models"):
        options = types.loaded_models()
    elif prev in ("element", "elements"):
        options = ELEMENTS
    elif prev in COMPARED:
        options = COMPARISONS
    elif prev in NUMBER_NEXT:
        options = []
    elif _NUMBER.match(prev) and prev2 == "within":
        options = ["of"] if prev.endswith(("å", "a")) else ["Å", "of"]
    elif prev in ANGSTROMS and prev2 and _NUMBER.match(prev2):
        options = ["of"]
    elif _NUMBER.match(prev) and prev2 == "between":
        options = ["and"]
    elif _RESIDUE.match(prev):
        options = ["to"] + JOINERS
    else:
        options = JOINERS
        if partial:
            options = options + _things(session, partial)

    if after_the:
        options = _strip_the(options)
    low = partial.lower()
    return list(dict.fromkeys(o for o in options if o.lower().startswith(low)))


def after_a_thing(words: Sequence[str]) -> bool:
    """Has the selection in *words* reached a point where it could end?"""
    meaningful = [w.lower() for w in words if w.lower() not in FILLERS]
    if not meaningful:
        return False
    prev = meaningful[-1]
    prev2 = meaningful[-2] if len(meaningful) > 1 else ""
    if leads_to_thing(words) or prev in STOPS or prev in CONTINUATIONS or prev in NUMBER_NEXT or prev in COMPARED:
        return False
    if prev in ("chain", "model", "models", "named", "called", "element", "elements"):
        return False
    if _NUMBER.match(prev) and prev2 == "within":
        return False
    if prev in ANGSTROMS and prev2 and _NUMBER.match(prev2):
        return False
    return True
