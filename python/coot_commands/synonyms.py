# coot_commands/synonyms.py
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

"""Other ways of writing the words in command templates.

Spellings are always accepted, everywhere: they are the same word written
differently.  Synonyms are different words for the same thing; each command
lists its own (``@command(..., synonyms={"delete": ["close", "remove"]})``)
and they are only accepted when :data:`USE_SYNONYMS` is on.  Completion and
help show the canonical word only.
"""

from __future__ import annotations

from typing import Dict, List, Mapping, Sequence

USE_SYNONYMS = False

SPELLINGS: Dict[str, List[str]] = {
    "colour": ["color"],
    "colours": ["colors"],
    "coloured": ["colored"],
    "centre": ["center"],
    "grey": ["gray"],
    "regularise": ["regularize"],
    "optimise": ["optimize"],
    "minimise": ["minimize"],
    "normalise": ["normalize"],
    "analyse": ["analyze"],
    "autofit": ["auto-fit", "auto fit"],
    "autozoom": ["auto-zoom", "auto zoom"],
    "altconf": ["alt-conf", "alt conf"],
    "unmodelled": ["unmodeled"],
    "b-factor": ["b factor", "bfactor"],
    "b-factors": ["b factors", "bfactors"],
    "ball-and-stick": ["ball and stick"],
    "real-space": ["real space"],
    "non-standard": ["nonstandard", "non standard"],
    "pdb-redo": ["pdbredo", "pdb redo"],
    "what's": ["what is"],
    "cis peptide": ["cis-peptide", "cispeptide"],
    "cis peptides": ["cis-peptides", "cispeptides"],
    "highly coordinated": ["highly-coordinated"],
    "unit cell": ["unit-cell", "unitcell"],
    "pepflip": ["pep-flip", "pep flip"],
    "in place": ["in-place", "inplace"],
    "see through": ["see-through"],
}


def alternatives(word: str, synonyms: Mapping[str, Sequence[str]],
                 use_synonyms: bool) -> List[str]:
    """Other accepted ways of writing *word*, not including *word* itself."""
    low = word.lower()
    out = list(SPELLINGS.get(low, []))
    if use_synonyms:
        for synonym in synonyms.get(low, []):
            out.append(synonym)
            out.extend(SPELLINGS.get(synonym.lower(), []))
    return out
