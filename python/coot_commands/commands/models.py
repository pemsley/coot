# coot_commands/commands/models.py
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

"""Whole-model operations: merging and superposing models."""

from __future__ import annotations

import re

from typing import Optional

from coot_commands.registry import command
from coot_commands.types import as_int, require_model, ArgType, CommandError

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Files & models"


@command(template="merge [model|models] {sources=\\d+(?:(?:,| and|, and) \\d+)*} into [model] {target=\\d+}",
         examples=["merge model 2 into model 0", "merge models 2 and 3 into model 0"],
         category=CATEGORY,
         arg_types={"sources": ArgType.MODEL, "target": ArgType.MODEL},
         notes="Copies the listed models into the base model (the one after 'into'), which "
               "keeps its number; the merged models are hidden and made inactive, as File > Merge "
               "Molecules does.")
def merge_models(sources: str, target: str) -> str:
    """Merge models into a base model."""
    base = require_model(as_int(target, "model number"))
    merged = [require_model(int(n)) for n in re.findall(r"\d+", sources)]
    if base in merged:
        raise CommandError(f"cannot merge model {base} into itself")
    if coot is not None:
        result = coot.merge_molecules_py(merged, base)
        if not (isinstance(result, (list, tuple)) and result and result[0]):
            raise CommandError(f"could not merge into model {base}")
        coot.graphics_draw()
    names = ", ".join(str(m) for m in merged[:-1]) + (" and " if len(merged) > 1 else "") + str(merged[-1])
    return f"Merged model{'s' if len(merged) > 1 else ''} {names} into model {base}"


@command(template="superpose [model] {source} (onto|on|to) [model] {target}",
         examples=["superpose model 0 onto model 1"],
         category=CATEGORY,
         arg_types={"source": ArgType.MODEL, "target": ArgType.MODEL},
         notes="Superposes the source model onto the target (reference) model "
               "by secondary-structure matching (SSM). By default a superposed "
               "copy is made, leaving the source model untouched; add 'in "
               "place' to move the source model itself instead.")
def superpose_models(source: str, target: str) -> str:
    """Superpose a copy of one model onto another (SSM)."""
    return _superpose(source, target, True)


@command(template="superpose [model] {source} (onto|on|to) [model] {target} (in place)",
         examples=["superpose model 0 onto model 1 in place"],
         category=CATEGORY,
         arg_types={"source": ArgType.MODEL, "target": ArgType.MODEL},
         synonyms={"in place": ["moving", "no copy"]},
         notes="Moves the source model itself rather than making a superposed copy.")
def superpose_models_in_place(source: str, target: str) -> str:
    """Superpose one model onto another (SSM), moving it in place."""
    return _superpose(source, target, False)


def _superpose(source: str, target: str, copy: bool) -> str:
    imol_source = require_model(as_int(source, "model number"))
    imol_target = require_model(as_int(target, "model number"))
    if imol_source == imol_target:
        raise CommandError("cannot superpose a model onto itself")
    if coot is not None:
        # superpose(reference, moving, flag): flag 1 copies the moving
        # molecule to a new one, 0 moves it in place.
        coot.superpose(imol_target, imol_source, 1 if copy else 0)
    if copy:
        return (f"Superposed a copy of model {imol_source} onto "
                f"model {imol_target}")
    return f"Superposed model {imol_source} onto model {imol_target} (moved)"
