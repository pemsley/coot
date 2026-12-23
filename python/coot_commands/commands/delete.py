# coot_commands/commands/delete.py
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

"""Commands that close (delete) molecules - a single map/model, or all."""

from __future__ import annotations

from typing import List, Optional

from coot_commands.registry import command
from coot_commands.types import ArgType, as_int, describe_molecule, CommandError

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Files & models"


def _all_molecules() -> List[int]:
    """Molecule numbers of every loaded model and map."""
    if coot is None:
        return []
    return [i for i in range(coot.graphics_n_molecules())
            if coot.is_valid_model_molecule(i) or coot.is_valid_map_molecule(i)]


def _close_one(imol: int, kind: Optional[str]) -> str:
    """Close one molecule, checking it is of the expected *kind* if given.

    *kind* is "map", "model" or None (either).
    """
    if coot is None:
        return f"Deleted {kind or 'molecule'} {imol}"
    is_map = bool(coot.is_valid_map_molecule(imol))
    is_model = bool(coot.is_valid_model_molecule(imol))
    if not (is_map or is_model):
        raise CommandError(f"no molecule {imol} to delete")
    if kind == "map" and not is_map:
        raise CommandError(f"molecule {imol} is not a map")
    if kind == "model" and not is_model:
        raise CommandError(f"molecule {imol} is not a model")
    label = describe_molecule(imol)
    coot.close_molecule(imol)
    return f"Deleted {label}"


@command(template="delete map {imol=\\d+}",
         examples=["delete map 1"],
         category=CATEGORY,
         arg_types={"imol": ArgType.MAP},
         synonyms={"delete": ["close", "remove"]},
         notes="Closes the given map, freeing its molecule number.")
def delete_map(imol: str) -> str:
    """Delete (close) a map."""
    return _close_one(as_int(imol, "map number"), "map")


@command(template="delete model {imol=\\d+}",
         examples=["delete model 0"],
         category=CATEGORY,
         arg_types={"imol": ArgType.MODEL},
         synonyms={"delete": ["close", "remove"]},
         notes="Closes the given model, freeing its molecule number.")
def delete_model(imol: str) -> str:
    """Delete (close) a model."""
    return _close_one(as_int(imol, "model number"), "model")


@command(template="delete molecule {imol=\\d+}",
         examples=["delete molecule 2"],
         category=CATEGORY,
         arg_types={"imol": ArgType.NUMBER},
         synonyms={"delete": ["close", "remove"], "molecule": ["mol"]},
         notes="Closes the given molecule (map or model) by number.")
def delete_molecule(imol: str) -> str:
    """Delete (close) a molecule of either kind."""
    return _close_one(as_int(imol, "molecule number"), None)


# Registered before the plain "delete all" so the confirmed form matches first.
@command(template="delete all confirm",
         examples=["delete all confirm"],
         category=CATEGORY,
         synonyms={"delete": ["close", "remove"], "all": ["everything"]},
         notes="Confirms and carries out 'delete all', closing every loaded "
               "map and model.")
def delete_all_confirm(**_: Optional[str]) -> str:
    """Close every loaded map and model (confirmed)."""
    molecules = _all_molecules()
    if not molecules:
        return "Nothing to delete"
    if coot is not None:
        for imol in sorted(molecules, reverse=True):
            coot.close_molecule(imol)
    return f"Deleted all {len(molecules)} molecules"


@command(template="delete all",
         examples=["delete all"],
         category=CATEGORY,
         synonyms={"delete": ["close", "remove"], "all": ["everything"]},
         notes="Asks for confirmation before closing every loaded map and "
               "model. Type 'delete all confirm' to go ahead.")
def delete_all(**_: Optional[str]) -> str:
    """Ask to confirm closing every loaded map and model."""
    molecules = _all_molecules()
    if not molecules:
        return "Nothing to delete"
    return (f"This will close all {len(molecules)} molecules. "
            "Type 'delete all confirm' to proceed.")
