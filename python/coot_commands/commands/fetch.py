# coot_commands/commands/fetch.py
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

"""Commands that fetch structures from online databases."""

from __future__ import annotations

from typing import Any, Callable

from coot_commands.registry import command
from coot_commands.types import ArgType, CommandError

try:
    import coot
except ImportError:
    coot = None

CATEGORY = "Files & models"


def _fetched(code: str, what: str, fetch: Callable[[], Any]) -> str:
    """Run *fetch* and report the molecules it added."""
    if coot is None:
        raise CommandError("fetch is unavailable (the Coot API is not loaded)")
    before = coot.graphics_n_molecules()
    fetch()
    added = [i for i in range(before, coot.graphics_n_molecules()) if coot.is_valid_model_molecule(i)
             or coot.is_valid_map_molecule(i)]
    code = code.upper()
    if not added:
        raise CommandError(f"could not fetch {code} ({what})")
    if len(added) == 1:
        return f"Fetched {code} ({what}) as molecule {added[0]}"
    return f"Fetched {code} ({what}) into molecules {added}"


@command(template="fetch {code=\\w{4,}} [from] pdb-redo",
         examples=["fetch 1abc from pdb-redo"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         notes="Fetches the re-refined model and maps from PDB-REDO.")
def fetch_pdb_redo(code: str) -> str:
    """Fetch a re-refined model and maps from PDB-REDO."""
    return _fetched(code, "PDB-REDO", lambda: coot.fetch_pdb_redo(code.lower()))


@command(template="fetch [pdb] {code=\\w{4,}} and map",
         examples=["fetch 1abc and map"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         synonyms={"and": ["with", "+"], "map": ["maps"]},
         notes="Fetches coordinates and the 2Fo-Fc / Fo-Fc maps from the "
               "Electron Density Server (EDS).")
def fetch_pdb_and_map(code: str) -> str:
    """Fetch coordinates and maps (via EDS)."""
    def fetch() -> None:
        coot.network_get_accession_code_entity(code.lower(), 0)
        coot.network_get_accession_code_entity(code.lower(), 1)
    before = coot.graphics_n_molecules() if coot is not None else 0
    result = _fetched(code, "PDB + map", fetch)
    if coot is not None and not any(coot.is_valid_map_molecule(i)
                                    for i in range(before, coot.graphics_n_molecules())):
        result += " - but no map was available"
    return result


@command(template="fetch [pdb] {code=\\w{4,}}",
         examples=["fetch 1abc", "fetch pdb 4hhb"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         notes="Fetches coordinates from the PDBe. Add \"and map\" to also "
               "fetch maps, or \"from pdb-redo\" for the re-refined version.")
def fetch_pdb(code: str) -> str:
    """Fetch coordinates from the PDBe."""
    return _fetched(code, "PDB", lambda: coot.network_get_accession_code_entity(code.lower(), 0))


@command(template="fetch [monomer] {code=\\w{3}}",
         examples=["fetch 3GP", "fetch monomer ATP"],
         category=CATEGORY,
         arg_types={"code": ArgType.NAME},
         synonyms={"monomer": ["ligand"]},
         notes="Fetches a monomer (by 3-letter code) from the CCD dictionary. "
               "Four-or-more character codes are treated as PDB accessions.")
def fetch_monomer(code: str) -> str:
    """Fetch a monomer from the CCD dictionary."""
    def fetch() -> None:
        if not coot.is_valid_model_molecule(coot.get_monomer(code.upper())):
            coot.get_monomer_molecule_by_network_and_dict_gen(code.upper())
    return _fetched(code, "monomer", fetch)
