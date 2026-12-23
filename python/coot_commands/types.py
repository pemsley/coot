# coot_commands/types.py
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

"""Shared argument coercion and entity resolution for commands.

When a molecule is not named, we fall back to the *active* molecule.
"""

from __future__ import annotations

import enum
import os
import re
from typing import Any, List, NamedTuple, Optional

try:
    import coot
except ImportError:
    coot = None  # allows this module to be imported/tested without Coot


class CommandError(Exception):
    """Raised when an argument cannot be resolved."""


class NoMatch(CommandError):
    """Raised by a handler whose pattern matched text it can't use, so dispatch tries the next command."""


class UnreadSelection(NoMatch):
    """A NoMatch whose reason is reported if no other command matches."""


def _require_coot() -> Any:
    if coot is None:
        raise CommandError("the Coot API is not available")
    return coot


def first_present(*values: Optional[str]) -> Optional[str]:
    """Return the first non-``None`` value, or ``None`` if all are ``None``."""
    for value in values:
        if value is not None:
            return value
    return None


def as_int(value: Optional[str], what: str = "value") -> int:
    """Coerce a captured string to an int, or raise CommandError."""
    try:
        return int(value)
    except (TypeError, ValueError):
        raise CommandError(f"expected a whole number for {what}, got {value!r}")


def as_float(value: Optional[str], what: str = "value") -> float:
    """Coerce a captured string to a float, or raise CommandError."""
    try:
        return float(value)
    except (TypeError, ValueError):
        raise CommandError(f"expected a number for {what}, got {value!r}")


ACTIVE_MODEL_NOTE = "With no model number, acts on the active model."

# Refining more residues than this at once asks for "confirm" first: each
# residue is its own undo step, so a large refinement is hard to take back.
LARGE_REFINEMENT = 50
CONFIRM_NOTE = (f"More than {LARGE_REFINEMENT} residues at once asks you to add 'confirm' "
                "to the end of the command first.")


def ask_to_confirm(n_residues: int, what: str, command: str, confirm: Optional[str]) -> Optional[str]:
    """The question to ask before acting on *n_residues*, or None to go ahead."""
    if confirm or n_residues <= LARGE_REFINEMENT:
        return None
    return (f"This would {what} in one go. "
            f"Type '{command} confirm' to go ahead.")
ACTIVE_MAP_NOTE = "With no map number, acts on the active map."
ACTIVE_RESIDUE_NOTE = ("With no residue named, acts on the active residue "
                       "(the one at the centre of the screen).")


# A residue reference, captured whole as the ``res`` group and read by
# :func:`parse_res`.  Accepted forms:
#
#   A 89, A/89, A89     chain and residue number (A89 needs a letter chain id)
#   A/89/CA             the same, naming an atom
#   //A/89, /0/A/89     a CID; the first field is the Coot molecule number
#   /0/A/89/CA          a CID naming an atom
_CID = r"/\d*/[A-Za-z0-9]+/-?\d+(?:/[A-Za-z0-9']+)?"
_SHORT_RES = (r"[A-Za-z0-9]/-?\d+(?:/[A-Za-z0-9']+)?"
              r"|[A-Za-z0-9] -?\d+"
              r"|[A-Za-z]-?\d+")
RES_SPEC = r"(?P<res>" + _CID + r"|" + _SHORT_RES + r")"

# The same reference made optional, with its own leading space.  Embed it
# straight after the command word, e.g. ``rf"backrub{OPT_RES_SPEC}"``.
OPT_RES_SPEC = r"(?: " + RES_SPEC + r")?"


class ResidueRef(NamedTuple):
    """A parsed residue reference; ``imol`` and ``atom`` are None when not given."""
    imol: Optional[int]
    chain: str
    resno: int
    atom: Optional[str]


def parse_res(res: str) -> ResidueRef:
    """Parse a residue reference captured by :data:`RES_SPEC`.

    A CID keeps its chain id as typed, since chain ids are case-sensitive;
    the short forms upper-case it, as "a 89" is almost always meant as "A 89".
    """
    text = str(res).strip()
    cid = re.fullmatch(r"/(?P<imol>\d*)/(?P<chain>[^/ ]+)/(?P<resno>-?\d+)"
                       r"(?:/(?P<atom>[^/ ]+))?", text)
    if cid:
        imol = cid["imol"]
        return ResidueRef(int(imol) if imol else None, cid["chain"],
                          int(cid["resno"]), cid["atom"])
    short = re.fullmatch(r"(?P<chain>[A-Za-z0-9])(?:[ /]|(?<=[A-Za-z]))(?P<resno>-?\d+)"
                         r"(?:/(?P<atom>[^/ ]+))?", text)
    if short:
        return ResidueRef(None, short["chain"].upper(), int(short["resno"]),
                          short["atom"])
    raise CommandError(f"can't read the residue {res!r} - write it as "
                       "A 89, A/89, A89 or a CID such as //A/89 or /0/A/89/CA")


def residue_ref_model(ref: ResidueRef, model: Optional[str] = None) -> int:
    """The molecule a residue reference is in.

    A CID's molecule number wins; naming two different molecules is an error.
    """
    if ref.imol is None:
        return resolve_model(model)
    if model is not None and resolve_model(model) != ref.imol:
        raise CommandError(f"the CID names model {ref.imol} but the command "
                           f"names model {model}")
    return ref.imol


def active_model() -> int:
    """Return the molecule number of the active model, or raise.

    The active model is the one holding the *active residue*.
    """
    c = _require_coot()
    getter = getattr(c, "active_residue_py", None) or getattr(c, "active_residue", None)
    if getter is not None:
        active = getter()
        if active:
            return active[0]
    first = getattr(c, "first_coords_imol", None)
    if first is not None:
        imol = first()
        if imol is not None and imol >= 0:
            return imol
    raise CommandError("no active model - load a model first")


def active_map() -> int:
    """Return the molecule number of the active (refinement) map, or raise."""
    c = _require_coot()
    imol = c.imol_refinement_map()
    if imol is not None and imol >= 0:
        return imol
    raise CommandError("no active map - open a map first")


def resolve_model(value: Optional[str] = None) -> int:
    """Resolve a model reference to a molecule number (imol)."""
    if value is None or str(value).lower() in ("active", "this", "current", "it"):
        return active_model()
    return require_model(as_int(value, "model number"))


def resolve_map(value: Optional[str] = None) -> int:
    """Resolve a map reference to a molecule number, defaulting to the active map."""
    if value is None or str(value).lower() in ("active", "this", "current", "it"):
        return active_map()
    return require_map(as_int(value, "map number"))


def require_model(imol: int) -> int:
    """Return *imol* if it is a loaded model molecule, else raise CommandError."""
    if coot is None:
        return imol
    if coot.is_valid_model_molecule(imol) == 1:
        return imol
    if coot.is_valid_map_molecule(imol) == 1:
        raise CommandError(f"molecule {imol} is a map, not a model")
    raise CommandError(f"no model molecule {imol}")


def require_map(imol: int) -> int:
    """Return *imol* if it is a loaded map molecule, else raise CommandError."""
    if coot is None:
        return imol
    if coot.is_valid_map_molecule(imol) == 1:
        return imol
    if coot.is_valid_model_molecule(imol) == 1:
        raise CommandError(f"molecule {imol} is a model, not a map")
    raise CommandError(f"no map molecule {imol}")


def active_residue() -> tuple[int, str, int, str]:
    """Return (imol, chain_id, resno, ins_code) of the active residue, or raise.

    The active residue is the one at the **centre of the screen**, not the
    last click.
    """
    c = _require_coot()
    getter = getattr(c, "active_residue_py", None) or getattr(c, "active_residue", None)
    active = getter() if getter is not None else None
    if not active:
        raise CommandError("no active residue - centre on a residue first")
    return active[0], active[1], active[2], active[3]


def resolve_residue(res: Optional[str] = None,
                    model: Optional[str] = None) -> tuple[int, str, int, str]:
    """Resolve a residue reference to (imol, chain_id, resno, ins_code).

    With no *res*, falls back to the *active* residue, which also fixes the
    model.
    """
    if res is not None:
        ref = parse_res(res)
        resolved = (residue_ref_model(ref, model), ref.chain, ref.resno, "")
    else:
        resolved = active_residue()
    # Bring it on screen before the command acts on it.
    from coot_commands.focus import follow_residue
    follow_residue(*resolved)
    return resolved


# Named colours -> (r, g, b) floats in 0..1, for map/background colour commands.
COLOURS: dict[str, tuple[float, float, float]] = {
    "black":   (0.0, 0.0, 0.0),
    "white":   (1.0, 1.0, 1.0),
    "red":     (1.0, 0.0, 0.0),
    "green":   (0.0, 1.0, 0.0),
    "blue":    (0.0, 0.0, 1.0),
    "yellow":  (1.0, 1.0, 0.0),
    "cyan":    (0.0, 1.0, 1.0),
    "magenta": (1.0, 0.0, 1.0),
    "orange":  (1.0, 0.5, 0.0),
    "purple":  (0.5, 0.0, 0.5),
    "grey":    (0.5, 0.5, 0.5),
    "gray":    (0.5, 0.5, 0.5),
    "pink":    (1.0, 0.6, 0.8),
    "sky":     (0.5, 0.7, 1.0),
    "salmon":  (1.0, 0.6, 0.5),
}


def resolve_selection(text: str) -> str:
    """Check *text* names a selection or is a valid selection expression that selects atoms."""
    c = _require_coot()
    n = c.count_atoms_in_selection(text)
    if n < 0:
        error = c.selection_last_error()
        if error == "nothing is selected":
            raise CommandError("Nothing is selected")
        raise UnreadSelection(f"Couldn't select '{text}': {error}")
    if n == 0:
        raise CommandError(f"'{text}' selects no atoms")
    return text


def selection_names() -> List[str]:
    if coot is None:
        return []
    try:
        return [str(name) for name in coot.selection_names_py()]
    except Exception:
        return []


def resolve_colour(name: str) -> tuple[float, float, float]:
    """Resolve a colour name to an (r, g, b) tuple, or raise CommandError."""
    key = str(name).strip().lower()
    if key in COLOURS:
        return COLOURS[key]
    raise CommandError(
        f"unknown colour {name!r} (known: {', '.join(sorted(set(COLOURS)))})")


# ---------------------------------------------------------------------------
#   Argument types (for tab completion)
# ---------------------------------------------------------------------------
#
# The type is metadata only - it does not affect how a command runs.


def loaded_models() -> List[str]:
    """Molecule numbers of the currently loaded models, as strings."""
    if coot is None:
        return []
    try:
        return [str(i) for i in range(coot.graphics_n_molecules())
                if coot.is_valid_model_molecule(i) == 1]
    except Exception:
        return []


def loaded_maps() -> List[str]:
    """Molecule numbers of the currently loaded maps, as strings."""
    if coot is None:
        return []
    try:
        return [str(i) for i in range(coot.graphics_n_molecules())
                if coot.is_valid_map_molecule(i) == 1]
    except Exception:
        return []


def colour_names() -> List[str]:
    """The named colours accepted by the colour/background commands."""
    return sorted(set(COLOURS))


def first_difference_map() -> Optional[int]:
    """Molecule number of the first loaded difference (Fo-Fc) map, or None."""
    if coot is None:
        return None
    for value in loaded_maps():
        imol = int(value)
        try:
            if coot.map_is_difference_map(imol) == 1:
                return imol
        except Exception:
            pass
    return None


def molecule_name(imol: int) -> str:
    """Short, path-less name of a molecule, or "" if unavailable."""
    if coot is None:
        return ""
    try:
        name = coot.molecule_name_stub_py(imol, 0)
        if name:
            return name
    except Exception:
        pass
    try:
        return coot.molecule_name(imol) or ""
    except Exception:
        return ""


def describe_molecule(imol: int) -> str:
    """A short ``'map N'`` / ``'model N'`` label for a molecule number."""
    if coot is None:
        return f"molecule {imol}"
    try:
        if coot.is_valid_map_molecule(imol):
            return f"map {imol}"
        if coot.is_valid_model_molecule(imol):
            return f"model {imol}"
    except Exception:
        pass
    return f"molecule {imol}"


def molecule_label(value: str) -> str:
    """Decorate a molecule-number string with its name, for display lists.

    Returns e.g. ``"0 (tutorial-modern)"``.
    """
    try:
        name = molecule_name(int(value))
    except (TypeError, ValueError):
        return value
    return f"{value} ({name})" if name else value


def path_candidates(partial: str) -> List[str]:
    """Filesystem completions for *partial*, the way a shell would.

    The typed directory prefix is kept verbatim so the completion engine's
    prefix filter keeps them; it is expanded only to *read* the directory.
    Matching is case-insensitive to suit the case-insensitive macOS
    filesystem.
    """
    partial = partial or ""
    if partial == "~":
        return ["~/"]
    sep = partial.rfind("/")
    dir_prefix = partial[:sep + 1]          # includes trailing "/", or "" if none
    fragment = partial[sep + 1:]
    listing_dir = os.path.expanduser(os.path.expandvars(dir_prefix)) or "."
    try:
        entries = os.listdir(listing_dir)
    except OSError:
        return []
    show_hidden = fragment.startswith(".")
    frag_low = fragment.lower()
    out: List[str] = []
    for name in entries:
        if not name.lower().startswith(frag_low):
            continue
        if name.startswith(".") and not show_hidden:
            continue
        candidate = dir_prefix + name
        if os.path.isdir(os.path.join(listing_dir, name)):
            candidate += "/"
        out.append(candidate)
    return out


def _path_label(value: str) -> str:
    """The last path component of *value*, keeping a directory's trailing '/'."""
    name = os.path.basename(value.rstrip("/"))
    return f"{name}/" if value.endswith("/") else name


class ArgType(enum.Enum):
    """The kind of value a command argument accepts."""

    MODEL = "model"
    MAP = "map"
    COLOUR = "colour"
    PATH = "path"
    RESIDUE = "residue"
    SELECTION = "selection"
    SELECTION_NAME = "selection name"
    NAME = "name"
    NUMBER = "number"

    @property
    def pattern(self) -> str:
        """The regex a template slot of this type matches."""
        if self is ArgType.SELECTION:
            return r".+?"
        if self is ArgType.NUMBER:
            return r"-?\d+(?:\.\d+)?"
        if self is ArgType.RESIDUE:
            return _CID + r"|" + _SHORT_RES
        if self is ArgType.COLOUR:
            return r"[A-Za-z]+(?: [A-Za-z]+)?"
        if self is ArgType.PATH:
            return r"\S+"
        return r"\S+?"

    def candidates(self) -> List[str]:
        """Return the current completion candidates for this type."""
        if self is ArgType.MODEL:
            return loaded_models()
        if self is ArgType.MAP:
            return loaded_maps()
        if self is ArgType.COLOUR:
            return colour_names()
        if self is ArgType.SELECTION or self is ArgType.SELECTION_NAME:
            return selection_names()
        # Returning [] here also makes the matcher treat a typed path as a
        # free-form value it need not verify.
        return []

    def candidates_for(self, partial: str) -> List[str]:
        """Candidates for a *partial* word - path-aware for :data:`PATH`."""
        if self is ArgType.PATH:
            return path_candidates(partial)
        return self.candidates()

    def label(self, value: str) -> str:
        """A display label for a candidate value, shown in Tab completion."""
        if self is ArgType.MODEL or self is ArgType.MAP:
            return molecule_label(value)
        if self is ArgType.PATH:
            return _path_label(value)
        return value
