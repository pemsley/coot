# coot_commands/commands/validation.py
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

"""Validation commands: 'check' lists problems in a model, 'find' searches a map, 'open' opens a panel."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Set, Tuple

from coot_commands import scoring
from coot_commands.registry import command
from coot_commands.types import (resolve_model, resolve_map, resolve_selection, as_float, as_int,
                                 first_difference_map, loaded_maps, ArgType, CommandError,
                                 ACTIVE_MODEL_NOTE, ACTIVE_MAP_NOTE)

try:
    import coot
except ImportError:
    coot = None


CATEGORY = "Check"
LIST_LIMIT = 10
SECTION_LIMIT = 5

RAMA_OUTLIER = 0.003
CLASH_VOLUME = 1.2
C_BETA_OUTLIER = 0.25
WATER_CONTACTS = 5
WATER_DISTANCE = 2.7
NEAREST_RADIUS = 6.0
PEAK_LEVEL = 5.6

SCOPE_NOTE = ("Takes any selection (chain A, model 1, residues near the ligand); with none, "
              "the whole active model.")
WALK_HINT = "Use 'next one' to step through them"
CLASH_HINT = "Use 'go to clash N' or 'next one' to look at them"
_CHECK = {"check": ["validate", "list", "show", "find"]}

Residue = Tuple[str, int, str]


def _as_list(value) -> list:
    return list(value) if isinstance(value, (list, tuple)) else []


def _plural(n: int, word: str, plural: str = "") -> str:
    return f"{n} {word if n == 1 else plural or word + 's'}"


def _percent(value: float) -> str:
    return "<0.001%" if value < 0.001 else f"{value:.3f}%" if value < 0.1 else f"{value:.1f}%"


def _xyz(point: Sequence[float]) -> str:
    return f"({point[0]:.1f}, {point[1]:.1f}, {point[2]:.1f})"


def _residue_name(imol: int, chain: str, resno: int, ins: str = "") -> str:
    try:
        return (coot.residue_name(imol, chain, resno, ins) or "").strip()
    except Exception:
        return ""


def _residue_label(imol: int, chain: str, resno: int, ins: str = "", name: str = "") -> str:
    """``A/45 VAL``; a residue with no chain ID reads ``HOH 933``."""
    name = _residue_name(imol, chain, resno, ins) or name
    if chain:
        return f"{chain}/{resno}{ins} {name}".rstrip()
    return f"{name} {resno}{ins}" if name else f"residue {resno}{ins}"


def _atom_residue(spec) -> Optional[Residue]:
    parsed = scoring.parse_atom_spec(spec)
    return None if parsed is None else parsed[:3]


def _atom_label(imol: int, spec) -> str:
    parsed = scoring.parse_atom_spec(spec)
    if parsed is None:
        return "?"
    chain, resno, ins, atom = parsed
    return f"{_residue_label(imol, chain, resno, ins)} {atom.strip()}".rstrip()


@dataclass
class Found:
    label: str
    residues: Tuple[Residue, ...]
    show: Callable[[], None]
    clash: Optional[tuple] = None


def _show_residue(imol: int, chain: str, resno: int, ins: str) -> Callable[[], None]:
    def show() -> None:
        from coot_commands import focus
        focus.show_residue(imol, chain, resno, ins)
    return show


def _show_point(point: Sequence[float]) -> Callable[[], None]:
    def show() -> None:
        coot.set_rotation_centre(*point[:3])
    return show


def _residue_found(imol: int, residue: Residue, detail: str = "", name: str = "") -> Found:
    label = _residue_label(imol, *residue, name=name) + (f" ({detail})" if detail else "")
    return Found(label, (residue,), _show_residue(imol, *residue))


def _nearest(imol: int, point: Sequence[float]) -> str:
    best, best_d = None, NEAREST_RADIUS
    try:
        specs = _as_list(coot.residues_near_position_py(imol, [float(c) for c in point[:3]], NEAREST_RADIUS))
    except Exception:
        return ""
    for spec in specs:
        residue = scoring.parse_residue_spec(spec)
        if residue is None:
            continue
        for atom in scoring.residue_atoms(imol, *residue):
            try:
                d = math.dist([float(c) for c in atom[2][:3]], point[:3])
            except (IndexError, TypeError, ValueError):
                continue
            if d < best_d:
                best, best_d = residue, d
    return f", next to {_residue_label(imol, *best)}" if best else ""


_walk: List[Found] = []
_walk_position = -1

_last_blobs: List[Tuple[float, float, float]] = []
_last_blob_volumes: List[float] = []
_blobs_searched = False
_last_peaks: List[Tuple[float, float, float]] = []
_last_peak_labels: List[str] = []
_peaks_searched = False
_last_clashes: list = []
_last_clash_labels: List[str] = []


def _remember(items: List[Found]) -> None:
    global _walk, _walk_position
    _walk, _walk_position = list(items), -1


def _remember_clashes(items: List[Found]) -> None:
    global _last_clashes, _last_clash_labels
    clashes = [f for f in items if f.clash]
    _last_clashes = [f.clash for f in clashes]
    _last_clash_labels = [f.label for f in clashes]


class _Numbered:

    def __init__(self, labels, missing, none_found: str = ""):
        self._labels = labels
        self.missing = missing
        self.none_found = none_found

    def candidates(self) -> list[str]:
        return [str(i) for i in range(1, len(self._labels()) + 1)]

    def label(self, value: str) -> str:
        labels = self._labels()
        i = int(value)
        return f"{value} ({labels[i - 1]})" if 1 <= i <= len(labels) else value

    def describe(self) -> str:
        n = len(self._labels())
        if n:
            return f"a number from 1 to {n}"
        missing = self.missing() if callable(self.missing) else self.missing
        return missing or self.none_found


BLOB_NUMBER = _Numbered(
    lambda: [f"{v:.1f} Å³ at {_xyz(p)}" for p, v in zip(_last_blobs, _last_blob_volumes)],
    lambda: "a blob number - run 'find blobs' first" if not _blobs_searched else "",
    "a blob, but the last 'find blobs' found none - try a lower cut-off, e.g. 'find blobs above 2 sigma'")
PEAK_NUMBER = _Numbered(
    lambda: _last_peak_labels,
    lambda: "a peak number - run 'find difference map peaks' first" if not _peaks_searched else "",
    "a peak, but the last search found none - try a lower cut-off, e.g. "
    "'find difference map peaks above 3 sigma'")
CLASH_NUMBER = _Numbered(lambda: _last_clash_labels, "a clash number - run 'check clashes' first")


@dataclass
class _Scope:
    imol: int
    where: str
    keep: Optional[Set[Residue]]

    def wants(self, found: Found) -> bool:
        return self.keep is None or any(r in self.keep for r in found.residues)


def _scopes(sel: Optional[str], model: Optional[str] = None) -> List[_Scope]:
    if not sel:
        imol = resolve_model(model)
        return [_Scope(imol, f"Model {imol}", None)]
    text = sel
    resolve_selection(text)
    found = coot.selection_residue_specs_py(text) or {}
    whole_model = text.lower().startswith("model")
    scopes = []
    for imol, specs in sorted(found.items()):
        imol = int(imol)
        where = f"Model {imol}" if whole_model else f"{text[0].upper()}{text[1:]} in model {imol}"
        scopes.append(_Scope(imol, where, {(str(c), int(n), str(i or "")) for c, n, i in specs}))
    return scopes


@dataclass
class _Check:
    noun: str
    plural: str
    criterion: str
    order: str
    find: Callable[[int], List[Found]]
    numbered: str = ""

    def heading(self, n: int) -> str:
        criterion = f" ({self.criterion})" if self.criterion else ""
        if n == 0:
            return f"no {self.plural}{criterion}"
        order = f", {self.order}" if self.order else ""
        return f"{_plural(n, self.noun, self.plural)}{criterion}{order}:"

    def labels(self, items: List[Found], start: int = 1) -> List[str]:
        if not self.numbered:
            return [f.label for f in items]
        return [f"{self.numbered} {i}: {f.label}" for i, f in enumerate(items, start=start)]


def _bullets(labels: List[str], limit: int, indent: str = "  ") -> List[str]:
    lines = [f"{indent}• {label}" for label in labels[:limit]]
    if len(labels) > limit:
        lines.append(f"{indent}  ... and {len(labels) - limit} more")
    return lines


def _run(check: _Check, sel: Optional[str], hint: str = WALK_HINT) -> str:
    if coot is None:
        return f"Checked {check.plural}"
    blocks, walk = [], []
    for scope in _scopes(sel):
        items = [f for f in check.find(scope.imol) if scope.wants(f)]
        labels = check.labels(items, start=len(walk) + 1)
        walk.extend(items)
        blocks.append("\n".join([f"{scope.where}: {check.heading(len(items))}"] + _bullets(labels, LIST_LIMIT)))
    _remember(walk)
    if check.numbered == "clash":
        _remember_clashes(walk)
    return "\n\n".join(blocks) + (f"\n{hint}" if walk else "")


def _rama_outliers(imol: int) -> List[Found]:
    """Each entry of ``all_molecule_ramachandran_score_py(imol)[5]`` is
    ``[[phi, psi], residue_spec, score, [prev, this, next names]]``."""
    try:
        scored = _as_list(coot.all_molecule_ramachandran_score_py(imol)[5])
    except Exception:
        return []
    out = []
    for item in sorted((i for i in scored if isinstance(i, (list, tuple)) and len(i) >= 3
                        and i[2] < RAMA_OUTLIER), key=lambda i: i[2]):
        residue = scoring.parse_residue_spec(item[1])
        if residue is None:
            continue
        names = item[3] if len(item) > 3 and isinstance(item[3], (list, tuple)) else []
        name = str(names[1]).strip() if len(names) > 1 else ""
        out.append(_residue_found(imol, residue, f"{_percent(item[2] * 100)} likely", name))
    return out


def _rotamer_outliers(imol: int) -> List[Found]:
    """``rotamer_graphs_py`` gives ``[chain, resno, ins, percent, rotamer name]`` per residue."""
    try:
        entries = _as_list(coot.rotamer_graphs_py(imol))
    except Exception:
        return []
    out = []
    for chain, resno, ins, percent, rotamer in sorted(
            (e for e in entries if isinstance(e, (list, tuple)) and len(e) >= 5
             and e[4] != "Missing Atoms" and e[3] >= 0), key=lambda e: e[3]):
        name = _residue_name(imol, chain, resno, ins or "") or str(rotamer)
        if name in scoring.NO_ROTAMER:
            continue
        outlier_below = scoring.rotamer_band_for(name)[0]
        if percent < outlier_below:
            out.append(_residue_found(imol, (chain, resno, ins or ""),
                                      f"{_percent(percent)} likely, outlier below {outlier_below:g}%"))
    return out


def _clashes(imol: int) -> List[Found]:
    overlaps = [o for o in scoring.atom_overlaps(imol)
                if not o.get("is-h-bond") and o.get("overlap-volume", 0) >= CLASH_VOLUME]
    out = []
    for o in sorted(overlaps, key=lambda o: o.get("overlap-volume", 0), reverse=True):
        spec_1, spec_2 = o.get("atom-1-spec"), o.get("atom-2-spec")

        def show(spec_1=spec_1, spec_2=spec_2) -> None:
            from coot_commands import focus
            focus.show_contact(imol, spec_1, spec_2)

        residues = tuple(r for r in (_atom_residue(spec_1), _atom_residue(spec_2)) if r)
        label = (f"{_atom_label(imol, spec_1)} - {_atom_label(imol, spec_2)} "
                 f"({o.get('overlap-volume', 0):.1f} Å³)")
        out.append(Found(label, residues, show, clash=(imol, spec_1, spec_2)))
    return out


def _c_beta_distance(entry) -> float:
    """Each entry is ``[residue_spec, {alt_conf: distance}]``; the largest alt conf counts."""
    distances = entry[1] if isinstance(entry, (list, tuple)) and len(entry) > 1 else None
    try:
        return max(distances.values()) if isinstance(distances, dict) and distances else 0.0
    except (TypeError, ValueError):
        return 0.0


def _c_beta_outliers(imol: int) -> List[Found]:
    if not hasattr(coot, "c_beta_deviations_py"):
        return []
    entries = [e for e in _as_list(coot.c_beta_deviations_py(imol)) if _c_beta_distance(e) > C_BETA_OUTLIER]
    out = []
    for entry in sorted(entries, key=_c_beta_distance, reverse=True):
        residue = scoring.parse_residue_spec(entry[0])
        if residue is not None:
            out.append(_residue_found(imol, residue, f"{_c_beta_distance(entry):.2f} Å"))
    return out


def _chiral_errors(imol: int) -> List[Found]:
    if not hasattr(coot, "chiral_volume_errors_py"):
        return []
    out = []
    for spec in _as_list(coot.chiral_volume_errors_py(imol)):
        residue = _atom_residue(spec)
        if residue is not None:
            out.append(Found(_atom_label(imol, spec), (residue,), _show_residue(imol, *residue)))
    return out


def _missing_atoms(imol: int) -> List[Found]:
    try:
        info = _as_list(coot.missing_atom_info_py(imol))
    except Exception:
        return []
    return [_residue_found(imol, (str(e[0]), int(e[1]), str(e[2]) if len(e) > 2 else ""))
            for e in info if isinstance(e, (list, tuple)) and len(e) >= 2]


def _cis_peptides(imol: int) -> List[Found]:
    """``cis_peptides_py`` gives ``[residue_spec_1, residue_spec_2, omega in degrees]``."""
    try:
        entries = _as_list(coot.cis_peptides_py(imol))
    except Exception:
        return []
    out = []
    for entry in entries:
        if not isinstance(entry, (list, tuple)) or len(entry) < 3:
            continue
        first, second = scoring.parse_residue_spec(entry[0]), scoring.parse_residue_spec(entry[1])
        if first is None or second is None:
            continue
        before_pro = ", before proline, usually fine" if _residue_name(imol, *second) == "PRO" else ""
        label = (f"{_residue_label(imol, *first)} - {_residue_label(imol, *second)} "
                 f"(omega {entry[2]:.0f}°{before_pro})")
        out.append(Found(label, (first, second), _show_residue(imol, *second)))
    return out


def _non_standard_residues(imol: int) -> List[Found]:
    try:
        names = {str(n).strip() for n in _as_list(coot.non_standard_residue_names_py(imol))}
        residues = _as_list(coot.all_residues_with_serial_numbers_py(imol))
    except Exception:
        return []
    out = []
    for entry in residues:
        if not isinstance(entry, (list, tuple)) or len(entry) < 3:
            continue
        residue = (str(entry[1]), int(entry[2]), str(entry[3] or "") if len(entry) > 3 else "")
        if _residue_name(imol, *residue) in names:
            out.append(_residue_found(imol, residue))
    return out


def _crowded_waters(imol: int) -> List[Found]:
    """``highly_coordinated_waters_py`` gives ``[metal guesses, waters]``: a guess is
    ``[atom_spec, element]``, a water is ``[atom_spec, [neighbour specs]]``."""
    try:
        result = _as_list(coot.highly_coordinated_waters_py(imol, WATER_CONTACTS, WATER_DISTANCE))
    except Exception:
        return []
    guesses = {_atom_residue(m[0]): m[1] for m in (_as_list(result[0]) if result else [])
               if isinstance(m, (list, tuple)) and len(m) >= 2}
    waters = [w for w in (_as_list(result[1]) if len(result) > 1 else [])
              if isinstance(w, (list, tuple)) and len(w) >= 2 and _atom_residue(w[0])]
    out = []
    for centre, neighbours in sorted(waters, key=lambda w: len(_as_list(w[1])), reverse=True):
        residue = _atom_residue(centre)
        guess = f", looks like {guesses[residue]}" if residue in guesses else ""
        out.append(_residue_found(imol, residue, f"{_plural(len(_as_list(neighbours)), 'contact')}{guess}"))
    listed = {f.residues[0] for f in out}
    for residue, element in guesses.items():
        if residue is not None and residue not in listed:
            out.append(_residue_found(imol, residue, f"looks like {element}"))
    return out


RAMACHANDRAN = _Check("Ramachandran outlier", "Ramachandran outliers",
                      f"below {RAMA_OUTLIER * 100:g}% likely", "least likely first", _rama_outliers)
ROTAMERS = _Check("rotamer outlier", "rotamer outliers", f"below {scoring.ROTAMER_OUTLIER:g}% likely",
                  "least likely first", _rotamer_outliers)
CLASHES = _Check("clash", "clashes", f"overlaps of {CLASH_VOLUME:g} Å³ or more, not counting H-bonds",
                 "worst first", _clashes, numbered="clash")
C_BETA = _Check("C-beta deviation", "C-beta deviations", f"above {C_BETA_OUTLIER} Å", "worst first",
                _c_beta_outliers)
CHIRALS = _Check("chiral volume error", "chiral volume errors", "", "", _chiral_errors)
MISSING_ATOMS = _Check("residue with missing atoms", "residues with missing atoms", "", "", _missing_atoms)
CIS_PEPTIDES = _Check("cis peptide", "cis peptides", "", "", _cis_peptides)
NON_STANDARD = _Check("non-standard residue", "non-standard residues",
                      "not a standard amino acid or water", "", _non_standard_residues)
WATERS = _Check("highly coordinated water", "highly coordinated waters",
                f"{WATER_CONTACTS} or more contacts within {WATER_DISTANCE} Å - possible ions",
                "most contacts first", _crowded_waters)

EVERYTHING = (RAMACHANDRAN, ROTAMERS, CLASHES, C_BETA, CHIRALS, MISSING_ATOMS)


def _with_scope(bases: Sequence[str]) -> List[str]:
    return [t for base in bases for t in (f"{base} [(in|of|for) {{sel}}]", f"{base} {{near=near|around}} {{sel}}")]


def _scoped(sel: Optional[str], near: Optional[str]) -> Optional[str]:
    return f"residues near {sel}" if near and sel else sel


@command(template=_with_scope(["check everything"]) + ["check model [{model}]"],
         synonyms={"check": ["validate"], "everything": ["all", "outliers", "anomalies"]},
         examples=["check everything", "check model 1", "check everything in chain A"],
         category=CATEGORY,
         arg_types={"sel": ArgType.SELECTION, "near": ("near", "around"), "model": ArgType.MODEL},
         notes="Runs every model check at once - Ramachandran, rotamers, clashes, C-beta "
               "deviations, chiral volumes and missing atoms - and lists the worst few of each. "
               + SCOPE_NOTE)
def check_model(sel: Optional[str] = None, near: Optional[str] = None,
                model: Optional[str] = None) -> str:
    """Run every model check and list the worst problems of each kind."""
    if coot is None:
        return "Checked everything"
    blocks, walk, clashes = [], [], []
    for scope in _scopes(_scoped(sel, near), model):
        lines, total = [], 0
        for check in EVERYTHING:
            items = [f for f in check.find(scope.imol) if scope.wants(f)]
            if not items:
                continue
            start = len(clashes) + 1 if check is CLASHES else 1
            lines.append(f"  {check.heading(len(items))}")
            lines.extend(_bullets(check.labels(items, start), SECTION_LIMIT, indent="    "))
            total += len(items)
            walk.extend(items)
            if check is CLASHES:
                clashes.extend(items)
        summary = _plural(total, "problem") if total else "no problems found"
        blocks.append("\n".join([f"{scope.where}: {summary}"] + lines))
    _remember(walk)
    _remember_clashes(clashes)
    hint = CLASH_HINT if clashes else WALK_HINT
    return "\n\n".join(blocks) + (f"\n{hint}" if walk else "")


def _check_command(bases, example: str, notes: str, **extra):
    def decorate(fn):
        return command(template=_with_scope([bases] if isinstance(bases, str) else bases),
                       synonyms={**_CHECK, **extra.pop("synonyms", {})},
                       examples=[example, f"{example} in chain A", f"{example} near the ligand"],
                       category=CATEGORY,
                       arg_types={"sel": ArgType.SELECTION, "near": ("near", "around")},
                       notes=f"{notes} {SCOPE_NOTE}", **extra)(fn)
    return decorate


@_check_command("check ramachandran [outliers]", "check ramachandran",
                f"Lists residues in improbable regions of the Ramachandran plot (below {RAMA_OUTLIER * 100:g}% likely).")
def check_ramachandran(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List Ramachandran outliers."""
    return _run(RAMACHANDRAN, _scoped(sel, near))


@_check_command("check rotamer|rotamers [outliers]", "check rotamers",
                f"Lists side chains whose rotamer is below {scoring.ROTAMER_OUTLIER:g}% likely - the same "
                "rule as Validate > Validation Outliers and the 'rotamer outliers' selection.")
def check_rotamers(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List rotamer outliers."""
    return _run(ROTAMERS, _scoped(sel, near))


@_check_command("check clash|clashes", "check clashes",
                f"Lists atom overlaps (steric clashes) of {CLASH_VOLUME:g} Å³ or more, not counting "
                "H-bonds - the same rule as the 'clashes' selection - naming both atoms of each pair.",
                synonyms={"clashes": ["atom overlaps", "overlaps"]})
def check_clashes(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List steric clashes (atom overlaps)."""
    return _run(CLASHES, _scoped(sel, near), CLASH_HINT)


@_check_command("check c-beta [deviations]", "check c-beta deviations",
                "Lists residues whose C-beta is more than 0.25 Å from where the backbone puts it - "
                "a sign of a strained or misbuilt residue.",
                synonyms={"c-beta": ["cbeta", "c beta"]})
def check_c_beta(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List C-beta deviations."""
    return _run(C_BETA, _scoped(sel, near))


@_check_command("check chiral|chirals [volume|volumes]", "check chiral volumes",
                "Lists chiral centres with the wrong handedness.",
                synonyms={"chiral": ["chirals", "chirality"]})
def check_chirals(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List chiral volume errors."""
    return _run(CHIRALS, _scoped(sel, near))


@_check_command(["check (cis peptide|cis peptides)"], "check cis peptides",
                "Lists cis peptide bonds. Cis peptides before proline are common and usually fine; "
                "other cis peptides are worth checking.")
def check_cis_peptides(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List cis peptide bonds."""
    return _run(CIS_PEPTIDES, _scoped(sel, near))


@_check_command("check non-standard residue|residues",
                "check non-standard residues",
                "Lists residues that are not standard amino acids or water - ligands, ions, "
                "modified residues and the like.",
                synonyms={"non-standard": ["unusual"]})
def check_non_standard_residues(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List non-standard residues."""
    return _run(NON_STANDARD, _scoped(sel, near))


@_check_command(["check missing atom|atoms",
                 "check residues with missing atoms"],
                "check missing atoms", "Lists residues that are missing atoms from their dictionary.")
def check_missing_atoms(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List residues with missing atoms."""
    return _run(MISSING_ATOMS, _scoped(sel, near))


@_check_command(["check (highly coordinated) water|waters",
                 "check water|waters"], "check waters",
                f"Lists waters with {WATER_CONTACTS} or more contacts within {WATER_DISTANCE} Å, "
                "which may be misassigned ions.")
def check_waters(sel: Optional[str] = None, near: Optional[str] = None) -> str:
    """List highly coordinated waters (possible ions)."""
    return _run(WATERS, _scoped(sel, near))


def _map_templates(thing: str) -> List[str]:
    return [f"find {thing} [[of|in|for] model {{model}}] [(in|using|on) map {{map}}] [above {{sigma}}[sigma]]",
            f"find {thing} [[of|in|for] model {{model}}] above {{sigma}}[sigma] (in|using|on) map {{map}}"]


_MAP_SYNONYMS = {"find": ["check", "list", "show"], "above": ["over", "at"], "sigma": ["rmsd"]}
_MAP_ARGS = {"model": ArgType.MODEL, "map": ArgType.MAP, "sigma": ArgType.NUMBER}


def _coot_blob_cut_off() -> float:
    try:
        return float(coot.get_text_for_find_waters_sigma_cut_off())
    except Exception:
        return 1.4


def _map_listing(heading: str, labels: List[str], hint: str) -> str:
    return "\n".join([heading] + _bullets(labels, LIST_LIMIT) + ([hint] if labels else []))


@command(template=_map_templates("[unmodelled] blobs"),
         synonyms={**_MAP_SYNONYMS, "unmodelled": ["unbuilt", "missing"]},
         examples=["find blobs", "find unmodelled blobs", "find blobs above 3 sigma",
                   "find blobs in map 2 above 3 sigma", "find blobs above 3 sigma in map 2"],
         category=CATEGORY,
         arg_types=_MAP_ARGS,
         notes="Lists peaks of density not accounted for by the model - candidate sites for "
               "waters, ligands or unbuilt residues - largest first, each with the residue it "
               "sits next to. The search masks out density within 1.9 Å of the model and finds "
               "the peaks left over. Defaults match Coot's Find Blobs dialog: the first loaded "
               "map, at Coot's find-waters cut-off (1.4 sigma unless changed). Name another map "
               "with 'in map N' (e.g. the difference map) or a threshold with 'above 3 sigma'.")
def find_blobs(model: Optional[str] = None, map: Optional[str] = None,
               sigma: Optional[str] = None) -> str:
    """List unmodelled density blobs (candidate build sites)."""
    imol = resolve_model(model)
    if coot is None:
        return f"Searched for blobs in model {imol}"
    cut_off = as_float(sigma, "sigma cut-off") if sigma is not None else _coot_blob_cut_off()
    maps = loaded_maps()
    imol_map = resolve_map(map) if map is not None else int(maps[0]) if maps else resolve_map(None)

    blobs = sorted((b for b in _as_list(coot.find_blobs_py(imol, imol_map, cut_off))
                    if isinstance(b, (list, tuple)) and len(b) >= 2), key=lambda b: b[1], reverse=True)
    global _last_blobs, _last_blob_volumes, _blobs_searched
    _blobs_searched = True
    _last_blobs = [tuple(float(c) for c in b[0][:3]) for b in blobs]
    _last_blob_volumes = [float(b[1]) for b in blobs]
    criterion = f"above {cut_off:g} sigma on map {imol_map}"
    if not blobs:
        _remember([])
        return f"Model {imol}: no unmodelled blobs ({criterion})"
    found = []
    for i, (point, volume) in enumerate(zip(_last_blobs, _last_blob_volumes), start=1):
        near = _nearest(imol, point) if i <= LIST_LIMIT else ""
        found.append(Found(f"blob {i}: {volume:.1f} Å³ at {_xyz(point)}{near}", (), _show_point(point)))
    _remember(found)
    return _map_listing(f"Model {imol}: {_plural(len(blobs), 'unmodelled blob')} ({criterion}), largest first:",
                        [f.label for f in found], "Use 'go to blob N' or 'next one' to look at them")


@command(template=_map_templates("difference map peaks"),
         synonyms=_MAP_SYNONYMS,
         examples=["find difference map peaks", "find difference map peaks above 3 sigma"],
         category=CATEGORY,
         arg_types=_MAP_ARGS,
         notes="Lists peaks in the Fo-Fc difference map, strongest first, each with the residue "
               "it sits next to. Positive peaks are density the model is missing (atoms, waters, "
               "ligands); negative peaks are model where there is no density. Uses the first "
               f"difference map at {PEAK_LEVEL:g} sigma unless told otherwise. " + ACTIVE_MODEL_NOTE)
def find_difference_map_peaks(model: Optional[str] = None, map: Optional[str] = None,
                              sigma: Optional[str] = None) -> str:
    """List positive and negative difference map peaks."""
    imol = resolve_model(model)
    level = as_float(sigma, "sigma cut-off") if sigma is not None else PEAK_LEVEL
    imol_map = resolve_map(map) if map is not None else first_difference_map()
    if imol_map is None:
        raise CommandError("no difference map loaded - open your data (e.g. 'load tutorial') "
                           "to get an Fo-Fc difference map first")
    if coot is None:
        return f"Searched for difference map peaks on map {imol_map}"
    if not coot.map_is_difference_map(imol_map):
        raise CommandError(f"map {imol_map} is not a difference map - name an Fo-Fc map, "
                           "e.g. 'find difference map peaks in map 2'")
    try:
        coot.difference_map_peaks(imol_map, imol, level, 2.0, 1, 1, 1)
    except Exception:
        pass
    try:
        peaks = _as_list(coot.map_peaks_around_molecule_py(imol_map, level, 1, imol))
        rmsd = float(coot.map_sigma_py(imol_map) or 0.0)
    except Exception:
        peaks, rmsd = [], 0.0
    peaks = sorted((p for p in peaks if isinstance(p, (list, tuple)) and len(p) >= 2),
                   key=lambda p: abs(p[0]), reverse=True)
    global _last_peaks, _last_peak_labels, _peaks_searched
    _peaks_searched = True
    _last_peaks = [tuple(float(c) for c in p[1][:3]) for p in peaks]
    _last_peak_labels = []
    found = []
    for i, ((value, _), point) in enumerate(zip(peaks, _last_peaks), start=1):
        height = f"{value / rmsd:+.1f} sigma" if rmsd > 0 else f"{value:+.3g}"
        _last_peak_labels.append(f"{height} at {_xyz(point)}")
        near = _nearest(imol, point) if i <= LIST_LIMIT else ""
        found.append(Found(f"peak {i}: {_last_peak_labels[-1]}{near}", (), _show_point(point)))
    _remember(found)
    criterion = f"above {level:g} sigma on map {imol_map}"
    if not found:
        return f"Model {imol}: no difference map peaks ({criterion})"
    return _map_listing(f"Model {imol}: {_plural(len(found), 'difference map peak')} ({criterion}), "
                        "strongest first:", [f.label for f in found],
                        "Positive peaks are missing model, negative peaks are misplaced model. "
                        "Use 'go to peak N' or 'next one' to look at them")


def _sync_walk(matches: Callable[[Found], bool]) -> None:
    global _walk_position
    _walk_position = next((i for i, f in enumerate(_walk) if matches(f)), _walk_position)


def _go_to_numbered(n: str, noun: str, points: list, search: str) -> str:
    index = as_int(n, f"{noun} number")
    if not points:
        raise CommandError(f"no {noun}s to go to - run '{search}' first")
    if index < 1 or index > len(points):
        raise CommandError(f"{noun} {index} does not exist - there are {len(points)} "
                           f"(numbered 1 to {len(points)})")
    point = points[index - 1]
    _sync_walk(lambda f: f.label.startswith(f"{noun} {index}:"))
    if coot is not None:
        coot.set_rotation_centre(*point)
    return f"Centred on {noun} {index} at {_xyz(point)}"


@command(template="go to blob {n=\\d+}",
         synonyms={"go to": ["centre on", "goto"]},
         examples=["go to blob 1"],
         category="Go to",
         arg_types={"n": BLOB_NUMBER},
         notes="Centres the view on one of the blobs from the most recent 'find blobs', "
               "numbered from 1 (largest first).")
def go_to_blob(n: str) -> str:
    """Centre the view on a blob from the last 'find blobs' result."""
    return _go_to_numbered(n, "blob", _last_blobs, "find blobs")


@command(template="go to peak {n=\\d+}",
         synonyms={"go to": ["centre on", "goto"]},
         examples=["go to peak 1"],
         category="Go to",
         arg_types={"n": PEAK_NUMBER},
         notes="Centres the view on one of the peaks from the most recent 'find difference map "
               "peaks', numbered from 1 (strongest first).")
def go_to_peak(n: str) -> str:
    """Centre the view on a peak from the last difference map peak search."""
    return _go_to_numbered(n, "peak", _last_peaks, "find difference map peaks")


@command(template="go to clash {n=\\d+}",
         synonyms={"go to": ["centre on", "goto", "zoom to"]},
         examples=["go to clash 1"],
         category="Go to",
         arg_types={"n": CLASH_NUMBER},
         notes="Frames one of the clashes found by the most recent 'check clashes' OR 'check "
               "everything', numbered from 1 (largest first). Unlike going to a residue, this "
               "fits BOTH clashing residues in the view - a clash is a relationship between two "
               "things and you cannot judge it while one of them is off screen. Either command "
               "populates the list, so there is no need to re-run the clash search.")
def go_to_clash(n: str) -> str:
    """Centre and zoom on one clash from the last clash search."""
    from coot_commands import focus
    index = as_int(n, "clash number")
    if not _last_clashes:
        raise CommandError("no clashes to go to - run 'check clashes' or 'check everything' first")
    if index < 1 or index > len(_last_clashes):
        raise CommandError(f"clash {index} does not exist - there are {len(_last_clashes)} "
                           f"(numbered 1 to {len(_last_clashes)})")
    imol, spec_1, spec_2 = _last_clashes[index - 1]
    pair = f"{_atom_label(imol, spec_1)} - {_atom_label(imol, spec_2)}"
    _sync_walk(lambda f: f.clash == _last_clashes[index - 1])
    if focus.show_contact(imol, spec_1, spec_2) is None:
        return f"Could not frame clash {index} ({pair})"
    return f"Framed clash {index}: {pair}"


def _step(direction: int) -> str:
    global _walk_position
    if not _walk:
        raise CommandError("nothing to step through - run a check first, e.g. 'check rotamers'")
    position = _walk_position + direction
    if position < 0 or position >= len(_walk):
        edge = "last" if direction > 0 else "first"
        return f"That was the {edge} one ({max(_walk_position, 0) + 1} of {len(_walk)})"
    _walk_position = position
    item = _walk[position]
    if coot is not None:
        item.show()
    return f"{position + 1} of {len(_walk)}: {item.label}"


_WALK_NOUNS = "one|outlier|problem|blob|clash|peak"


@command(template=f"[go to] next {_WALK_NOUNS}",
         synonyms={"go to": ["goto"]},
         examples=["next one", "go to next outlier"],
         category="Go to",
         notes="Steps forward through the list the last check or search showed - outliers, "
               "clashes, blobs or peaks - centring on each in turn.")
def next_found(**_: Optional[str]) -> str:
    """Go to the next item of the last list."""
    return _step(1)


@command(template=f"[go to] previous {_WALK_NOUNS}",
         synonyms={"go to": ["goto"], "previous": ["prev", "back"]},
         examples=["previous one"],
         category="Go to",
         notes="Steps back through the list the last check or search showed.")
def previous_found(**_: Optional[str]) -> str:
    """Go to the previous item of the last list."""
    return _step(-1)


@command(template="open validation [overlay] [[of|in|for] model {model}]",
         synonyms={"open": ["show", "display"], "overlay": ["panel", "graph", "graphs"]},
         examples=["open validation", "open validation overlay"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Opens Coot's interactive validation overlay (Ramachandran, rotamers, density fit "
               "and more) for a model against the active map. " + ACTIVE_MODEL_NOTE + " "
               + ACTIVE_MAP_NOTE)
def open_validation(model: Optional[str] = None) -> str:
    """Open the interactive validation overlay for a model."""
    imol = resolve_model(model)
    if coot is None:
        return f"Opened validation overlay for model {imol}"
    imol_map = resolve_map(None)
    coot.dynamic_validation_internal(imol, imol_map)
    return f"Opened validation overlay for model {imol} against map {imol_map}"


@command(template="open gln and asn [outliers] [[of|in|for] model {model}]",
         synonyms={"open": ["show", "check"],
                   "gln and asn": ["gln asn", "glutamine and asparagine"]},
         examples=["open gln and asn outliers"],
         category=CATEGORY,
         arg_types={"model": ArgType.MODEL},
         notes="Opens Coot's Gln/Asn B-factor outlier panel, which flags glutamine and "
               "asparagine side chains that may need a 180 degree flip, with a button to flip "
               "each. " + ACTIVE_MODEL_NOTE)
def open_gln_asn(model: Optional[str] = None) -> str:
    """Open the Gln/Asn side-chain flip (B-factor outlier) panel."""
    imol = resolve_model(model)
    if coot is not None:
        coot.gln_asn_b_factor_outliers(imol)
    return f"Opened the Gln/Asn outlier panel for model {imol}"
