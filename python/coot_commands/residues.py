# coot_commands/residues.py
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

"""The residues a command acts on: a selection, or the active residue when none is named."""

from __future__ import annotations

from typing import Callable, Dict, List, Optional, Tuple

from coot_commands.types import CommandError, _require_coot, ask_to_confirm, resolve_selection

Spec = Tuple[str, int, str]
ByModel = Dict[int, List[Spec]]

RESIDUES_NOTE = ("Takes any selection (A45, A40 to A50, chain A, rotamer outliers near the "
                 "ligand); with none, the active residue (the one at the centre of the screen).")


def residues(sel: Optional[str]) -> ByModel:
    """The residues of *sel* by model, in model order; the active residue when *sel* is empty."""
    c = _require_coot()
    if not sel:
        active = c.active_residue_py()
        if not active:
            raise CommandError("no active residue - centre on a residue or name one, e.g. A45")
        return {int(active[0]): [(str(active[1]), int(active[2]), str(active[3] or ""))]}
    resolve_selection(sel)
    found = c.selection_residue_specs_py(sel) or {}
    by_model = {int(imol): [(str(ch), int(n), str(ins or "")) for ch, n, ins in specs]
                for imol, specs in found.items()}
    if count(by_model) == 1:
        from coot_commands.focus import follow_residue
        (imol, [(chain, resno, ins)]), = by_model.items()
        follow_residue(imol, chain, resno, ins)
    return by_model


def count(by_model: ByModel) -> int:
    return sum(len(specs) for specs in by_model.values())


def runs(specs: List[Spec]) -> List[Tuple[str, int, int]]:
    """*specs* as unbroken stretches ``(chain, first, last)``; an insertion code breaks a stretch."""
    out: List[Tuple[str, int, int, bool]] = []
    for chain, resno, ins in specs:
        if out and not ins and not out[-1][3] and out[-1][0] == chain and out[-1][2] == resno - 1:
            out[-1] = (chain, out[-1][1], resno, False)
        else:
            out.append((chain, resno, resno, bool(ins)))
    return [(chain, first, last) for chain, first, last, _ in out]


def one_stretch(specs: List[Spec]) -> Optional[Tuple[str, int, int]]:
    """The single unbroken stretch *specs* make, or None."""
    stretches = runs(specs)
    if len(stretches) == 1 and not any(ins for _, _, ins in specs):
        return stretches[0]
    return None


def name(spec: Spec) -> str:
    chain, resno, ins = spec
    return f"{chain}/{resno}{ins}" if chain else f"residue {resno}{ins}"


def _join(items: List[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def describe(by_model: ByModel, limit: int = 6) -> str:
    """'A/1 and B/1 in model 0', 'A/40-50 in model 0', or '189 residues in model 0 (chains A and B)'."""
    parts = []
    total = count(by_model)
    for imol, specs in sorted(by_model.items()):
        if not specs:
            continue
        stretch = one_stretch(specs)
        if stretch and stretch[1] != stretch[2] and stretch[0]:
            parts.append(f"{stretch[0]}/{stretch[1]}-{stretch[2]} in model {imol}")
        elif total <= limit:
            parts.append(f"{_join([name(s) for s in specs])} in model {imol}")
        else:
            chains = list(dict.fromkeys(spec[0] for spec in specs))
            named = [c for c in chains if c]
            where = ("chain " if len(named) == 1 else "chains ") + _join(named) if named else ""
            if len(named) < len(chains):
                where = (where + " and residues" if where else "residues") + " with no chain ID"
            n = len(specs)
            parts.append(f"{n} residue{'' if n == 1 else 's'} in model {imol} ({where})")
    return "; ".join(parts)


def check_size(by_model: ByModel, verb: str, command: str, confirm: Optional[str]) -> Optional[str]:
    """Ask before acting on a large selection; None to go ahead.  *command* is what to type again with 'confirm'."""
    return ask_to_confirm(count(by_model), f"{verb} {describe(by_model)}", command, confirm)


def each(by_model: ByModel, act: Callable[[int, str, int, str], str], done: str) -> str:
    """Run *act(imol, chain, resno, ins)* on every residue.

    One residue gives *act*'s own message; several give '<done> <residues>',
    with any residues that failed listed after it.
    """
    messages, failed, succeeded = [], [], {}
    for imol, specs in sorted(by_model.items()):
        for chain, resno, ins in specs:
            try:
                messages.append(act(imol, chain, resno, ins))
                succeeded.setdefault(imol, []).append((chain, resno, ins))
            except CommandError as e:
                failed.append(f"{name((chain, resno, ins))}: {e}")
    if count(by_model) == 1:
        if failed:
            raise CommandError(failed[0].split(": ", 1)[1])
        return messages[0]
    listed = "; ".join(failed[:5]) + ("; ..." if len(failed) > 5 else "")
    if not succeeded:
        raise CommandError(f"Failed for all {len(failed)}: {listed}")
    text = f"{done} {describe(succeeded)}"
    if failed:
        text += f". Failed for {len(failed)}: {listed}"
    return text
