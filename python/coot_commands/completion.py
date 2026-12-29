# coot_commands/completion.py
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

"""Tab completion for the Coot command interface.

Each command's template is walked word by word; the words it allows next
are offered, and argument values come from ``arg_types``.
"""

from __future__ import annotations

import re
from typing import List, Optional, Sequence, Tuple

from coot_commands import selection_completion
from coot_commands.registry import all_commands, normalise
from coot_commands.template import Slot, Words, slot_pattern
from coot_commands.types import ArgType, selection_names

def _spec_candidates(spec: object) -> List[str]:
    """Resolve an ``arg_types`` entry to its current candidate strings."""
    if spec is None:
        return []
    getter = getattr(spec, "candidates", None)
    if callable(getter):
        try:
            return [str(v) for v in getter()]
        except Exception:
            return []
    if callable(spec):
        try:
            return [str(v) for v in spec()]
        except Exception:
            return []
    if isinstance(spec, str):
        return [spec]
    try:
        return [str(v) for v in spec]
    except TypeError:
        return []


def _spec_candidates_for(spec: object, partial: str) -> List[str]:
    """Candidates for *spec* aware of the *partial* word being completed."""
    getter = getattr(spec, "candidates_for", None)
    if callable(getter):
        try:
            return [str(v) for v in getter(partial)]
        except Exception:
            return []
    return _spec_candidates(spec)


def _spec_label(spec: object, value: str) -> str:
    """Display label for an argument *value*, or the value itself."""
    labeller = getattr(spec, "label", None)
    if callable(labeller):
        try:
            return str(labeller(value))
        except Exception:
            return value
    return value


WORD, VALUE, COLOUR, SELECTION, NAME = "word", "value", "colour", "selection", "name"


def _value_kind(spec: object) -> str:
    if spec is ArgType.COLOUR:
        return COLOUR
    if spec is ArgType.SELECTION_NAME:
        return NAME
    return VALUE


def _sorted(candidates: Sequence[str]) -> List[str]:
    """Sort candidates numerically when they are all numbers, else by name."""
    items = list(candidates)
    if items and all(c.isdigit() for c in items):
        return sorted(items, key=int)
    return sorted(items)


def _common_prefix(strings: Sequence[str]) -> str:
    """Longest common (case-sensitive) prefix of *strings*."""
    if not strings:
        return ""
    lo = min(strings)
    hi = max(strings)
    n = 0
    for a, b in zip(lo, hi):
        if a != b:
            break
        n += 1
    return lo[:n]


def _takes_selection(cmd) -> bool:
    return any(spec is ArgType.SELECTION for spec in cmd.arg_types.values())


def _variants(cmd):
    return cmd.templates.elements if cmd.templates else []


def _claimed_by_other(fixed: Sequence[str]) -> bool:
    """Do the typed words already fit a command that takes no selection?"""
    for cmd in all_commands():
        if _takes_selection(cmd):
            continue
        for elements in _variants(cmd):
            if _Walker(cmd, elements, "", "").walk(0, list(fixed)):
                return True
    return False


def _shared_lead(word: str) -> bool:
    """Does *word* also lead a command that takes no selection?"""
    word = word.lower()
    for cmd in all_commands():
        if _takes_selection(cmd):
            continue
        for elements in _variants(cmd):
            first = elements[0] if elements else None
            if isinstance(first, Words) and any(alt[0].lower() == word for alt in first.accepted):
                return True
    return False


def _flatten(elements) -> list:
    out = []
    for element in elements:
        out.append(element)
        if isinstance(element, Slot) and element.suffix:
            out.append(element.suffix)
    return out


class _Walker:
    """Follows typed words through one command's template, collecting next words."""

    def __init__(self, cmd, elements, lead: str, partial: str) -> None:
        self.cmd = cmd
        self.elements = _flatten(elements)
        self.lead = lead
        self.partial = partial
        self.low = partial.lower()
        self.found: dict = {}
        self.inside: dict = {}
        self.past_selection = False
        self.free = False
        self.selection_could_start = False
        self.expected: List[Tuple[int, object]] = []

    def offer(self, value: str, label: str, kind: str) -> None:
        if value.lower().startswith(self.low):
            self.found.setdefault(value, (label, kind != WORD, kind))

    def walk(self, i: int, words: Sequence[str]) -> bool:
        """Offer what may follow *words* from element *i*; False if they can't fit."""
        if i >= len(self.elements):
            return not words
        element = self.elements[i]
        fits = False
        if element.optional and self.walk(i + 1, words):
            fits = True
        if isinstance(element, Words):
            fits = self._words(i, element, words) or fits
        elif self.cmd.arg_types.get(element.name) is ArgType.SELECTION:
            fits = self._selection(i, words) or fits
        else:
            fits = self._value(i, element, words) or fits
        return fits

    def _words(self, i: int, element: Words, words: Sequence[str]) -> bool:
        fits = False
        lowered = [w.lower() for w in words]
        quiet = element.optional and not words and not self.partial
        for alt in element.accepted:
            alt_low = [w.lower() for w in alt]
            if len(words) < len(alt) and lowered == alt_low[:len(words)]:
                if not quiet and (words or alt in element.alternatives):
                    self.offer(alt[len(words)], alt[len(words)], WORD)
                fits = True
            elif lowered[:len(alt)] == alt_low and self.walk(i + 1, words[len(alt):]):
                fits = True
        return fits

    def _value(self, i: int, slot: Slot, words: Sequence[str]) -> bool:
        spec = self.cmd.arg_types.get(slot.name)
        options = _spec_candidates_for(spec, self.partial)
        kind = _value_kind(spec)
        if not words:
            if not slot.optional:
                self.expected.append((i, slot))
            if not options:
                self.free = True
            for value in options:
                self.offer(value, _spec_label(spec, value), kind)
            return True
        fits = False
        lowered = [w.lower() for w in words]
        for value in options:
            parts = value.lower().split(" ")
            if 1 < len(parts) and len(words) < len(parts) and parts[:len(words)] == lowered:
                self.offer(value.split(" ")[len(words)], value.split(" ")[len(words)], kind)
                fits = True
        word_regex = re.compile(slot_pattern(spec) if slot.pattern is None else slot.pattern, re.IGNORECASE)
        allowed = {o.lower() for o in options}
        for k in range(1, len(words) + 1):
            value = " ".join(words[:k])
            if not word_regex.fullmatch(value):
                continue
            if allowed and value.lower() not in allowed:
                continue
            if self.walk(i + 1, words[k:]):
                fits = True
        return fits

    def _selection(self, i: int, words: Sequence[str]) -> bool:
        tail_started = ended_inside = False
        for k in range(1, len(words)):
            if selection_completion.after_a_thing(words[:k]) and self.walk(i + 1, words[k:]):
                tail_started = True
                if not selection_completion.leads_to_thing(words[:k + 1]):
                    ended_inside = True
        if words and not tail_started and selection_completion.after_a_thing(words):
            self.walk(i + 1, [])
        if ended_inside:
            self.past_selection = True
            return True
        if not words:
            self.expected.append((i, self.elements[i]))
        if not words and len(self.partial) < 2 and _shared_lead(self.lead):
            self.free = True
            self.selection_could_start = bool(self.partial) and any(
                c.lower().startswith(self.low) for c in selection_completion.candidates([], self.partial))
            return True
        names = {n.lower() for n in selection_names()}
        values = selection_completion.value_words()
        for value in selection_completion.candidates(words, self.partial):
            low = value.lower()
            if low.startswith(self.low):
                kind = NAME if low in names else VALUE if low in values else SELECTION
                self.inside.setdefault(value, (value, True, kind))
        return True


def _gather(fixed: Sequence[str], partial: str) -> Tuple[dict, bool, bool]:
    """Candidate next words after *fixed*, whether a free value could come instead, and whether *partial* could start a selection."""
    found: dict = {}
    inside: dict = {}
    past_selection = free = selection_could_start = False
    claimed = None
    lead = fixed[0] if fixed else ""
    for cmd in all_commands():
        if _takes_selection(cmd) and len(fixed) > 1:
            if claimed is None:
                claimed = _claimed_by_other(fixed)
            if claimed:
                continue
        for elements in _variants(cmd):
            walker = _Walker(cmd, elements, lead, partial)
            walker.walk(0, list(fixed))
            past_selection = past_selection or walker.past_selection
            free = free or walker.free
            selection_could_start = selection_could_start or walker.selection_could_start
            for value, entry in walker.found.items():
                found.setdefault(value, entry)
            for value, entry in walker.inside.items():
                inside.setdefault(value, entry)
    if not past_selection:
        for value, entry in inside.items():
            found.setdefault(value, entry)
    return found, free, selection_could_start


def _is_complete(words: Sequence[str]) -> bool:
    """Do the joined *words* already form a complete, dispatchable command?"""
    text = normalise(" ".join(words))
    if not text:
        return False
    return any(m and m.end() == len(text)
               for m in (cmd.match(text) for cmd in all_commands()))


def _extend_forced(fixed: List[str]) -> List[str]:
    """Pull in any further words that are forced, for multi-word completion.

    Stops at a complete command, an ambiguous choice, or an argument value.
    """
    while not _is_complete(fixed):
        nxt, free, _ = _gather(fixed, "")
        if len(nxt) != 1 or free:
            break
        value, (_, is_arg, _) = next(iter(nxt.items()))
        if is_arg:
            break
        fixed = fixed + [value]
    return fixed


def complete(text: str) -> Tuple[str, List[str]]:
    """Complete the command line *text*.

    Returns ``(replacement, options)``:

    * *replacement* is the new command-line text.  It is empty when there is
      nothing to complete or no progress can be made.
    * *options* is non-empty only when the completion is ambiguous.
    """
    replacement, options = complete_with_kinds(text)
    return replacement, [label for label, _ in options]


def complete_with_kinds(text: str) -> Tuple[str, List[Tuple[str, str]]]:
    """As :func:`complete`, with each option paired with its kind (word, value, colour, selection, name)."""
    raw = text or ""
    norm = normalise(raw)
    trailing_space = bool(raw) and raw[-1].isspace()
    words = norm.split(" ") if norm else []

    if trailing_space or not words:
        fixed, partial = words, ""
    else:
        fixed, partial = words[:-1], words[-1]

    found, free, selection_could_start = _gather(fixed, partial)
    if not found:
        return "", []

    ordered = _sorted(list(found))
    options = [(found[v][0], found[v][2]) for v in ordered]
    if free and not partial:
        return " ".join(fixed) + " ", options
    if selection_could_start and len(ordered) == 1:
        return " ".join(fixed + [partial]), options
    if len(ordered) == 1:
        value = ordered[0]
        chosen = fixed + [value]
        if not found[value][1]:
            chosen = _extend_forced(chosen)
        if value.endswith("/"):
            return " ".join(chosen), []
        return " ".join(chosen) + " ", []

    prefix = _common_prefix(ordered)
    word = prefix if len(prefix) >= len(partial) else partial
    replacement = " ".join(fixed + [word]) if (fixed or word) else ""
    return replacement, options


_DESCRIPTIONS = {
    ArgType.MODEL: "a model number",
    ArgType.MAP: "a map number",
    ArgType.COLOUR: "a colour",
    ArgType.PATH: "a file name",
    ArgType.RESIDUE: "a residue such as A45",
    ArgType.SELECTION: "a selection such as 'residues near the ligand'",
    ArgType.SELECTION_NAME: "the name of a selection",
    ArgType.NAME: "a name",
    ArgType.NUMBER: "a number",
}


def _describe(cmd, element) -> str:
    spec = cmd.arg_types.get(element.name)
    describer = getattr(spec, "describe", None)
    if callable(describer):
        return describer()
    if spec is ArgType.NAME and element.name != "name":
        return f"a {element.name}"
    if spec in _DESCRIPTIONS:
        return _DESCRIPTIONS[spec]
    pattern = element.pattern or ""
    if pattern and re.fullmatch(pattern, "1") and not re.fullmatch(pattern, "A", re.IGNORECASE):
        return "a number"
    if isinstance(spec, (tuple, list)) and spec:
        return " or ".join(f"'{v}'" for v in list(spec)[:4])
    return f"a {element.name}"


def missing_value(text: str) -> Optional[str]:
    """If *text* stops just before a value some command needs, say which value."""
    words = normalise(text or "").split(" ")
    if not words or not words[0]:
        return None
    typed = " ".join(words)
    needs: dict = {}
    for cmd in all_commands():
        for elements in _variants(cmd):
            walker = _Walker(cmd, elements, words[0], "")
            if not walker.walk(0, list(words)):
                continue
            for _, element in walker.expected:
                examples = needs.setdefault(_describe(cmd, element), [])
                spec = cmd.arg_types.get(element.name)
                if callable(getattr(spec, "describe", None)) and not _spec_candidates(spec):
                    continue
                examples.extend(e for e in cmd.examples
                                if normalise(e).lower().startswith(typed.lower() + " "))
    if not needs:
        return None
    hints = []
    for description, examples in list(needs.items())[:2]:
        hint = f"'{typed}' needs {description}"
        if examples:
            hint += f", e.g. '{min(examples, key=len)}'"
        hints.append(hint)
    return "; or ".join(hints)
