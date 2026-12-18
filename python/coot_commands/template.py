# coot_commands/template.py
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

"""Command templates: the shape of a command written as words and slots.

    refine [selection] {sel}
    (zoom to|centre on|go to) {sel}
    remove {expression} (from|out of) [the] [selection] {name}
    grow {name} by {distance}[Å|angstroms]
    set [the] selection style [to] {style=halos|outline}

``a|b`` are alternative words, ``(a b|c)`` alternatives of several words,
``[...]`` is optional, ``{name}`` is a slot whose pattern comes from its
argument type and ``{name=regex}`` gives the pattern directly.  A ``[...]``
written straight after a slot is an optional suffix such as a unit, with or
without a space.  A template matches the whole input, with an optional
trailing ``?``.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass, replace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple, Union

from coot_commands import synonyms as synonyms_mod


@dataclass(frozen=True)
class Words:
    alternatives: Tuple[Tuple[str, ...], ...]
    optional: bool = False
    hidden: Tuple[Tuple[str, ...], ...] = ()

    @property
    def accepted(self) -> Tuple[Tuple[str, ...], ...]:
        return self.alternatives + self.hidden


@dataclass(frozen=True)
class Slot:
    name: str
    optional: bool = False
    pattern: Optional[str] = None
    suffix: Optional[Words] = None


Element = Union[Words, Slot]


def _words(text: str, optional: bool) -> Words:
    alternatives = tuple(tuple(alt.split()) for alt in text.split("|"))
    if any(not alt for alt in alternatives):
        raise ValueError(f"empty alternative in {text!r}")
    return Words(alternatives, optional)


def _closing(template: str, start: int, opening: str, closing: str) -> int:
    depth = 0
    for i in range(start, len(template)):
        if template[i] == opening:
            depth += 1
        elif template[i] == closing:
            depth -= 1
            if depth == 0:
                return i
    raise ValueError(f"unmatched {opening!r} in template {template!r}")


def _slot(body: str, optional: bool) -> Slot:
    name, _, pattern = body.partition("=")
    if not name.isidentifier():
        raise ValueError(f"bad slot name {name!r}")
    return Slot(name, optional, pattern or None)


def _split_top(body: str) -> List[str]:
    parts, depth, last = [], 0, 0
    for i, c in enumerate(body):
        if c in "{[(":
            depth += 1
        elif c in "}])":
            depth -= 1
        elif c == "|" and depth == 0:
            parts.append(body[last:i])
            last = i + 1
    parts.append(body[last:])
    return [p.strip() for p in parts]


def parse(template: str) -> List[List[Element]]:
    """The plain sequences of elements *template* can stand for.

    A group holding slots or other groups, such as ``[of model {model}]``,
    is spelled out: one sequence with it and, when optional, one without.
    """
    variants: List[List[Element]] = [[]]

    def add(element: Element) -> None:
        for variant in variants:
            variant.append(element)

    i = 0
    while i < len(template):
        c = template[i]
        if c.isspace():
            i += 1
        elif c == "{":
            end = _closing(template, i, "{", "}")
            slot = _slot(template[i + 1:end], False)
            i = end + 1
            if i < len(template) and template[i] == "[":
                close = _closing(template, i, "[", "]")
                slot = Slot(slot.name, slot.optional, slot.pattern, _words(template[i + 1:close], True))
                i = close + 1
            add(slot)
        elif c in "[(":
            closing = "]" if c == "[" else ")"
            end = _closing(template, i, c, closing)
            body = template[i + 1:end].strip()
            optional = c == "["
            i = end + 1
            if body.startswith("{") and body.endswith("}") and body.count("{") == 1:
                add(_slot(body[1:-1], optional))
            elif not any(ch in body for ch in "{[("):
                add(_words(body, optional))
            else:
                choices = [v for part in _split_top(body) for v in parse(part)]
                if optional:
                    choices.append([])
                variants = [variant + choice for variant in variants for choice in choices]
        else:
            end = i
            while end < len(template) and not template[end].isspace():
                end += 1
            add(_words(template[i:end], False))
            i = end
    return variants


def _expand_words(words: Words, synonyms: Mapping[str, Sequence[str]], use_synonyms: bool) -> Words:
    seen = set(words.alternatives)
    hidden = []
    for alt in words.alternatives:
        options = [[(w,)] + [tuple(a.split()) for a in synonyms_mod.alternatives(w, synonyms, use_synonyms)]
                   for w in alt]
        whole = [tuple(a.split()) for a in synonyms_mod.alternatives(" ".join(alt), synonyms, use_synonyms)]
        for combo in itertools.chain((tuple(itertools.chain(*c)) for c in itertools.product(*options)), whole):
            if combo not in seen:
                seen.add(combo)
                hidden.append(combo)
    return replace(words, hidden=tuple(hidden))


def _single_word(element: Element) -> Optional[str]:
    if isinstance(element, Words) and not element.optional and len(element.alternatives) == 1 \
            and len(element.alternatives[0]) == 1:
        return element.alternatives[0][0]
    return None


def _join_phrases(elements: Sequence[Element], keys: Sequence[str]) -> List[Element]:
    """Merge runs of single required words that spell a multi-word key into one."""
    phrases = sorted((k.split() for k in keys if " " in k), key=len, reverse=True)
    out: List[Element] = []
    i = 0
    while i < len(elements):
        for phrase in phrases:
            run = [_single_word(e) for e in elements[i:i + len(phrase)]]
            if len(run) == len(phrase) and all(run) and [w.lower() for w in run] == phrase:
                out.append(Words((tuple(run),)))
                i += len(phrase)
                break
        else:
            out.append(elements[i])
            i += 1
    return out


def _expand_slot(slot: Slot, synonyms: Mapping[str, Sequence[str]], use_synonyms: bool) -> Slot:
    if slot.suffix:
        slot = replace(slot, suffix=_expand_words(slot.suffix, synonyms, use_synonyms))
    if use_synonyms and slot.pattern:
        literals = {p.lower() for p in slot.pattern.split("|")}
        extra = [re.escape(v) for k, values in synonyms.items() if k in literals for v in values]
        if extra:
            slot = replace(slot, pattern=slot.pattern + "|" + "|".join(extra))
    return slot


def expand(elements: Sequence[Element], synonyms: Mapping[str, Sequence[str]],
           use_synonyms: bool) -> List[Element]:
    """*elements* with the other accepted spellings (and synonyms, if used) added."""
    keys = list(synonyms_mod.SPELLINGS) + (list(synonyms) if use_synonyms else [])
    out: List[Element] = []
    for element in _join_phrases(elements, keys):
        if isinstance(element, Words):
            out.append(_expand_words(element, synonyms, use_synonyms))
        else:
            out.append(_expand_slot(element, synonyms, use_synonyms))
    return out


def _words_regex(words: Words) -> str:
    alternatives = sorted((" ".join(re.escape(w) for w in alt) for alt in words.accepted),
                          key=len, reverse=True)
    return "(?:" + "|".join(alternatives) + ")"


def _slot_regex(slot: Slot, spec: object, group: str) -> str:
    pattern = slot.pattern or slot_pattern(spec)
    regex = f"(?P<{group}>{pattern})"
    if slot.suffix:
        regex += "(?: ?" + _words_regex(slot.suffix) + ")?"
    return regex


def slot_pattern(spec: object) -> str:
    pattern = getattr(spec, "pattern", None)
    if isinstance(pattern, str):
        return pattern
    if isinstance(spec, (tuple, list)):
        return "(?:" + "|".join(sorted((re.escape(str(v)) for v in spec), key=len, reverse=True)) + ")"
    return r"\S+?"


def compile_elements(elements: Sequence[Element], arg_types: Dict[str, object],
                     group_suffix: str = "", lazy_words: bool = False) -> str:
    """A regex matching the whole of an input shaped like *elements*.

    With *lazy_words*, optional words are skipped when the input can be read
    without them, so a slot after them gets those words instead.
    """
    out = ""
    started = False
    for element in elements:
        if isinstance(element, Words):
            piece = _words_regex(element)
        else:
            piece = _slot_regex(element, arg_types.get(element.name), element.name + group_suffix)
        skip = "??" if lazy_words and isinstance(element, Words) else "?"
        if not element.optional:
            out += (" " if started else "") + piece
            started = True
        elif started:
            out += "(?: " + piece + ")" + skip
        else:
            out += "(?:" + piece + " )" + skip
    return out + r"\??$"


class TemplateMatch:
    """A match against one of several templates, with the slot names restored."""

    def __init__(self, match: re.Match, names: Dict[str, str]) -> None:
        self._match = match
        self._names = names

    def groupdict(self) -> Dict[str, Optional[str]]:
        out: Dict[str, Optional[str]] = {}
        for group, value in self._match.groupdict().items():
            name = self._names[group]
            if out.get(name) is None:
                out[name] = value
        return out

    def span(self, name: str) -> Tuple[int, int]:
        for group, original in self._names.items():
            if original == name and self._match.span(group)[0] >= 0:
                return self._match.span(group)
        return (-1, -1)

    def end(self, *args) -> int:
        return self._match.end(*args)


class CompiledTemplates:
    """Several templates compiled into one regex."""

    def __init__(self, templates: Sequence[str], arg_types: Dict[str, object],
                 synonyms: Optional[Mapping[str, Sequence[str]]] = None,
                 use_synonyms: Optional[bool] = None) -> None:
        if use_synonyms is None:
            use_synonyms = synonyms_mod.USE_SYNONYMS
        self.templates = tuple(templates)
        self.synonyms = {k.lower(): list(v) for k, v in (synonyms or {}).items()}
        self.elements = [expand(variant, self.synonyms, use_synonyms)
                         for t in self.templates for variant in parse(t)]
        self.names: Dict[str, str] = {}
        pieces, lazy = [], []
        for k, elements in enumerate(self.elements):
            suffix = f"__{k}" if len(self.elements) > 1 else ""
            for element in elements:
                if isinstance(element, Slot):
                    self.names[element.name + suffix] = element.name
            pieces.append("(?:" + compile_elements(elements, arg_types, suffix) + ")")
            lazy.append("(?:" + compile_elements(elements, arg_types, suffix, lazy_words=True) + ")")
        self.pattern = "|".join(pieces)
        self.regex = re.compile(self.pattern, re.IGNORECASE)
        self.lazy_regex = re.compile("|".join(lazy), re.IGNORECASE)

    def match(self, text: str) -> Optional[TemplateMatch]:
        m = self.regex.match(text)
        return TemplateMatch(m, self.names) if m else None

    def matches(self, text: str) -> List[TemplateMatch]:
        """Every distinct reading of *text*: optional words taken, then left to the slots."""
        out: List[TemplateMatch] = []
        for regex in (self.regex, self.lazy_regex):
            m = regex.match(text)
            if m and all(TemplateMatch(m, self.names).groupdict() != o.groupdict() for o in out):
                out.append(TemplateMatch(m, self.names))
        return out

    def slot_names(self) -> List[str]:
        return list(dict.fromkeys(self.names.values()))
