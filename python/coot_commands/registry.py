# coot_commands/registry.py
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

"""Command registry and matching engine for the Coot command interface."""

from __future__ import annotations

import re
from typing import Callable, Dict, Iterable, Optional, Union

from coot_commands.template import CompiledTemplates
from coot_commands.types import CommandError, NoMatch, UnreadSelection

Handler = Callable[..., str]

# Maps a regex named group to the kind of value it accepts.  Used only by the
# completion engine.
ArgTypes = Dict[str, object]


class Command:
    """A single registered command: a pattern, a handler, and metadata."""

    def __init__(self, pattern: Optional[str], handler: Handler, help_text: str,
                 examples: Iterable[str], category: str,
                 notes: Optional[str],
                 arg_types: Optional[ArgTypes] = None,
                 templates: Optional[Iterable[str]] = None,
                 synonyms: Optional[Dict[str, Iterable[str]]] = None) -> None:
        self.arg_types = dict(arg_types) if arg_types else {}
        self.synonyms = {k: list(v) for k, v in (synonyms or {}).items()}
        self.templates = CompiledTemplates(list(templates), self.arg_types, self.synonyms) if templates else None
        if self.templates:
            pattern = self.templates.pattern
        if pattern is None:
            raise ValueError(f"{handler.__name__}: a command needs a pattern or a template")
        self.regex = re.compile(pattern, re.IGNORECASE)
        self.pattern = pattern
        self.handler = handler
        self.help_text = help_text
        self.examples = tuple(examples)
        self.category = category
        self.notes = notes

    def match(self, text: str):
        """Match *text*; the result has ``groupdict()`` and ``span(name)``."""
        if self.templates:
            return self.templates.match(text)
        return self.regex.match(text)

    def matches(self, text: str) -> list:
        """Every reading of *text*, best first (see :meth:`CompiledTemplates.matches`)."""
        if self.templates:
            return self.templates.matches(text)
        m = self.regex.match(text)
        return [m] if m else []

    @property
    def name(self) -> str:
        return self.handler.__name__

    @property
    def description(self) -> str:
        """The long-form description: the handler docstring, if any."""
        return (self.handler.__doc__ or "").strip()


# The first pattern that matches wins, so more specific patterns should be
# registered first (within a module, that means declaring them earlier).
_COMMANDS = []


def command(pattern: Optional[str] = None, help: Optional[str] = None,
            examples: Iterable[str] = (), category: str = "General",
            notes: Optional[str] = None,
            arg_types: Optional[ArgTypes] = None,
            template: Union[str, Iterable[str], None] = None,
            synonyms: Optional[Dict[str, Iterable[str]]] = None) -> Callable[[Handler], Handler]:
    """Decorator registering *handler* for inputs matching *pattern*.

    Named groups become keyword arguments passed to the handler; an omitted
    optional group arrives as ``None``.

    * *help* - one-line summary (defaults to the handler docstring's first
      line).
    * *examples* - example input strings; the first is treated as the
      canonical form. Use British spelling as the primary example.
    * *template* - instead of *pattern*, one or more templates (see
      :mod:`coot_commands.template`); a template matches the whole input.
    * *synonyms* - other words for a template's words, e.g.
      ``{"delete": ["close", "remove"]}``; accepted only when
      :data:`coot_commands.synonyms.USE_SYNONYMS` is on.
    """
    templates = [template] if isinstance(template, str) else list(template) if template else None
    def decorator(handler: Handler) -> Handler:
        doc_first_line = (handler.__doc__ or "").strip().splitlines()
        default_help = doc_first_line[0] if doc_first_line else ""
        help_text = help if help is not None else default_help
        _COMMANDS.append(Command(pattern, handler, help_text, examples,
                                 category, notes, arg_types, templates, synonyms))
        return handler
    return decorator


def all_commands() -> list[Command]:
    """Return the list of registered :class:`Command` objects."""
    return list(_COMMANDS)


def normalise(text: str) -> str:
    """Collapse runs of whitespace and strip the ends."""
    return re.sub(r"\s+", " ", text.strip())


def unmatched_examples() -> list[tuple[str, str]]:
    """Return ``(command_name, example)`` pairs that don't match their command.

    Tab completion learns a command's shape by matching examples against the
    regex, so a non-matching example mis-classifies its words.
    """
    problems = []
    for cmd in _COMMANDS:
        for example in cmd.examples:
            if not cmd.match(normalise(example)):
                problems.append((cmd.name, example))
    return problems


def dispatch(text: str) -> Optional[str]:
    """Find and run the command matching *text*.

    Returns the handler's result string, or ``None`` if nothing matched.
    Handler exceptions propagate to the caller.  When only selection
    commands matched and none could read the selection, the first reason is
    raised as a :class:`CommandError`.
    """

    # 20260720-PE not ready yet
    from coot_commands.speech import from_speech
    norm = normalise(from_speech(text))
    unread = None
    for cmd in _COMMANDS:
        for match in cmd.matches(norm):
            try:
                return cmd.handler(**match.groupdict())
            except NoMatch as e:
                if unread is None and isinstance(e, UnreadSelection):
                    unread = str(e)
    if unread:
        raise CommandError(unread)
    return None
