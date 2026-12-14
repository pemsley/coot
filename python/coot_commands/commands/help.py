# coot_commands/commands/help.py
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

"""The built-in ``help`` command."""

from __future__ import annotations

import textwrap

from coot_commands.registry import all_commands, command, normalise
from coot_commands.types import CommandError


SELECTION_HELP = """\
Selections - describe atoms in plain English (full guide: doc/selections.md)

  select residues near the ligand          create selection called pocket with ...
  go to the selection                      refine Ramachandran outliers in chain A

Things     chain A   chains A and B   residues 40 to 50   A45   A40 to A50   A/45/CB   /1/A/45
           histidines   HIS residues   CA atoms   sulfur atoms   zinc
           protein   nucleic acid   ligands   waters   ions   hydrogens   main chain   side chains
           helices   strands   loops   N-terminus   C-terminus   alternate conformations
           this residue   residues on screen   model 1   the selection   pocket (a name)
Values     B-factor above 60   occupancy below 1   B-factor between 20 and 40
Validation Ramachandran outliers   rotamer outliers   clashes   poorly fitting residues
           residues with missing atoms
Joining    A45 and A50          same kind: both
           chain A side chains  different kinds: narrows ('and' is optional)
           ligands or ions, A45, A50              adds
           everything except waters and ions      removes
           chain A and (helices or ligands)       groups
Nearby     residues near the ligand               whole residues within 5 A, ligand excluded
           waters within 3.5 A of A45             within includes A45 itself
           chains containing HEM   side chains of residues 40 to 50
           Start with 'residues' or 'chains' to get whole residues or chains.
Commands   select / create selection called X with / name this selection X
           add ... to X / remove ... from X / grow X by 3 A / invert the selection
           describe the selection / list selections / deselect X / clear selections
           go to / colour X red / show X as sticks / hide / delete / save X as x.pdb
Residues   every residue command takes a selection, or the active residue if none:
           refine / regularise / refine sphere around / fix rotamer / autofit / backrub
           pepflip / replace X with ALA / add altconf to / add OXT to / score / refine b-factors of
           Over 50 residues asks first: add 'confirm' to the end to go ahead.
Mouse      Ctrl-click toggles a residue, Ctrl-Shift-drag adds a box, Escape clears"""


@command(template="help [with|on] selections",
         examples=["help selections"],
         category="Help",
         synonyms={"selections": ["selection"]})
def selection_help() -> str:
    """Show how to describe atoms in selections."""
    return SELECTION_HELP


@command(template="help",
         examples=["help"],
         category="Help",
         synonyms={"help": ["commands", "what can i do"]})
def show_help() -> str:
    """List the available commands, grouped by category."""
    # Imported lazily to avoid an import cycle during command auto-discovery.
    from coot_commands.docs import commands_by_category

    lines = ["Available commands (type any of the examples; 'help' and a command, e.g. 'help find blobs', explains it in full):", ""]
    for category, cmds in commands_by_category().items():
        lines.append(f"{category}:")
        for cmd in cmds:
            example = cmd.examples[0] if cmd.examples else cmd.name
            summary = cmd.help_text or ""
            lines.append(f"  {example:<26} {summary}")
        lines.append("")
    return "\n".join(lines).rstrip()


def _usage(template: str) -> str:
    out, depth, i = [], 0, 0
    while i < len(template):
        if template[i] == "{":
            j, depth = i + 1, 1
            while depth:
                depth += {"{": 1, "}": -1}.get(template[j], 0)
                j += 1
            name = template[i + 1:j - 1].split("=", 1)[0]
            out.append(f"<{name}>")
            i = j
        else:
            out.append(template[i])
            i += 1
    return "".join(out)


def _detail(cmd) -> str:
    title = cmd.examples[0] if cmd.examples else cmd.name
    lines = [f"{title}  ({cmd.category})"]
    if cmd.description:
        lines.append(cmd.description)
    if cmd.templates:
        lines.append("")
        lines += [("Usage:    " if n == 0 else "          ") + _usage(t)
                  for n, t in enumerate(cmd.templates.templates)]
    if len(cmd.examples) > 1:
        lines.append("")
        lines.append("Examples: " + cmd.examples[0])
        lines += ["          " + ex for ex in cmd.examples[1:]]
    if cmd.notes:
        lines.append("")
        lines += textwrap.wrap(cmd.notes, 80)
    return "\n".join(lines)


def _starts_with(cmd, words: str) -> bool:
    heads = list(cmd.examples) + ([_usage(t) for t in cmd.templates.templates] if cmd.templates else [])
    return any(h.lower() == words or h.lower().startswith(words + " ") for h in heads)


CLEAR_SCREEN = "\x1b[2J"


@command(template="clear [the] [terminal|screen]",
         examples=["clear"],
         category="Help",
         notes="Empties the Command terminal's output. Your command history (Up and Down) is kept.")
def clear_terminal() -> str:
    """Clear the Command terminal."""
    return CLEAR_SCREEN


@command(template="help [with|on] {topic=.+}",
         examples=["help find blobs", "help refine", "help find blobs above 3 sigma"],
         category="Help",
         notes="Give a whole command to see what it does and every way to write it, or its first "
               "words to list the commands that start that way.")
def command_help(topic: str) -> str:
    """Explain one command in full."""
    words = normalise(topic).rstrip("?")
    own = [c for c in all_commands() if c.handler is not command_help]
    exact = [c for c in own if c.matches(words)]
    starting = [c for c in own if _starts_with(c, words) and c not in exact[:1]]
    if not exact and len(starting) == 1:
        exact, starting = starting, []
    if not exact and not starting:
        raise CommandError(f"no command starts with '{topic}' - type 'help' to list them all")
    parts = [_detail(exact[0])] if exact else []
    if starting:
        heading = (f"Also starting '{topic}':" if exact else
                   f"Commands starting '{topic}' (type 'help' and one of these for more):")
        width = max(len(_title(c)) for c in starting)
        parts.append("\n".join([heading] + [f"  {_title(c):<{width}}   {c.help_text}" for c in starting]))
    return "\n\n".join(parts)


def _title(cmd) -> str:
    return cmd.examples[0] if cmd.examples else cmd.name
