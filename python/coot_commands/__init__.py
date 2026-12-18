# coot_commands/__init__.py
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

"""Natural-language command package for Coot.

To add commands, drop a new module into ``coot_commands/commands/`` (and
list it in ``python/Makefile.am``).
"""

from __future__ import annotations

import importlib
import pkgutil

from . import commands


def _discover_command_modules() -> None:
    """Import every module under coot_commands.commands so they register."""
    names = [name for _finder, name, _ispkg in pkgutil.iter_modules(commands.__path__)]
    for name in sorted(names, key=lambda name: name == "selection"):
        importlib.import_module(f"{__name__}.commands.{name}")


_discover_command_modules()

from . import context_tools  # noqa: E402,F401
