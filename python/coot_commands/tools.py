# coot_commands/tools.py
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

"""Expose the command registry to a tool-calling language model.

Turns each :func:`~coot_commands.registry.command` into an OpenAI-style *tool*
and runs a tool call the model emits back through the registered handler.

The handler signature is the source of truth for a command's parameters:
required (no default) versus optional (default ``None``, resolved to the
active molecule).
"""

from __future__ import annotations

import inspect
from typing import Any, Dict, Iterable, List, Optional

from coot_commands.registry import Command, all_commands
from coot_commands.types import ArgType, CommandError

# The value the model supplies is always coerced to a string before the
# handler sees it (handlers expect the same strings the regex would capture),
# so every parameter is typed "string".
_ARG_DESCRIPTIONS = {
    ArgType.MODEL: "Model (molecule) number, e.g. \"0\".",
    ArgType.MAP: "Map (molecule) number, e.g. \"1\".",
    ArgType.COLOUR: "A colour name, e.g. \"red\" or \"sky blue\".",
    ArgType.RESIDUE: "A residue: chain and number, e.g. \"A/45\", or a CID "
                     "such as \"/0/A/45/CB\" (molecule 0, atom CB).",
    ArgType.SELECTION: "A named selection (e.g. \"pocket\") or a plain-English description of "
                       "atoms, e.g. \"residues near the ligand\", \"chain A side chains\", "
                       "\"A45 and A50\", \"waters within 3.5 Å of A45\", "
                       "\"Ramachandran outliers in chain B\", \"residues with B-factor above 60\".",
    ArgType.SELECTION_NAME: "The name of a selection made earlier, e.g. \"pocket\".",
    ArgType.NAME: "A new name: one word, not a keyword and not like a residue (A45).",
    ArgType.NUMBER: "A number, e.g. \"3\" or \"2.5\".",
}

# The fallback the shared resolvers apply when the model omits an optional
# argument (see coot_commands.types).
_ARG_OMIT_HINTS = {
    ArgType.MODEL: " Omit to act on the active model.",
    ArgType.MAP: " Omit to use the map set for refinement.",
    ArgType.RESIDUE: " Omit to act on the residue at the centre of the screen.",
}


def _handler_params(cmd: Command) -> List[inspect.Parameter]:
    """The command's real arguments: named handler params, minus ``**kwargs``."""
    sig = inspect.signature(cmd.handler)
    return [p for p in sig.parameters.values()
            if p.kind in (inspect.Parameter.POSITIONAL_OR_KEYWORD,
                          inspect.Parameter.KEYWORD_ONLY)]


def _param_schema(cmd: Command, param: inspect.Parameter) -> Dict[str, Any]:
    """JSON schema for one parameter, described using its :class:`ArgType`."""
    arg_type = cmd.arg_types.get(param.name)
    required = param.default is inspect.Parameter.empty
    description = _ARG_DESCRIPTIONS.get(arg_type, "")
    if not required:
        description += _ARG_OMIT_HINTS.get(arg_type, "")
    schema: Dict[str, Any] = {"type": "string"}
    if description:
        schema["description"] = description.strip()
    return schema


def _description(cmd: Command) -> str:
    """The tool description: the command's help plus its example phrasings."""
    text = (cmd.help_text or cmd.description or cmd.name).strip()
    if cmd.examples:
        text += "\n\nExample phrasings: " + "; ".join(
            f'"{ex}"' for ex in cmd.examples[:4])
    return text


def command_to_tool(cmd: Command) -> Dict[str, Any]:
    """Render one :class:`Command` as an OpenAI-style tool definition."""
    properties: Dict[str, Any] = {}
    required: List[str] = []
    for param in _handler_params(cmd):
        properties[param.name] = _param_schema(cmd, param)
        if param.default is inspect.Parameter.empty:
            required.append(param.name)
    parameters: Dict[str, Any] = {"type": "object", "properties": properties}
    if required:
        parameters["required"] = required
    return {
        "type": "function",
        "function": {
            "name": cmd.name,
            "description": _description(cmd),
            "parameters": parameters,
        },
    }


def _commands_by_name() -> Dict[str, Command]:
    """Map tool name -> command, keeping the first on a name clash."""
    by_name: Dict[str, Command] = {}
    for cmd in all_commands():
        by_name.setdefault(cmd.name, cmd)
    return by_name


def command_tools(names: Optional[Iterable[str]] = None) -> List[Dict[str, Any]]:
    """Return tool definitions for the registered commands.

    Pass *names* to expose only a subset; by default every command is exposed.
    """
    by_name = _commands_by_name()
    selected = list(by_name) if names is None else [n for n in names if n in by_name]
    return [command_to_tool(by_name[n]) for n in selected]


# Custom (context/query) tools: agent-only tools that are NOT @command regex
# handlers. They are always exposed to the model (never dropped by retrieval).
_CUSTOM_TOOLS: Dict[str, Dict[str, Any]] = {}


def custom_tool(name: str, description: str,
                parameters: Optional[Dict[str, Any]] = None) -> Callable:
    """Register *handler* as an agent tool named *name*.

    *parameters* is a JSON-schema object for the arguments (default: none).  The
    handler returns a result string; it receives the model-supplied arguments
    as keyword arguments.
    """
    schema_params = parameters or {"type": "object", "properties": {}}

    def decorator(handler: Callable[..., str]) -> Callable[..., str]:
        _CUSTOM_TOOLS[name] = {
            "schema": {
                "type": "function",
                "function": {
                    "name": name,
                    "description": description,
                    "parameters": schema_params,
                },
            },
            "handler": handler,
        }
        return handler

    return decorator


def custom_tools() -> List[Dict[str, Any]]:
    """Tool definitions for the always-available custom (context) tools."""
    return [entry["schema"] for entry in _CUSTOM_TOOLS.values()]


def _custom_kwargs(handler: Callable, arguments: Dict[str, Any]) -> Dict[str, Any]:
    """Filter *arguments* to those the custom *handler* actually accepts."""
    sig = inspect.signature(handler)
    if any(p.kind == inspect.Parameter.VAR_KEYWORD for p in sig.parameters.values()):
        return dict(arguments)
    allowed = {name for name, p in sig.parameters.items()
               if p.kind in (inspect.Parameter.POSITIONAL_OR_KEYWORD,
                             inspect.Parameter.KEYWORD_ONLY)}
    return {k: v for k, v in arguments.items() if k in allowed}


def execute_tool(name: str, arguments: Optional[Dict[str, Any]] = None) -> str:
    """Run the tool *name* (custom tool or command) with *arguments*.

    Returns the handler's result string, or a readable error string (never
    raises) so the agent loop can feed failures straight back to the model.

    Command arguments are coerced to strings, mirroring what
    ``registry.dispatch`` passes from a regex ``groupdict``; a missing argument
    arrives as ``None``.
    """
    arguments = arguments or {}

    custom = _CUSTOM_TOOLS.get(name)
    if custom is not None:
        try:
            return custom["handler"](**_custom_kwargs(custom["handler"], arguments))
        except CommandError as e:
            return f"Error: {e}"
        except Exception as e:  # noqa: BLE001 - report any failure to the model
            return f"Error running '{name}': {e}"

    cmd = _commands_by_name().get(name)
    if cmd is None:
        return f"Error: unknown command '{name}'"
    kwargs = {}
    for param in _handler_params(cmd):
        value = arguments.get(param.name)
        kwargs[param.name] = None if value is None else str(value)
    try:
        return cmd.handler(**kwargs)
    except CommandError as e:
        return f"Error: {e}"
    except Exception as e:  # noqa: BLE001 - report any handler failure to the model
        return f"Error running '{name}': {e}"
