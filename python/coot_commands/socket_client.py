# coot_commands/socket_client.py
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

"""Talk to a running Coot from another process, over its JSON-RPC socket.

Runs a ``python.exec`` on Coot's length-prefixed JSON-RPC socket
(``src/json-rpc.cc``).  The server processes the request on Coot's GTK idle
function, so the executed code runs on the main thread.

The frame format is a 4-byte big-endian length prefix followed by the JSON
payload, in both directions.

Coot's listener tracks a single global client connection and only
``accept()``s a new one once the previous one has disconnected. So
:meth:`CootSocketClient.exec_python` opens a new connection for *each* call
and closes it once the response has been read: a long-lived connection would
starve every other client (the AI tab included).
"""

from __future__ import annotations

import json
import os
import socket
import struct
import time
from typing import Any, Dict, Optional

DEFAULT_HOST = "127.0.0.1"
# Coot's default remote-control port (vte.cc falls back to 9090 when it is unset).
DEFAULT_PORT = 9090


class CootSocketError(RuntimeError):
    """A transport-level failure talking to Coot (connection or protocol)."""


class CootSocketClient:
    """A client for Coot's length-prefixed JSON-RPC socket."""

    def __init__(self, host: str = DEFAULT_HOST, port: Optional[int] = None,
                 timeout: float = 30.0) -> None:
        self.host = host
        self.port = port if port is not None else int(
            os.environ.get("COOT_RPC_PORT", DEFAULT_PORT))
        self.timeout = timeout
        self._next_id = 1

    def _connect(self, retries: int = 15, delay: float = 0.2) -> socket.socket:
        """Open a new connection to Coot, retrying briefly so a startup race
        can't fail us.

        Coot brings the listener up and spawns this process at nearly the same
        moment, so the first connect can land a hair too early.
        """
        last_error: Optional[OSError] = None
        for attempt in range(max(1, retries)):
            try:
                return socket.create_connection(
                    (self.host, self.port), timeout=self.timeout)
            except OSError as e:
                last_error = e
                if attempt < retries - 1:
                    time.sleep(delay)
        raise CootSocketError(
            f"cannot connect to Coot at {self.host}:{self.port} after "
            f"{retries} attempts: {last_error}") from None

    def connect(self, retries: int = 15, delay: float = 0.2) -> None:
        """Probe that Coot is reachable, without holding a connection open.

        Raises :class:`CootSocketError` if Coot cannot be reached.
        """
        self._connect(retries=retries, delay=delay).close()

    def close(self) -> None:
        """No-op: kept for backwards compatibility."""

    @staticmethod
    def _send_frame(sock: socket.socket, payload: bytes) -> None:
        sock.sendall(struct.pack(">I", len(payload)) + payload)

    @staticmethod
    def _recv_exactly(sock: socket.socket, n: int) -> bytes:
        chunks = []
        remaining = n
        while remaining > 0:
            chunk = sock.recv(remaining)
            if not chunk:
                raise CootSocketError("Coot closed the connection")
            chunks.append(chunk)
            remaining -= len(chunk)
        return b"".join(chunks)

    def _recv_frame(self, sock: socket.socket) -> bytes:
        (length,) = struct.unpack(">I", self._recv_exactly(sock, 4))
        return self._recv_exactly(sock, length)

    def exec_python(self, code: str) -> str:
        """Evaluate *code* (a single expression) in Coot; return its value string.

        Raises :class:`CootSocketError` on a transport failure (including a
        timeout waiting for the response) or if the server reports an error.
        """
        request_id = self._next_id
        self._next_id += 1
        request = {
            "jsonrpc": "2.0",
            "id": request_id,
            "method": "python.exec",
            "params": {"code": code},
        }
        sock = self._connect()
        try:
            self._send_frame(sock, json.dumps(request).encode("utf-8"))
            response = json.loads(self._recv_frame(sock).decode("utf-8"))
        except socket.timeout as e:
            raise CootSocketError(
                f"timed out waiting for Coot's response after {self.timeout}s") from e
        except OSError as e:
            raise CootSocketError(f"lost connection to Coot: {e}") from e
        finally:
            sock.close()
        if "error" in response:
            message = response["error"].get("message", "unknown error")
            raise CootSocketError(f"Coot error: {message}")
        result = response.get("result") or {}
        return result.get("value", "")


def make_socket_executor(client: CootSocketClient):
    """Return an ``execute(name, args)`` that runs a command inside Coot.

    The command runs as a single ``__import__`` expression so no separate
    import statement is needed.
    """
    def execute(name: str, args: Dict[str, Any]) -> str:
        args_json = json.dumps(args)
        code = (
            "__import__('coot_commands.tools', fromlist=['execute_tool'])"
            ".execute_tool({name!r}, __import__('json').loads({args!r}))"
        ).format(name=name, args=args_json)
        return client.exec_python(code)
    return execute
