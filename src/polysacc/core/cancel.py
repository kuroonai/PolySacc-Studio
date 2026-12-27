"""Stopping a long build from outside.

A program that runs a build in a thread of its own (the window does, for its
live display) names a function that says whether the build is still wanted.
The loops of the builders call ``checkpoint`` once per residue, site, copy or
stage; when the build is no longer wanted it raises ``Cancelled`` there. With
no such function named, as on the command line, ``checkpoint`` does nothing.
The function belongs to the thread that named it.
"""

from __future__ import annotations

import threading
from collections.abc import Callable, Iterator
from contextlib import contextmanager

_local = threading.local()


class Cancelled(Exception):
    """A build was stopped because it is no longer wanted. It is not an error
    of the recipe, so it is not a ``ValueError``."""


def checkpoint() -> None:
    """Raise ``Cancelled`` if the build of this thread is no longer wanted."""
    stop = getattr(_local, "stop", None)
    if stop is not None and stop():
        raise Cancelled("the build was stopped")


@contextmanager
def stoppable(stop: Callable[[], bool]) -> Iterator[None]:
    """Within this block the builds of this thread end at their next
    checkpoint once ``stop()`` is true."""
    before = getattr(_local, "stop", None)
    _local.stop = stop
    try:
        yield
    finally:
        _local.stop = before
