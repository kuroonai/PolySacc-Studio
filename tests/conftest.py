from __future__ import annotations

import pytest

from polysacc.defs import Registry


@pytest.fixture(scope="session")
def registry() -> Registry:
    return Registry.default()
