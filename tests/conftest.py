from __future__ import annotations

import pytest

from polysacc.defs import Registry


@pytest.fixture(scope="session")
def registry() -> Registry:
    return Registry.default()


@pytest.fixture(autouse=True)
def _own_settings(tmp_path_factory, monkeypatch):
    """Tests never read or write the settings file of the person running them."""
    path = tmp_path_factory.mktemp("settings") / "settings.yaml"
    monkeypatch.setenv("POLYSACC_SETTINGS", str(path))
