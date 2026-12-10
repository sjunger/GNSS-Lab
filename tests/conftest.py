"""Shared test setup."""

import pytest


@pytest.fixture(autouse=True)
def _drift_file(tmp_path, monkeypatch):
    """Tests never touch the user's stored clock drift (gnsslab.drift)."""
    monkeypatch.setenv("GNSSLAB_DRIFT_FILE", str(tmp_path / "drift.json"))
