"""Shared test settings."""

import pytest


@pytest.fixture(autouse=True)
def _allow_hand_built_sheets(monkeypatch, request):
    """Let tests pass hand-built sample sheets to search and graft.

    Tests marked ``ingest_required`` exercise the real ingest requirement.
    """
    if "ingest_required" not in request.keywords:
        monkeypatch.setenv("TWIG_TESTING_ALLOW_UNINGESTED", "1")


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "ingest_required: run without the hand-built sheet bypass"
    )
