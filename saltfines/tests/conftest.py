"""pytest configuration.

The fast tests run in seconds and should be run after every change. Those
marked `slow` involve convergence studies of several minutes and only run
with `--runslow`.

    python -m pytest saltfines/tests -q
    python -m pytest saltfines/tests -q --runslow
"""

import sys
from pathlib import Path

import pytest

# `saltfines` must be importable from the directory that contains it,
# regardless of where pytest was invoked from.
RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))


def pytest_addoption(parser):
    parser.addoption("--runslow", action="store_true", default=False,
                     help="also run the slow tests (convergence)")


def pytest_configure(config):
    config.addinivalue_line("markers",
                            "slow: convergence study, minutes per test")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--runslow"):
        return
    pular = pytest.mark.skip(reason="requires --runslow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(pular)


@pytest.fixture(scope="session")
def params():
    from saltfines import Params
    return Params()
