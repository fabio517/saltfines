"""Configuracao do pytest.

Os testes rapidos rodam em segundos e devem ser executados a cada alteracao.
Os marcados como `slow` envolvem estudos de convergencia de varios minutos e
so rodam com `--runslow`.

    python -m pytest saltfines/tests -q
    python -m pytest saltfines/tests -q --runslow
"""

import sys
from pathlib import Path

import pytest

# `saltfines` precisa ser importavel a partir do diretorio que o contem,
# independentemente de onde o pytest foi invocado.
RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))


def pytest_addoption(parser):
    parser.addoption("--runslow", action="store_true", default=False,
                     help="roda tambem os testes lentos (convergencia)")


def pytest_configure(config):
    config.addinivalue_line("markers",
                            "slow: estudo de convergencia, minutos por teste")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--runslow"):
        return
    pular = pytest.mark.skip(reason="requer --runslow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(pular)


@pytest.fixture(scope="session")
def params():
    from saltfines import Params
    return Params()
