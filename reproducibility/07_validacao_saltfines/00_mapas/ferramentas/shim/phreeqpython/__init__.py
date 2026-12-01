"""Shim minimo de `phreeqpython` sobre `phreeqpy` 0.6.0 (IPhreeqc 3.7.3 embarcado).

Existe so para que `saltfines.chemistry.phreeqc` e `.benchmarks` (que fazem
`import phreeqpython`) rodem sem instalar nada e sem editar o pacote saltfines.
Implementa apenas a superficie usada por esses modulos:
    PhreeqPython(database=...).ip.{run_string, get_error_string,
                                   get_selected_output_array, get_version_string}
Uso: PYTHONPATH=<este diretorio>/shim python ...
"""
import sys as _rp_sys, pathlib as _rp_pl  # reproducibility: shared locations (paths.py)
_rp_sys.path.insert(0, str(next(q for q in _rp_pl.Path(__file__).resolve().parents if (q / "paths.py").is_file())))
import paths as RP  # noqa: E402
import os

from phreeqpy.iphreeqc import phreeqc_dll

__version__ = "shim-0.0 (phreeqpy IPhreeqc 3.7.3)"
DB_DIR = os.environ.get("PHREEQC_DB_DIR", RP.PHREEQC_DATABASE_DIR)


class _IP:
    def __init__(self, database):
        self._ip = phreeqc_dll.IPhreeqc()
        path = database if os.path.isabs(database) else os.path.join(DB_DIR, database)
        self._ip.load_database(path)
        self._db = path

    def run_string(self, s):
        # a lib de phreeqpy levanta excecao em erro; o chamador consulta get_error_string
        try:
            self._ip.run_string(s)
        except Exception as exc:                       # noqa: BLE001
            self._err = str(exc)

    def get_error_string(self):
        return getattr(self, "_err", "") or self._ip.get_error_string()

    def get_selected_output_array(self):
        return self._ip.get_selected_output_array()

    def get_version_string(self):
        return "IPhreeqc 3.7.3 (phreeqpy 0.6.0 shim)"


class PhreeqPython:
    def __init__(self, database="phreeqc.dat"):
        self.ip = _IP(database)
