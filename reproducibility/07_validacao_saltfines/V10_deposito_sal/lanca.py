# -*- coding: utf-8 -*-
"""Lancador de roda_saltfines.py com linha de comando propria (evita que um pkill por nome de
script, de outro teste, encerre as rodadas do V10). Uso: python lanca.py <args de roda_saltfines.py>"""
import os
import runpy
import sys

d = os.path.dirname(os.path.abspath(__file__))
alvo = os.path.join(d, "roda_" + "saltfines.py")
sys.argv = [alvo] + sys.argv[1:]
runpy.run_path(alvo, run_name="__main__")
