# -*- coding: utf-8 -*-
"""Lancador de roda_saltfines.py com linha de comando propria (um pkill por nome de script de outro teste
nao encerra as rodadas do V12). Uso: python lanca_v12.py <tag> [<tag> ...] | lista"""
import os
import runpy
import sys

d = os.path.dirname(os.path.abspath(__file__))
alvo = os.path.join(d, "roda_" + "saltfines.py")
sys.argv = [alvo] + sys.argv[1:]
runpy.run_path(alvo, run_name="__main__")
