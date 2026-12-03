#!/bin/bash
# Plota o padrao polar e o R-factor da ultima rodada do ./run_all.sh no terminal.
# O run_all.sh sempre deixa a saida tambem como arquivos/teory.out. Gera
# grafico_polar3.png nesta pasta.
python3 teo.py ./arquivos/teory.out
