#!/bin/bash
# Uso: ./roda_matlab.sh "<comando MATLAB>" <nome>     (log em resultados/logs/<nome>.log)
# Roda um comando MATLAB desta pasta em modo batch, com o MRST carregado e um fio de calculo. A saida vai para arquivo e nao
# para um pipe: o MathWorksServiceHost, que o MATLAB deixa em segundo plano, herda a saida padrao e manteria o pipe aberto.
aqui="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$aqui/resultados/logs"
log="$aqui/resultados/logs/$2.log"
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/../env.sh"
"$MATLAB" -singleCompThread -batch "cd('$aqui'); run('$MRST_ROOT/startup.m'); $1" > "$log" 2>&1 < /dev/null
echo "fim $2: $?"
