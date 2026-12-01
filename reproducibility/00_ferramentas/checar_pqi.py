"""Checa convencoes de arquivos .pqi para o PHREEQCi 3.9 e converte para CRLF.

Uso:
    python checar_pqi.py arquivo1.pqi [arquivo2.pqi ...] [--corrigir]

Checagens (ERRO impede o uso; AVISO merece revisao):
- ERRO  caractere nao-ASCII (o PHREEQCi mostra acentos quebrados)
- ERRO  primeira linha util nao e DATABASE com caminho absoluto existente
- ERRO  ';' dentro de linha Basic numerada (';' separa linhas no PHREEQC)
- ERRO  ';' dentro de texto entre aspas (-chart_title, -axis_titles): o PHREEQC corta a linha ali
- AVISO ';' em qualquer outra linha fora de comentario '#'
- AVISO SOLUTION sem 'units' (padrao do PHREEQC = mmol/kgw)
- AVISO TRANSPORT sem -diffusion_coefficient (padrao = 0.3e-9 m2/s)
- AVISO USER_GRAPH com numero de -headings diferente do numero de PLOT_XY
- AVISO 'THEN PLOT_XY' (nao testavel fora do PHREEQCi; prefira IF ... THEN GOTO)
- AVISO SELECTED_OUTPUT sem -file
- ERRO  SELECTED_OUTPUT numa simulacao anterior ao 1o USER_PUNCH (.xls sem cabecalhos no PHREEQCi 3.9)
- ERRO  USER_GRAPH com IF...GOTO que pula PLOT_XY seguido de outros PLOT_XY (curvas trocadas)
--corrigir: converte as quebras de linha para CRLF (padrao dos arquivos do usuario).
"""
import os
import re
import sys

KEYWORD = re.compile(r'^\s*([A-Z_$]+)\b')


def checar(path, corrigir=False):
    raw = open(path, 'rb').read()
    erros, avisos = [], []
    try:
        raw.decode('ascii')
    except UnicodeDecodeError:
        txt = raw.decode('utf-8', errors='replace')
        for i, ln in enumerate(txt.splitlines(), 1):
            if any(ord(ch) > 127 for ch in ln):
                erros.append(f'linha {i}: caractere nao-ASCII: {ln.strip()[:70]}')
                if len(erros) > 5:
                    break
    txt = raw.decode('utf-8', errors='replace')
    lines = txt.replace('\r\n', '\n').split('\n')

    util = [ln for ln in lines if ln.strip() and not ln.strip().startswith('#')]
    if not util or not util[0].strip().upper().startswith('DATABASE'):
        erros.append('primeira linha util deve ser DATABASE <caminho absoluto>')
    else:
        db = util[0].strip()[len('DATABASE'):].strip()
        if not os.path.isabs(db) or not os.path.exists(db):
            erros.append(f'DATABASE com caminho inexistente ou relativo: {db}')

    blocks = []  # (keyword, start_line_index, lines)
    cur = None
    for i, ln in enumerate(lines):
        s = ln.split('#')[0].rstrip()
        m = KEYWORD.match(s)
        if m and not s.strip().startswith('-') and m.group(1).upper() == m.group(1) and len(m.group(1)) > 2:
            cur = [m.group(1).upper(), i, []]
            blocks.append(cur)
        elif cur is not None:
            cur[2].append((i, s))
        if ';' in s:
            # o PHREEQC corta a linha no ';' (fora de comentario '#'), MESMO entre aspas: um ';' em
            # -chart_title/-axis_titles vira linha Basic -> "ERROR: missing \" or ' in BASIC line"
            # (visto nos .pqo do PHREEQCi 3.9 de F1 e F5b)
            if re.match(r'^\s*\d+\s', s):
                erros.append(f'linha {i + 1}: ";" em linha Basic: {s.strip()[:70]}')
            elif '"' in s or "'" in s:
                erros.append(f'linha {i + 1}: ";" dentro de texto entre aspas (o PHREEQC corta a linha ali): '
                             f'{s.strip()[:70]}')
            else:
                avisos.append(f'linha {i + 1}: ";" fora de comentario separa linhas no PHREEQC: {s.strip()[:70]}')

    # simulacao (contada por END) de cada bloco
    sim_de = {}
    sim = 0
    for kw, i0, _ in blocks:
        sim_de[i0] = sim
        if kw == 'END':
            sim += 1
    so = [sim_de[i0] for kw, i0, _ in blocks if kw in ('SELECTED_OUTPUT', 'SELECTED_OUT')]
    up = [sim_de[i0] for kw, i0, _ in blocks if kw == 'USER_PUNCH']
    if so and up and min(up) > min(so):
        erros.append(f'SELECTED_OUTPUT na simulacao {min(so) + 1} mas o 1o USER_PUNCH so na {min(up) + 1}: '
                     'o .xls sai sem cabecalhos (verificado no PHREEQCi 3.9); defina os dois na mesma simulacao')

    for kw, i0, body in blocks:
        text = '\n'.join(s for _, s in body)
        if kw == 'SOLUTION' and not re.search(r'^\s*-?units\b', text, re.M | re.I):
            avisos.append(f'linha {i0 + 1}: SOLUTION sem units (padrao mmol/kgw)')
        if kw == 'TRANSPORT' and not re.search(r'-diffusion_coefficient|-diffc', text, re.I):
            avisos.append(f'linha {i0 + 1}: TRANSPORT sem -diffusion_coefficient (padrao 0.3e-9)')
        if kw in ('SELECTED_OUTPUT', 'SELECTED_OUT') and not re.search(r'^\s*-?file\b', text, re.M | re.I):
            avisos.append(f'linha {i0 + 1}: SELECTED_OUTPUT sem -file')
        if kw == 'USER_GRAPH':
            heads = []
            for _, s in body:
                if re.match(r'^\s*-?head', s, re.I):
                    heads += s.split()[1:]
            nplot = len(re.findall(r'\bPLOT_XY\b', text, re.I))
            if nplot and heads and len(heads) != nplot:
                avisos.append(f'linha {i0 + 1}: USER_GRAPH com {len(heads)} headings e {nplot} PLOT_XY')
            if re.search(r'THEN\s+PLOT_XY', text, re.I):
                avisos.append(f'linha {i0 + 1}: "THEN PLOT_XY" (prefira IF ... THEN GOTO)')
            # o PHREEQCi atribui pontos a curvas pela ORDEM DE EXECUCAO dos PLOT_XY em cada chamada:
            # pular um PLOT_XY que tem outros depois desloca os pontos para a curva errada
            prog = []
            for _, s in body:
                m = re.match(r'^\s*(\d+)\s+(.*)$', s)
                if m:
                    prog.append((int(m.group(1)), m.group(2)))
            plots = [n for n, st in prog if re.search(r'\bPLOT_XY\b', st, re.I)]
            for n, st in prog:
                for alvo in re.findall(r'GOTO\s+(\d+)', st, re.I):
                    alvo = int(alvo)
                    pulados = [p for p in plots if n < p < alvo]
                    depois = [p for p in plots if p >= alvo]
                    if pulados and depois:
                        erros.append(f'USER_GRAPH (linha {i0 + 1}): Basic {n} pula PLOT_XY {pulados} e ha PLOT_XY '
                                     f'depois {depois} -> pontos caem na curva errada; execute todos os PLOT_XY '
                                     '(use y$ = "" para omitir um ponto) ou pule so os ultimos')

    if corrigir:
        novo = '\r\n'.join(lines).rstrip('\r\n') + '\r\n'
        if novo.encode('utf-8') != raw:
            open(path, 'wb').write(novo.encode('utf-8'))
    crlf = b'\r\n' in open(path, 'rb').read()
    return erros, avisos, crlf


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    corrigir = '--corrigir' in sys.argv
    total = 0
    for p in args:
        e, a, crlf = checar(p, corrigir)
        total += len(e)
        status = 'OK' if not e else 'ERRO'
        print(f'[{status}] {p}  (CRLF: {"sim" if crlf else "nao"})')
        for x in e:
            print('   ERRO :', x)
        for x in a:
            print('   AVISO:', x)
    sys.exit(1 if total else 0)
