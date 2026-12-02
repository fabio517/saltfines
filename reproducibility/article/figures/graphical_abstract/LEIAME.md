# Graphical abstract do artigo IJGGC

Imagem de 13 × 5 cm pedida pela Elsevier, com um render do Blender feito pelo mesmo pacote da
Figura 2.1 da dissertação (`thesis/visuals/co2viz`). Feita em 2026-11-16.

| Entrega | Arquivo | Conteúdo |
|---|---|---|
| PDF | `../graphical-abstract.pdf` | 130 × 50 mm, texto vetorial (Times New Roman embutida), renders embutidos a 1200 dpi, 8,8 MB |
| PNG | `../graphical-abstract.png` | 3070 × 1181 px (600 dpi) |
| TIFF | `../graphical-abstract.tif` | 3070 × 1181 px (600 dpi, LZW) |
| LaTeX | `ga_snippet.tex` | página "Graphical abstract + Highlights" antes do bloco de título |

## O que a imagem mostra

Leitura da esquerda para a direita, uma mensagem: o CO2 seco deixa sal e finos nos poros perto do
poço; um único modelo diz onde eles ficam e, comparado com o PHREEQC e com o dano restringido por ensaios, dá o
skin junto ao poço.

1. **O sistema.** Bloco cortado pelo eixo do poço injetor: região de dry-out, região bifásica e
   salmoura.
2. **O problema, na escala de poro.** Lupa na região de dry-out: halita nos contatos entre grãos
   e finos retidos nas gargantas.
3. **A resposta do artigo.** "One model for salt and fines, nine conservation laws"; um
   mini-gráfico de onde os sólidos ficam retidos em relação à frente de evaporação; "benchmarked
   against PHREEQC"; "damage constrained by core floods"; e a saída, "near-well skin".

## Como regerar

```bash
cd /home/labmec/Documentos/artigo_ijggc/figures/graphical_abstract
PY=/home/labmec/Documentos/thesis/visuals/.venv/bin/python   # bpy 5.2.2 + Matplotlib + Pillow
$PY -B render_bloco.py final     # 2 min 35 s na RTX 3060 (OptiX); grava renders/bloco_ga_final.png e .json
$PY -B extrai_perfil.py          # opcional: refaz data/perfil_caso_base.csv a partir de TC-B.npz
$PY -B compoe_ga.py final        # segundos; grava ../graphical-abstract.{pdf,png,tif}
```

- Só mudou texto ou layout? Rode apenas o `compoe_ga.py`. Todo o texto está no dicionário `T` e
  as dimensões no bloco "parâmetros", no início do arquivo.
- `render_bloco.py draft` (8 s) e `compoe_ga.py draft` servem para testar enquadramento; as
  saídas de rascunho vão para `previews/`, não para `../`.
- O `-B` e o `sys.dont_write_bytecode` evitam gravar `__pycache__` dentro de `thesis/`.
- **Número da calibração:** `NUMERO_FINAL` em `compoe_ga.py` é `None`. Com uma string, por
  exemplo `"about -4"`, a última linha vira "near-well skin: about -4". Confira depois se a
  linha ainda cabe (o script acusa texto fora da página).

## Renders usados

| Render | Caminho | Data | Qualidade |
|---|---|---|---|
| Bloco (novo) | `renders/bloco_ga_final.png` (+ `.json` com as âncoras, `.log`) | 2026-11-16 | `final` do co2viz: 512 amostras/pixel, 2640 × 2400 px, Cycles OptiX, OpenImageDenoise, PNG de 16 bits com alfa |
| Lupa (reaproveitado da tese) | `/home/labmec/Documentos/thesis/visuals/build/pore_final.png` (+ `.json`) | 2026-10-20 11:28 | `final`: 512 amostras/pixel, 2200 × 2200 px; 343 grãos, 36 149 cristais de halita, 647 finos |

O bloco precisou de um render novo. No render da tese (`main_final.png`, 3400 × 2700) o bloco
inteiro cabe no quadro e, em 5 cm de altura, o aquífero ficaria com 4 mm e a região de dry-out
com 2 mm. O `render_bloco.py` importa o `co2viz`, copia `config.RESERVOIR` e muda em memória:

- câmera: mesma direção (azimute −44°, elevação 19°, distância 10,6), lente de 58 para 140 mm e
  alvo em (0,06; 0,06; −0,64), para fechar o quadro no poço e no corte;
- sobrecarga, capa, base: espessuras reduzidas (0,05 + 0,11 + 0,09 + 0,10 + 0,07; capa 0,20;
  0,14 + 0,08), para o aquífero (0,62, inalterado) ocupar um terço da altura;
- lupa: ponto ampliado em ζ = 0,56 e 52 % do raio de dry-out, na face direita;
- pluma, materiais, luzes, sementes: os da tese, sem mudança.

O script também projeta âncoras extras (pontos das regiões e das frentes nas duas faces), usadas
pelos rótulos. Nada foi escrito em `thesis/` (conferido: `git status` da tese igual ao de antes e
nenhum arquivo novo em `thesis/visuals`).

Nada é gerado por IA, como no co2viz: geometria procedural com sementes fixas, path tracing
determinístico, texto vetorial do Matplotlib, nenhuma imagem externa.

## Mini-gráfico

`data/perfil_caso_base.csv` traz σ_s e σ_f do caso base (TC-B, PVI = 10, x ≤ 8), extraídos de
`hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/caso_consistente/resultados/TC-B.npz`.
São os dados do painel (b) da Fig. 5 do artigo. O `extrai_perfil.py` confere por asserção os
números da Seç. 4: x_D = 3,22, patamar de sal 0,0112, pico de finos 0,035. O gráfico não tem
escala nem números: mostra só a forma (sal em patamar atrás da frente, finos com pico na frente).
Essas posições não dependem de β_s e β_f, então a calibração não muda o desenho. Mudam se o
caso base for rodado de novo com outros χ, σ_ai ou λ_f: nesse caso, rode o `extrai_perfil.py`.

## Decisões de design

- **Três blocos, sem rótulos de painel e sem título dentro da imagem.** Começo (o gás entra no
  poço, no alto à esquerda) e fim (a seta "near-well skin", embaixo à direita).
- **41 palavras ao todo.** Sem siglas além de PHREEQC e CO2, que estão no título do artigo. Sem
  símbolos (x_D, σ_s, σ_f saíram).
- **Vocabulário do brief.** "two-phase region" e "halite at grain contacts" no lugar dos rótulos
  da figura da tese; "dry-out region", "evaporation front".
- **Tipografia.** Times New Roman, como as figuras do artigo. Corpo de 8,0 pt; 8,5 pt em negrito
  nas duas linhas que abrem e fecham a coluna da direita.
- **Cores.**
  - Regiões: as da tese e da Fig. 1 do artigo (`saltlight`, `banklight`, `brinelight`; rótulos em
    `saltdark`, `bankdark`).
  - Mini-gráfico: sal em preto e finos em verde `#1baf7a`, como σ_s e σ_f na Fig. 5 do artigo; o
    fundo da região seca usa o mesmo bege da região de dry-out do bloco.
  - Daltonismo: nenhuma informação depende só da cor. Toda curva e toda região têm rótulo direto,
    e preto e verde diferem em luminância.
- **Rótulos da lupa.** As chamadas terminam nas âncoras 3D do render da tese (`ring`: anel de
  halita num contato entre grãos; `fines`: finos numa garganta), não em pontos escolhidos a olho.
- **Sem "Not to scale" na imagem**, para poupar texto. O bloco e a lupa estão fora de escala, como
  na tese. Se a revista pedir legenda para o GA, diga isso nela.
- **"benchmarked" e "constrained".** A comparação com o PHREEQC é um *benchmark* de termodinâmica e
  mecanismos, como no título do artigo. Os ensaios só restringem o dano (β_s compatível com zero,
  β_f de um ponto), por isso "damage constrained by core floods" e não "calibrated". A imagem não
  diz "validated" nem "verified".
- **Marcadores neutros.** As duas linhas levam um ponto na cor do texto. As marcas de conferido
  da primeira versão saíram, porque sugeriam validação.
- **Fecho neutro, "near-well skin"** (ajuste de 2026-11-16). A versão anterior dizia
  "injectivity loss". Com coeficientes compatíveis com os ensaios, o sal soma pouco skin e o skin
  aparente do caso base fica negativo, então a imagem não afirma perda. A variante "near-well
  skin, two ways" não entrou: "benchmarked against PHREEQC" já ocupa a largura toda da coluna
  (a lupa passou de 17,0 para 16,5 mm de raio para a linha caber), e o fecho curto lê melhor.

## Conferência das boas práticas

| Item | Exigido | Obtido |
|---|---|---|
| Proporção e tamanho | 13 × 5 cm | PDF de 130,0 × 50,0 mm (368,5 × 141,7 pt) |
| Pixels | mínimo 1328 × 531; pedido ≥ 2656 × 1062 | 3070 × 1181 (600 dpi) |
| Formato | TIFF, EPS ou PDF | PDF e TIFF (e PNG) |
| Menor corpo de fonte | ≥ 8 pt no tamanho final | 8,0 pt, medido pelo script em todos os textos (`conferencia.json`). O subscrito de CO2 é menor, como em qualquer composição |
| Texto vetorial | sim | fontes TrueType embutidas (`pdffonts`: TimesNewRomanPSMT e Bold) |
| Resolução dos renders no PDF | alta | 1200 dpi (`pdfimages -list`: 2362 × 2145 e 1653 × 1653 px) |
| Palavras proibidas | bank, bridge, semismooth, phantom, column, Hawkins ausentes | asserção no script, sobre todo o texto da imagem; também barra "graphical abstract" |
| Texto dentro da página | sim | asserção no script (caixa de cada texto) |
| Leitura em tela | 5 × 13 cm a 96 dpi | conferido em `previews/ga_13cm_96dpi.png` (491 px) e `previews/ga_1328px.png`: todos os rótulos se leem |
| Arquivo separado | sim | o GA não entra no `main.tex`; o `ga_snippet.tex` é só para a versão de leitura |

## O trecho LaTeX

`ga_snippet.tex` vai logo depois de `\begin{document}`, antes do `\twocolumn[{...}]`. Ele abre uma
página em coluna única com "Graphical abstract" (título, autores, imagem a 13 cm) e "Highlights",
e zera a numeração para o artigo começar na página 1. Testado com uma cópia do `main.tex` no
diretório temporário: compila sem erro e sem *overfull*. Ao usá-lo, apague a seção "Highlights (separate
file at submission)" do fim do artigo. O highlight 5 segue como `\todo`.

## Pendências para o autor

- Decidir se entra um número na última linha (`NUMERO_FINAL`). A imagem não depende dele.
- Se o título do artigo mudar depois da calibração, atualizar o título no `ga_snippet.tex`.
