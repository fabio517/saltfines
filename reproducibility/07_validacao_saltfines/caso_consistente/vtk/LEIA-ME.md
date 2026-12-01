# Séries VTK das rodadas do caso consistente

Gerado por [`converte_vtk.py`](../converte_vtk.py) a partir de `resultados/<id>.npz` e `resultados/<id>.json` (rodadas de `roda_tc.py` e, nas `CP-*`, de `roda_controle.py`). As rodadas não gravam VTK; esta pasta tem a conversão.

- `<id>_campos.pvd`: série temporal para abrir no ParaView. O `timestep` é o tempo adimensional t, como em `saltfines run`.
- `<id>_campos_pvi.pvd`: os mesmos VTU, com o `timestep` igual ao PVI_100 (arredondado a 1e-9). Serve para comparar rodadas no mesmo volume injetado quando a vazão varia (abaixo). Por ora só as `CP-*` têm esta série; reconverter uma rodada antiga a acrescenta.
- `<id>_campos/<id>_campos_<k>.vtu`: um arquivo por instante. k = 0 é o estado inicial; k ≥ 1 são as amostras da rodada (a cada 0,25 PVI; no `BC-hist_N1000` e no `TC-B_V12L_N400`, a cada 0,02 PVI até 0,5 e depois a cada 0,1; nas `CP-*`, a cada 0,005 PVI até 0,5, a cada 0,05 até 2 e a cada 0,1 até 10).

## Formato

O formato é o mesmo do `Recorder` do pacote (`saltfines/outputs.py`):

- DG0 em malha 1D, com duas pontas por célula (pontos descontínuos), células `VTK_LINE` e `PointData` com o valor da célula nas duas pontas.
- Os 11 campos do pacote vêm primeiro, com os mesmos nomes: `Saturacao_gas`, `Saturacao_liquido`, `Salinidade_omega`, `Sal_suspenso`, `Sal_retido`, `Finos_suspensos`, `Finos_retidos`, `Finos_aderidos`, `Mineral_dissolvido`, `Porosidade`, `k_sobre_k0`.
- Seguem os outros 27 perfis do `.npz`, com o nome interno: `C`, `Y`, `D`, `s_hat`, `lam_t`, `z`, `chi`, `w_g`, `f`, `psi_*`, `krg`, `krw` e as taxas `r_*`.
- `FieldData` de cada arquivo: `TimeValue` (t), `PVI` (do próprio domínio) e `PVI_100` (do domínio de L = 100, a convenção das amostras). Nas rodadas truncadas `TC-A_L12_*`, os dois PVI diferem. Nas `CP-*`, também `u_ratio` e `p_ratio`: a vazão u/u0 e a sobrepressão no poço relativa, (u/u0) RD_ap.

## Injeção limitada por pressão (`CP-*`)

O caso base TC-B (1000 células, até 10 PVI) com vazão imposta e sob dois tetos de sobrepressão no poço; são as rodadas da Figura 3.6 da dissertação (Seção 3.3):

| rodada | operação |
|---|---|
| `CP-vazao` | vazão imposta (a referência, com a mesma amostragem das outras duas) |
| `CP-teto1.5` | `use_pressure_control`, teto Π = 1,5 vezes a sobrepressão inicial |
| `CP-teto1.3` | idem, Π = 1,3 |

Sob o teto, a vazão cai quando o skin aparente sobe, e o PVI passa a ser a integral de u: deixa de valer t = 30 PVI. Por isso, nestas rodadas, `PVI` e `PVI_100` vêm das amostras, não de t. Para comparar as três no ParaView no mesmo volume injetado, abra as séries `_pvi.pvd`: as rodadas amostram nos mesmos PVI, e os quadros se correspondem. As séries `_campos.pvd` (por t) comparam no mesmo tempo decorrido, quando a rodada sob teto injetou menos.

Os perfis gravados não alteram a rodada: refeitas com eles, as amostras do `.json` saíram idênticas às da Figura 3.6.

## Conferência

- **Releitura.** Cada VTU foi relido e comparado com o `.npz`: geometria e todos os campos, diferença 0.
- **Comparação com o pacote.** Para o `VT-dt0.02`, a mesma rodada feita com `saltfines.cli.run_case` (o caminho de `saltfines run`) dá os 11 campos do pacote idênticos (diferença 0) em t = 0, 7,5 e 15.

## Refazer

Se uma rodada for refeita, converta-a de novo:

```bash
OMP_NUM_THREADS=1 /home/labmec/Documentos/venv-firedrake/bin/python converte_vtk.py <id>
```

Sem argumentos, o script converte todas as rodadas completas. As `CP-*` saem de `roda_controle.py <id>` (cerca de 13 min cada, um processo por rodada), que grava o `.npz` com os perfis e o `.json`.
