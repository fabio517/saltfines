# V05 — Frente de redissolução de halita (B5b/B5c) a 50 °C e 150 atm (N2)

Teste V05 da matriz de validação (`../00_mapas/MATRIZ_VALIDACAO.md`, seção V05; `../00_mapas/matriz_validacao.json`, entrada `V05`). Data da execução: 2026-10-07; revisões após as auditorias r1 (`resultados/auditoria_r1.md`) e r2 (`resultados/auditoria_r2.md`): ver a seção 12; classe do balanço de sal e escada revistas em 2026-10-13 pelas decisões do autor (última entrada da seção 12). Todos os números abaixo estão em arquivos de `resultados/`; as tabelas T1 a T10 e a tabela de veredito são geradas por `compara.py` (`resultados/tabelas_leiame.md`, `resultados/veredito.json`).

## 1. Objetivo

Perguntas da matriz:

1. Uma zona com halita retida, varrida por salmoura do aquífero (ω_in = ω₀) ou por água doce (ω_in = 0), redissolve na velocidade de Rankine-Hugoniot (RH) da própria lei do saltfines?
2. Com o grupo adimensional casado, essa velocidade é a do PHREEQC?
3. Com a carga física de halita convertida do PHREEQC, a diferença restante é exatamente o produto dos fatores estruturais previstos (poro ocupado pela halita, poro liberado e recheado com salmoura saturada, base de volume de Δc)?

O teste cobre o ramo de redissolução `dis_susp`/`dis_ret` e o acoplamento φ = φ₀ + D − Sa − Sf do pacote, em salmoura monofásica.

## 2. Lado PHREEQC

PHREEQC CLI 3.8.6, `pitzer.dat` (md5 `0cb9cd2a566e256ff616982e5f2c2169`), 50 °C, `pressure 150` (atm), TRANSPORT 1D de advecção pura (`-dispersivities 0`, `-diffusion_coefficient 0`, `flux flux`, shift exato). Cada célula tem 1 kgw de salmoura saturada em halita (m_sat = 6,317914 mol/kgw, sem CO₂) e `Halite 0 n`. Influente: NaCl 2,5568 mol/kgw (B5b, salmoura) ou 0,001 mol/kgw (B5c, água doce). Saída de todas as células a cada shift (`-punch_frequency 1`).

Os `.pqi` estão em `pqi/` (ASCII, aprovados por `00_ferramentas/checar_pqi.py` dentro de `gera_pqi.py`; manifesto em `pqi/manifesto_pqi.json`):

| Arquivo | Conteúdo |
|---|---|
| `v05_B5b_50C.pqi`, `v05_B5c_50C.pqi` | arquivos canônicos da matriz (n = 1,6029 mol/kgw, N = 80) |
| `v05_<B5b/B5c>_50C_<tag>_N<N>.pqi` | família paramétrica, N = 20, 40, 80 (matriz) e 160 (extensão); tags: `nS1fis` (n = 1,602862, teto D1 de S1), `nS0fis` (n = 3,323976, teto de S0), `n4p0` (n = 4,0, ponte com a bateria), `nm<S1/S0>L<S1/S0>` (n casado: G_PQ = G_sf para o conjunto e a carga indicados) |
| `v05_<B5b/B5c>_50C_<nS1fis/n4p0>_co2_N40.pqi` | sensibilidade com `CO2(g) 2.176091` (log₁₀ 150) na água de poro e no influente, 1 mol de CO₂(g) residual por célula |
| `B5b_frente_halita_salmoura_bateria60C.pqi`, `B5c_frente_halita_agua_doce_bateria60C.pqi` | cópias dos `.pqi` da bateria (`02_secagem_e_sal/`); só a linha `DATABASE` mudou (60 °C, 148,04 atm, 20 células, n = 4,0, influente 2,0 e 0,01 mol/kgw com CO₂) |

Adaptações em relação aos arquivos da bateria (B5b/B5c): 50 °C/150 atm, sem CO₂ (variante com CO₂ só como sensibilidade), influente 2,5568 e 0,001 mol/kgw (a bateria usa 2,0 e 0,01), N células de 1/N m, saída a cada shift. As soluções de preparo usam os números 1000/1001 (a numeração 100/101 da bateria colide com o número das células quando N > 100).

Extração (`roda_phreeqc.py`): posição de massa da frente x_f(s) = Σᵢ (n − halitaᵢ(s))/n, em células, com n igual ao valor escrito no `.pqi` (8 casas); razão analítica (v_f/v)_PQ = Δm/(n + Δm) com Δm = m_sat − m_in, m_sat lida da célula no shift 0; desvio de posição x_f(s) − s·Δm/(n + Δm) e inclinação medida (ajuste linear entre 0,2 N e 0,8 N). A escada de x_f(s) tem pontos exatamente em 0,2 N e 0,8 N, e a inclinação depende de incluí-los ou não; o ajuste inclui esses pontos (tolerância 10⁻⁶ célula) e a variante sem eles é registrada ao lado (T5).

## 3. Lado saltfines

Salmoura monofásica, domínio L = 10, N = 100/200/400/800 células, passo fixo dt = Cr·φ₀·dx/u com Cr = 1 (dt = 0,03; 0,015; 0,0075; 0,00375). `n_cuts = 0` em todas as 70 rodadas. Rodadas feitas por `roda_saltfines.py` (pacote `saltfines` revisão `28ee03a`, somente leitura; o repositório tem alterações locais de terceiros que este teste não tocou).

**Params alterados** (relativos a `Params()`): `domain_length = 10` (40 nas rodadas de diagnóstico de L; 2,5 nas rodadas de τ pequeno), `mesh_cells = N`, `c_inlet = 0`, `sigma_ai = 0`, `alpha_diss = 0`, `c_e = 0`, `tau_salt ∈ {0,2; 0,05; 0,0125}`, `dt_init = dt_max = dt` (`fixed_dt_params`), e `c_s`, `omega_0`, `c_g` do conjunto S1 ou S0 de `V01_ancoras/resultados/conjuntos.json` (S1: c_s = 0,148661, ω₀ = 0,065134; S0: c_s = 0,26, ω₀ = 0,13).

**Patches de tempo de execução** (`harness_saltfines.py`; nenhum arquivo do pacote foi editado):
- P1 `build_model(p, inlet={'Y': ω_in})`: fluxo de entrada de Y igual a ω_in (ω₀ do conjunto na salmoura; 0 na água doce);
- P2 `set_state(m, Sa=Sa0, Y=c_s)`: carga de sal retido uniforme e salmoura saturada (S_l = 1, φ = φ₀ − Sa0).

Balanço de sal com influxo por `balances_with_inflow(m, Probe)`. Efluente por `Probe` (`efluente_Y_acum` em `sf_<id>.json`: 0,54839 contra c_s·t = 0,54856 na rodada S1/B5b/N = 800, o resto é a chegada da frente ao fim da rodada).

Cargas de sal (Sa0):
- físico: Sa0 = φ₀·s_wr·ω₀ do conjunto: 0,010903 (teto de célula fechada de S1, "LS1") e 0,021762 (teto de S0, "LS0"); aplicado aos dois conjuntos de constantes;
- casado: Sa0 = G·φ₀·Δc/(1 − c_s), G = n/Δm do PHREEQC, para n = 1,6029; 3,324; 4,0 (tags `n1p6029`, `n3p324`, `n4p0`).

Cada rodada termina em t = (0,8 L + 2 v_f,RH τ)/v_f,RH. Em cada passo registra-se x_f, máximos e mínimos de Y, A, Sa, φ e o efluente; perfis completos nos passos em que x_f cruza 0,3, 0,5 e 0,7 L.

Conjunto de rodadas (70): 32 da matriz, 6 de diagnóstico do transitório (seção 6.1), 17 acrescentadas na revisão r1 e 15 na r2. As 32 da matriz: refino de malha (S1, carga LS1, N = 100 a 800, τ = 0,2, duas entradas); refino de τ (N = 800, τ = 0,05 e 0,0125); dt/2 (N = 400); carga física nos dois conjuntos (800 células); modo casado (12 rodadas). Acrescentadas na r1: (a) S1/LS1 com τ = 0,0125 em L = 2,5 e N = 400, 800, 1600, 3200 nas duas entradas (8 rodadas); por invariância de escala (x, t, τ → x/4, t/4, τ/4) o caso τ = 0,0125, L = 2,5, N é a cópia reduzida de τ = 0,05, L = 10, N, o que foi conferido numericamente (offset e largura em razão exata de 4), e serve para refinar dx com τ pequeno; (b) refino de malha (N = 100, 200, 400) e de τ (0,05 e 0,0125, onde faltavam) com as constantes S0 na carga LS1 (9 rodadas). Acrescentadas na r2 (auditoria r2): (c) refino de malha além de N = 800 em L = 10, τ = 0,2, carga LS1: N = 1600 e 3200 para S1 e S0, nas duas entradas (8 rodadas), e N = 6400 para S1/água doce (1 rodada); (d) diagnóstico em L = 40, N = 1600 (dx = 0,025) para os quatro casos físicos que ainda não o tinham (S1/salmoura/LS1, S1/salmoura/LS0, S1/água doce/LS0, S0/salmoura/LS0) e para os dois casos do modo casado com n = 1,6029 em água doce (S1 e S0), que falhavam na janela da matriz (6 rodadas). Com isso os 8 casos físicos e os 2 casos de n do PHREEQC que falham na janela spec em `rel_P` têm diagnóstico em L = 40 (11 rodadas L = 40 no total, contando S0/salmoura/n = 4,0).

## 4. Mapeamento

Notação: v = u/φ₀ (velocidade intersticial atrás da frente, base de volume poroso inicial); Δc = c_s − ω_in; Δm = m_sat − m_in; V_hal = 26,99436 cm³/mol e v_sat = 1147,225 cm³/kgw (`V01_ancoras/resultados/mapa_unidades.json`).

- Frente de massa do saltfines: x_f = L − ∫Sa dx / Sa0.
- RH do saltfines (sal total φ(Y + A) + Sa, fluxo u·Y, estado atrás da frente φ₀, ω_in, Sa = 0; à frente φ₀ − Sa0, c_s, Sa0):  
  (v_f/v)_sf = Δc / [Δc + (Sa0/φ₀)(1 − c_s)] = 1/(1 + G_sf), com G_sf = (Sa0/φ₀)(1 − c_s)/Δc.
- PHREEQC (1 kgw fixo por célula, sem variação de volume): (v_f/v)_PQ = Δm/(n + Δm) = 1/(1 + G_PQ), com G_PQ = n/Δm.
- Carga física: n = Sa0·v_sat/[(φ₀ − Sa0)·V_hal] (halita por kgw de salmoura residente): 1,602862 (S1) e 3,323976 (S0).
- Modo físico: G_sf/G_PQ = (1 − Sa0/φ₀)·(1 − c_s)·[Δm·V_hal/(v_sat·Δc)], produto de três fatores (poro ocupado, poro liberado, base de volume de Δc).
- n casado: n_m = G_sf·Δm.

Métricas (`compara.py`):
- `vf_code` = v_med/v_RH − 1, com v_med o ajuste linear de x_f(t). Duas janelas: **spec** (0,2 L ≤ x_f ≤ 0,8 L, a da matriz, que governa todos os critérios) e **dev** (0,6 L ≤ x_f ≤ 0,8 L, onda desenvolvida; diagnóstico exploratório, ver seção 8, item 2). Desde a r2, `rel_P`, `delta_estr`, `S0_vs_S1` e `desvio_fisico` também são julgados na janela spec; as versões na janela dev têm o sufixo `_dev` no veredito e são diagnóstico;
- `rel_P` = (v_f/v)_sf/(v_f/v)_PQ − 1 no modo casado, com (v_f/v)_PQ analítico (a inclinação medida do PHREEQC em N = 160 difere do analítico em no máximo 2,6·10⁻⁴);
- `delta_estr` = [G_sf,med/G_PQ]/[produto dos três fatores] − 1, com G_sf,med = 1/(v_f/v)_med − 1;
- offset = x(Sa = Sa0/2) − x_f(massa) e largura 10–90 % de Sa, ambos no perfil em x_f = 0,7 L; Da_dis = dx/(v·τ) (e Da = dx/(v_f·τ), registrado em `Da_dis_vf`);
- referência da forma da frente: onda progressiva do modelo contínuo (`onda_progressiva.py`), em vez de α_num + v·τ (seção 6.1). Com ξ = x − v_f t, o sal total φ(Y + A) + Sa e o fluxo u·Y se integram uma vez, o que dá Y(Sa) e o déficit δ = c_s − Y = v_f(1 − c_s)(Sa0 − Sa)/(u − v_f φ), com φ = φ₀ − Sa; a taxa é r = min(φδ, Sa)/τ (`dis_ret` com A = 0) e dξ/dSa = v_f τ/min(φδ, Sa). A cauda é limitada por Sa (Sa ∝ exp(ξ/(v_f τ)), comprimento v_f τ) e a cabeça pelo déficit (comprimento λ = τ(u − v_f φ_f)/[φ_f(1 − c_s)], φ_f = φ₀ − Sa0). Largura e offset da onda são proporcionais a τ;
- `salt_err_in`: de `balances_with_inflow`.

## 5. Como reproduzir

```
export OMP_NUM_THREADS=1
cd /home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines/V05_redissolucao
PY=/home/labmec/Documentos/venv-firedrake/bin/python
$PY gera_pqi.py                  # 64 .pqi em pqi/, conferidos por checar_pqi.py
$PY roda_phreeqc.py              # ~5 s; resultados/phreeqc_*.json/.csv
$PY roda_saltfines.py --nworkers 2 --worker 0 &      # 70 rodadas; 0,1 a 15 min cada (N = 3200: 5 a 7 min; N = 6400: 15 min)
$PY roda_saltfines.py --nworkers 2 --worker 1         # (retoma: pula rodadas ja gravadas; --force refaz)
$PY compara.py                   # metricas, veredito.json, tabelas_leiame.md, figuras/
```

`casos.py` define os conjuntos, as cargas e os valores de n usados pelos quatro scripts. Tempo total medido com a máquina compartilhada (carga 3 a 23 em 24 CPUs): cerca de 75 min para as 38 rodadas originais com 2 processos, cerca de 25 min para as 17 da revisão r1 e cerca de 40 min para as 15 da r2 (`--grupo refino_N_r2` e `--grupo diag_L40_r2`). O módulo `onda_progressiva.py` (só numpy) calcula a referência analítica de forma.

## 6. Resultados

**T1. Refino (conjunto S1, carga Sa0 = 0,010903).** v_f/v_RH: salmoura 0,72969, agua doce 0,82772. `vf_code` em %.

| Influente | N | tau | Cr | Da_dis | vf_code 0,2-0,8L | vf_code 0,6-0,8L | largura 10-90 % | offset | salt_err_in |
|---|---|---|---|---|---|---|---|---|---|
| B5b | 100 | 0.2 | 1 | 0.150 | +1.687 | +0.2096 | 1.4858 | 0.05845 | -9.94e-12 |
| B5b | 200 | 0.2 | 1 | 0.075 | +1.196 | +0.0717 | 1.3626 | 0.07881 | -1.54e-12 |
| B5b | 400 | 0.2 | 1 | 0.037 | +0.948 | +0.0173 | 1.2905 | 0.09052 | 8.62e-13 |
| B5b | 400 | 0.2 | 0.5 | 0.037 | +0.852 | +0.0084 | 1.2725 | 0.09138 | 1.58e-12 |
| B5b | 800 | 0.2 | 1 | 0.019 | +0.775 | +0.0060 | 1.2506 | 0.09750 | 2.79e-12 |
| B5b | 1600 | 0.2 | 1 | 0.009 | +0.686 | +0.0045 | 1.2292 | 0.10138 | 6.81e-12 |
| B5b | 3200 | 0.2 | 1 | 0.005 | +0.637 | +0.0041 | 1.2180 | 0.10344 | 2.81e-12 |
| B5b | 800 | 0.05 | 1 | 0.075 | +0.001 | -0.0000 | 0.3406 | 0.01947 | -1.13e-12 |
| B5b | 800 | 0.0125 | 1 | 0.300 | +0.000 | +0.0001 | 0.1068 | 0.00188 | -4.42e-13 |
| B5c | 100 | 0.2 | 1 | 0.150 | +4.036 | +1.4135 | 1.5624 | 0.11071 | -1.49e-11 |
| B5c | 200 | 0.2 | 1 | 0.075 | +3.117 | +0.9286 | 1.4304 | 0.12634 | -2.58e-12 |
| B5c | 400 | 0.2 | 1 | 0.037 | +2.881 | +0.6880 | 1.3536 | 0.13678 | 5.51e-13 |
| B5c | 400 | 0.2 | 0.5 | 0.037 | +2.841 | +0.5679 | 1.3315 | 0.13779 | 3.08e-12 |
| B5c | 800 | 0.2 | 1 | 0.019 | +2.861 | +0.4278 | 1.3101 | 0.14286 | 3.08e-12 |
| B5c | 1600 | 0.2 | 1 | 0.009 | +2.765 | +0.2042 | 1.2856 | 0.14590 | 7.89e-12 |
| B5c | 3200 | 0.2 | 1 | 0.005 | +2.615 | +0.1111 | 1.2728 | 0.14769 | 8.33e-12 |
| B5c | 6400 | 0.2 | 1 | 0.002 | +2.466 | +0.0804 | 1.2663 | 0.14872 | 2.44e-12 |
| B5c | 800 | 0.05 | 1 | 0.075 | +0.036 | +0.0014 | 0.3561 | 0.03073 | -3.33e-12 |
| B5c | 800 | 0.0125 | 1 | 0.300 | +0.005 | +0.0002 | 0.1118 | 0.00436 | -1.02e-12 |

**T2. Diagnostico do transitorio (dominio L = 40, N = 1600, dx = 0,025, tau = 0,2).** `vf_code` em %.

| Caso | vf_code L=10 (0,2-0,8L) | vf_code L=10 (0,6-0,8L) | vf_code L=40 (0,2-0,8L) | vf_code L=40 (0,6-0,8L) |
|---|---|---|---|---|
| S0 B5b LS0 | +0.699 | -0.016 | +0.0000 | -0.00000 |
| S0 B5b LS1 | +2.970 | +0.469 | +0.0107 | +0.00003 |
| S0 B5b n4p0 | -0.008 | -0.533 | -0.0000 | -0.00001 |
| S0 B5c LS0 | +2.991 | +0.374 | +0.0087 | +0.00004 |
| S0 B5c LS1 | +5.099 | +2.660 | +0.2380 | +0.03462 |
| S0 B5c n1p6029 | +2.032 | +0.106 | +0.0016 | +0.00000 |
| S1 B5b LS0 | +0.129 | -0.054 | +0.0000 | +0.00000 |
| S1 B5b LS1 | +0.775 | +0.006 | +0.0000 | +0.00000 |
| S1 B5c LS0 | +0.572 | -0.006 | +0.0000 | -0.00000 |
| S1 B5c LS1 | +2.861 | +0.428 | +0.0103 | +0.00003 |
| S1 B5c n1p6029 | +1.964 | +0.118 | +0.0020 | +0.00001 |

**T3. Modo casado (i).** v_f/v adimensional; rel_P em %, janela da matriz 0,2-0,8L (criterio), com a janela 0,6-0,8L (diagnostico) entre parenteses e, quando existe, rel_P do diagnostico L = 40 (janela 0,2-0,8L) na ultima coluna.

| Origem | Conjunto | Influente | Carga | Sa0 | n (mol/kgw) | (v_f/v) PHREEQC analitico | (v_f/v) PHREEQC medido N=160 | (v_f/v) saltfines (0,2-0,8L) | rel_P 0,2-0,8L (0,6-0,8L) | rel_P L=40 |
|---|---|---|---|---|---|---|---|---|---|---|
| i_n_PHREEQC | S0 | B5b | n1p6029 | 0.022460 | 1.6029 | 0.70118 | 0.70111 | 0.70580 | +0.66 (-0.021) | - |
| i_n_PHREEQC | S0 | B5b | n3p324 | 0.046577 | 3.3240 | 0.53085 | 0.53084 | 0.53134 | +0.09 (-0.333) | - |
| i_n_PHREEQC | S0 | B5b | n4p0 | 0.056050 | 4.0000 | 0.48461 | 0.48462 | 0.48457 | -0.01 (-0.533) | -0.000 |
| i_n_PHREEQC | S0 | B5c | n1p6029 | 0.026746 | 1.6029 | 0.79761 | 0.79762 | 0.81382 | +2.03 (+0.106) | +0.002 |
| i_n_PHREEQC | S0 | B5c | n3p324 | 0.055465 | 3.3240 | 0.65522 | 0.65516 | 0.65820 | +0.45 (-0.193) | - |
| i_n_PHREEQC | S0 | B5c | n4p0 | 0.066745 | 4.0000 | 0.61229 | 0.61227 | 0.61406 | +0.29 (-0.368) | - |
| i_n_PHREEQC | S1 | B5b | n1p6029 | 0.012544 | 1.6029 | 0.70118 | 0.70111 | 0.70493 | +0.53 (-0.002) | - |
| i_n_PHREEQC | S1 | B5b | n3p324 | 0.026013 | 3.3240 | 0.53085 | 0.53084 | 0.53123 | +0.07 (-0.093) | - |
| i_n_PHREEQC | S1 | B5b | n4p0 | 0.031303 | 4.0000 | 0.48461 | 0.48462 | 0.48473 | +0.02 (-0.156) | - |
| i_n_PHREEQC | S1 | B5c | n1p6029 | 0.013293 | 1.6029 | 0.79761 | 0.79762 | 0.81328 | +1.96 (+0.118) | +0.002 |
| i_n_PHREEQC | S1 | B5c | n3p324 | 0.027566 | 3.3240 | 0.65522 | 0.65516 | 0.65732 | +0.32 (-0.028) | - |
| i_n_PHREEQC | S1 | B5c | n4p0 | 0.033172 | 4.0000 | 0.61229 | 0.61227 | 0.61353 | +0.20 (-0.059) | - |
| i_n_casado | S0 | B5b | LS0 | 0.021762 | 1.5530 | 0.70775 | 0.70782 | 0.71270 | +0.70 (-0.016) | +0.000 |
| i_n_casado | S0 | B5b | LS1 | 0.010903 | 0.7781 | 0.82858 | 0.82837 | 0.85319 | +2.97 (+0.469) | +0.011 |
| i_n_casado | S0 | B5c | LS0 | 0.021762 | 1.3042 | 0.82887 | 0.82866 | 0.85366 | +2.99 (+0.374) | +0.009 |
| i_n_casado | S0 | B5c | LS1 | 0.010903 | 0.6534 | 0.90625 | 0.90602 | 0.95246 | +5.10 (+2.660) | +0.238 |
| i_n_casado | S1 | B5b | LS0 | 0.021762 | 2.7808 | 0.57493 | 0.57491 | 0.57567 | +0.13 (-0.054) | +0.000 |
| i_n_casado | S1 | B5b | LS1 | 0.010903 | 1.3933 | 0.72969 | 0.72960 | 0.73535 | +0.78 (+0.006) | +0.000 |
| i_n_casado | S1 | B5c | LS0 | 0.021762 | 2.6241 | 0.70651 | 0.70647 | 0.71055 | +0.57 (-0.006) | +0.000 |
| i_n_casado | S1 | B5c | LS1 | 0.010903 | 1.3148 | 0.82772 | 0.82757 | 0.85140 | +2.86 (+0.428) | +0.010 |

**T4. Modo fisico (ii).** Fatores: poro ocupado (1 - Sa0/phi0), poro liberado (1 - c_s), base de volume de Dc. delta_estr e desvio fisico na janela da matriz 0,2-0,8L (criterio) e na janela 0,6-0,8L (diagnostico, entre parenteses); a ultima coluna e delta_estr com a velocidade de L = 40 (janela 0,2-0,8L).

| Conjunto | Influente | Carga | n | f_ocupado | f_liberado | f_base | produto | v_f/v PHREEQC | v_f/v sf previsto | v_f/v sf medido 0,2-0,8L (0,6-0,8L) | G_sf/G_PQ medida 0,2-0,8L | delta_estr 0,2-0,8L (0,6-0,8L) | desvio fisico previsto | desvio fisico medido 0,2-0,8L (0,6-0,8L) | delta_estr L=40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | B5b | LS0 | 3.3240 | 0.9275 | 0.7400 | 0.6808 | 0.4672 | 0.53085 | 0.70775 | 0.71270 (0.70764) | 0.4561 | -2.38 % (+0.054 %) | +33.32 % | +34.26 % (+33.30 %) | -0.000 % |
| S0 | B5b | LS1 | 1.6029 | 0.9637 | 0.7400 | 0.6808 | 0.4855 | 0.70118 | 0.82858 | 0.85319 (0.83246) | 0.4038 | -16.83 % (-2.723 %) | +18.17 % | +21.68 % (+18.72 %) | -0.063 % |
| S0 | B5c | LS0 | 3.3240 | 0.9275 | 0.7400 | 0.5717 | 0.3924 | 0.65522 | 0.82887 | 0.85366 (0.83197) | 0.3258 | -16.97 % (-2.180 %) | +26.50 % | +30.29 % (+26.98 %) | -0.051 % |
| S0 | B5c | LS1 | 1.6029 | 0.9637 | 0.7400 | 0.5717 | 0.4077 | 0.79761 | 0.90625 | 0.95246 (0.93036) | 0.1967 | -51.75 % (-27.637 %) | +13.62 % | +19.41 % (+16.64 %) | -2.532 % |
| S1 | B5b | LS0 | 3.3240 | 0.9275 | 0.8513 | 1.0595 | 0.8366 | 0.53085 | 0.57493 | 0.57567 (0.57462) | 0.8340 | -0.30 % (+0.126 %) | +8.30 % | +8.44 % (+8.25 %) | -0.000 % |
| S1 | B5b | LS1 | 1.6029 | 0.9637 | 0.8513 | 1.0595 | 0.8692 | 0.70118 | 0.72969 | 0.73535 (0.72974) | 0.8445 | -2.85 % (-0.022 %) | +4.07 % | +4.87 % (+4.07 %) | -0.000 % |
| S1 | B5c | LS0 | 3.3240 | 0.9275 | 0.8513 | 0.9998 | 0.7895 | 0.65522 | 0.70651 | 0.71055 (0.70646) | 0.7742 | -1.94 % (+0.021 %) | +7.83 % | +8.44 % (+7.82 %) | -0.000 % |
| S1 | B5c | LS1 | 1.6029 | 0.9637 | 0.8513 | 0.9998 | 0.8203 | 0.79761 | 0.82772 | 0.85140 (0.83126) | 0.6879 | -16.14 % (-2.473 %) | +3.77 % | +6.74 % (+4.22 %) | -0.060 % |

**T5. PHREEQC: inclinacao medida e desvio de posicao (casos sem CO2).** A escada tem pontos exatamente em 0,2 N e 0,8 N; a coluna 3 exclui esses pontos do ajuste.

| N | max abs(inclinacao/analitico - 1) (%), com pontos de borda | idem, sem pontos de borda | max desvio de posicao (celulas) |
|---|---|---|---|
| 20 | 1.458 | 3.417 | 0.875 |
| 40 | 0.486 | 0.341 | 0.906 |
| 80 | 0.161 | 0.172 | 0.906 |
| 160 | 0.026 | 0.023 | 0.906 |

**T6. Forma da frente contra a onda progressiva analitica (S1, carga LS1, perfil em x_f = 0,7 L).** Da = dx/(v_f tau). Razoes medido/onda.

| Influente | tau | L | N | Da | largura medida | largura onda | razao | largura/(v_f tau) | largura/(v tau) | offset medido | offset onda | razao |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B5b | 0.2 | 10 | 100 | 0.2056 | 1.48583 | 1.20639 | 1.232 | 3.054 | 2.229 | +0.05845 | +0.10558 | 0.554 |
| B5b | 0.2 | 10 | 200 | 0.1028 | 1.36260 | 1.20639 | 1.129 | 2.801 | 2.044 | +0.07881 | +0.10558 | 0.746 |
| B5b | 0.2 | 10 | 400 | 0.0514 | 1.29054 | 1.20639 | 1.070 | 2.653 | 1.936 | +0.09052 | +0.10558 | 0.857 |
| B5b | 0.2 | 10 | 800 | 0.0257 | 1.25063 | 1.20639 | 1.037 | 2.571 | 1.876 | +0.09750 | +0.10558 | 0.923 |
| B5b | 0.2 | 10 | 1600 | 0.0128 | 1.22921 | 1.20639 | 1.019 | 2.527 | 1.844 | +0.10138 | +0.10558 | 0.960 |
| B5b | 0.2 | 10 | 3200 | 0.0064 | 1.21800 | 1.20639 | 1.010 | 2.504 | 1.827 | +0.10344 | +0.10558 | 0.980 |
| B5b | 0.05 | 10 | 800 | 0.1028 | 0.34062 | 0.30160 | 1.129 | 2.801 | 2.044 | +0.01947 | +0.02640 | 0.738 |
| B5b | 0.0125 | 2.5 | 400 | 0.2056 | 0.09297 | 0.07540 | 1.233 | 3.058 | 2.231 | +0.00364 | +0.00660 | 0.552 |
| B5b | 0.0125 | 10 | 800 | 0.4111 | 0.10679 | 0.07540 | 1.416 | 3.512 | 2.563 | +0.00188 | +0.00660 | 0.284 |
| B5b | 0.0125 | 2.5 | 800 | 0.1028 | 0.08515 | 0.07540 | 1.129 | 2.801 | 2.044 | +0.00487 | +0.00660 | 0.738 |
| B5b | 0.0125 | 2.5 | 1600 | 0.0514 | 0.08066 | 0.07540 | 1.070 | 2.653 | 1.936 | +0.00565 | +0.00660 | 0.856 |
| B5b | 0.0125 | 2.5 | 3200 | 0.0257 | 0.07816 | 0.07540 | 1.037 | 2.571 | 1.876 | +0.00609 | +0.00660 | 0.923 |
| B5c | 0.2 | 10 | 100 | 0.1812 | 1.56236 | 1.25951 | 1.240 | 2.831 | 2.344 | +0.11071 | +0.14959 | 0.740 |
| B5c | 0.2 | 10 | 200 | 0.0906 | 1.43045 | 1.25951 | 1.136 | 2.592 | 2.146 | +0.12634 | +0.14959 | 0.845 |
| B5c | 0.2 | 10 | 400 | 0.0453 | 1.35355 | 1.25951 | 1.075 | 2.453 | 2.030 | +0.13678 | +0.14959 | 0.914 |
| B5c | 0.2 | 10 | 800 | 0.0227 | 1.31008 | 1.25951 | 1.040 | 2.374 | 1.965 | +0.14286 | +0.14959 | 0.955 |
| B5c | 0.2 | 10 | 1600 | 0.0113 | 1.28558 | 1.25951 | 1.021 | 2.330 | 1.928 | +0.14590 | +0.14959 | 0.975 |
| B5c | 0.2 | 10 | 3200 | 0.0057 | 1.27283 | 1.25951 | 1.011 | 2.307 | 1.909 | +0.14769 | +0.14959 | 0.987 |
| B5c | 0.2 | 10 | 6400 | 0.0028 | 1.26633 | 1.25951 | 1.005 | 2.295 | 1.900 | +0.14872 | +0.14959 | 0.994 |
| B5c | 0.05 | 10 | 800 | 0.0906 | 0.35607 | 0.31488 | 1.131 | 2.581 | 2.136 | +0.03073 | +0.03740 | 0.822 |
| B5c | 0.0125 | 2.5 | 400 | 0.1812 | 0.09715 | 0.07872 | 1.234 | 2.817 | 2.332 | +0.00669 | +0.00935 | 0.716 |
| B5c | 0.0125 | 10 | 800 | 0.3624 | 0.11178 | 0.07872 | 1.420 | 3.241 | 2.683 | +0.00436 | +0.00935 | 0.466 |
| B5c | 0.0125 | 2.5 | 800 | 0.0906 | 0.08902 | 0.07872 | 1.131 | 2.581 | 2.136 | +0.00768 | +0.00935 | 0.822 |
| B5c | 0.0125 | 2.5 | 1600 | 0.0453 | 0.08435 | 0.07872 | 1.072 | 2.446 | 2.024 | +0.00840 | +0.00935 | 0.898 |
| B5c | 0.0125 | 2.5 | 3200 | 0.0227 | 0.08173 | 0.07872 | 1.038 | 2.370 | 1.961 | +0.00882 | +0.00935 | 0.943 |

**T7. Largura e offset em 800 celulas (L = 10, tau = 0,2) para os casos de carga e constantes diferentes, contra a onda progressiva.**

| Conjunto | Influente | Carga | v_f/v | largura medida | largura onda | razao | largura/(v_f tau) | largura/(v tau) | cauda v_f tau | cabeca lambda | offset medido | offset onda |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | B5b | LS0 | 0.7078 | 1.3303 | 1.2858 | 1.035 | 2.82 | 2.00 | 0.4718 | 0.3337 | +0.0609 | +0.0695 |
| S0 | B5b | LS1 | 0.8286 | 1.3353 | 1.2804 | 1.043 | 2.42 | 2.00 | 0.5524 | 0.1884 | +0.1367 | +0.1443 |
| S0 | B5b | n1p6029 | 0.7012 | 1.3326 | 1.2887 | 1.034 | 2.85 | 2.00 | 0.4675 | 0.3421 | +0.0560 | +0.0646 |
| S0 | B5b | n3p324 | 0.5308 | 1.4843 | 1.4533 | 1.021 | 4.19 | 2.23 | 0.3539 | 0.5882 | -0.0920 | -0.0887 |
| S0 | B5b | n4p0 | 0.4846 | 1.5618 | 1.5338 | 1.018 | 4.83 | 2.34 | 0.3231 | 0.6713 | -0.1324 | -0.1314 |
| S0 | B5c | LS0 | 0.8289 | 1.3628 | 1.3088 | 1.041 | 2.47 | 2.04 | 0.5526 | 0.2246 | +0.1285 | +0.1363 |
| S0 | B5c | LS1 | 0.9063 | 1.4129 | 1.3394 | 1.055 | 2.34 | 2.12 | 0.6042 | 0.1184 | +0.1756 | +0.1756 |
| S0 | B5c | n1p6029 | 0.7976 | 1.3641 | 1.3132 | 1.039 | 2.57 | 2.05 | 0.5317 | 0.2705 | +0.1075 | +0.1163 |
| S0 | B5c | n3p324 | 0.6552 | 1.4765 | 1.4385 | 1.026 | 3.38 | 2.21 | 0.4368 | 0.5150 | -0.0172 | -0.0102 |
| S0 | B5c | n4p0 | 0.6123 | 1.5479 | 1.5132 | 1.023 | 3.79 | 2.32 | 0.4082 | 0.6071 | -0.0652 | -0.0609 |
| S1 | B5b | LS0 | 0.5749 | 1.2595 | 1.2256 | 1.028 | 3.29 | 1.89 | 0.3833 | 0.3941 | -0.0043 | +0.0025 |
| S1 | B5b | LS1 | 0.7297 | 1.2506 | 1.2064 | 1.037 | 2.57 | 1.88 | 0.4865 | 0.2412 | +0.0975 | +0.1056 |
| S1 | B5b | n1p6029 | 0.7012 | 1.2445 | 1.2021 | 1.035 | 2.66 | 1.87 | 0.4675 | 0.2682 | +0.0816 | +0.0895 |
| S1 | B5b | n3p324 | 0.5308 | 1.2815 | 1.2504 | 1.025 | 3.62 | 1.92 | 0.3539 | 0.4417 | -0.0387 | -0.0333 |
| S1 | B5b | n4p0 | 0.4846 | 1.3149 | 1.2864 | 1.022 | 4.07 | 1.97 | 0.3231 | 0.4948 | -0.0731 | -0.0691 |
| S1 | B5c | LS0 | 0.7065 | 1.2725 | 1.2303 | 1.034 | 2.70 | 1.91 | 0.4710 | 0.2911 | +0.0768 | +0.0846 |
| S1 | B5c | LS1 | 0.8277 | 1.3101 | 1.2595 | 1.040 | 2.37 | 1.97 | 0.5518 | 0.1644 | +0.1429 | +0.1496 |
| S1 | B5c | n1p6029 | 0.7976 | 1.2923 | 1.2444 | 1.039 | 2.43 | 1.94 | 0.5317 | 0.1948 | +0.1277 | +0.1357 |
| S1 | B5c | n3p324 | 0.6552 | 1.2803 | 1.2418 | 1.031 | 2.93 | 1.92 | 0.4368 | 0.3492 | +0.0420 | +0.0493 |
| S1 | B5c | n4p0 | 0.6123 | 1.2977 | 1.2622 | 1.028 | 3.18 | 1.95 | 0.4082 | 0.4010 | +0.0088 | +0.0157 |

**T8. Refino com as constantes S0 (carga LS1).** `vf_code` em %, janelas 0,2-0,8L / 0,6-0,8L.

| Influente | N | tau | vf_code spec | vf_code dev | largura | offset |
|---|---|---|---|---|---|---|
| B5b | 100 | 0.2 | +4.282 | +1.4765 | 1.6097 | +0.10144 |
| B5b | 200 | 0.2 | +3.295 | +0.9648 | 1.4651 | +0.11726 |
| B5b | 400 | 0.2 | +3.018 | +0.7194 | 1.3824 | +0.12975 |
| B5b | 800 | 0.2 | +2.970 | +0.4689 | 1.3353 | +0.13670 |
| B5b | 1600 | 0.2 | +2.875 | +0.2503 | 1.3090 | +0.14030 |
| B5b | 3200 | 0.2 | +2.734 | +0.1557 | 1.2951 | +0.14235 |
| B5b | 800 | 0.05 | +0.037 | +0.0015 | 0.3650 | +0.02831 |
| B5b | 800 | 0.0125 | +0.006 | +0.0002 | 0.1154 | +0.00349 |
| B5c | 100 | 0.2 | +8.138 | +4.1033 | 1.6925 | +0.14312 |
| B5c | 200 | 0.2 | +5.770 | +2.8447 | 1.5388 | +0.15784 |
| B5c | 400 | 0.2 | +5.027 | +2.5042 | 1.4553 | +0.16801 |
| B5c | 800 | 0.2 | +5.099 | +2.6598 | 1.4129 | +0.17563 |
| B5c | 1600 | 0.2 | +5.591 | +2.9772 | 1.3932 | +0.18110 |
| B5c | 3200 | 0.2 | +6.238 | +3.2263 | 1.3849 | +0.18484 |
| B5c | 800 | 0.05 | +0.382 | +0.1061 | 0.3790 | +0.03693 |
| B5c | 800 | 0.0125 | +0.144 | +0.0460 | 0.1185 | +0.00573 |

**T9. Refino de malha alem de N = 800 (L = 10, tau = 0,2, carga LS1).** `vf_code` em %, janelas 0,2-0,8L / 0,6-0,8L; as colunas finais repetem o diagnostico L = 40 (N = 1600, dx = 0,025) quando existe.

| Conjunto | Influente | N | dx | vf_code 0,2-0,8L | vf_code 0,6-0,8L |
|---|---|---|---|---|---|
| S1 | B5b | 100 | 0.10000 | +1.687 | +0.2096 |
| S1 | B5b | 200 | 0.05000 | +1.196 | +0.0717 |
| S1 | B5b | 400 | 0.02500 | +0.948 | +0.0173 |
| S1 | B5b | 800 | 0.01250 | +0.775 | +0.0060 |
| S1 | B5b | 1600 | 0.00625 | +0.686 | +0.0045 |
| S1 | B5b | 3200 | 0.00313 | +0.637 | +0.0041 |
| S1 | B5b | 1600 (L=40) | 0.02500 | +0.0000 | +0.00000 |
| S1 | B5c | 100 | 0.10000 | +4.036 | +1.4135 |
| S1 | B5c | 200 | 0.05000 | +3.117 | +0.9286 |
| S1 | B5c | 400 | 0.02500 | +2.881 | +0.6880 |
| S1 | B5c | 800 | 0.01250 | +2.861 | +0.4278 |
| S1 | B5c | 1600 | 0.00625 | +2.765 | +0.2042 |
| S1 | B5c | 3200 | 0.00313 | +2.615 | +0.1111 |
| S1 | B5c | 6400 | 0.00156 | +2.466 | +0.0804 |
| S1 | B5c | 1600 (L=40) | 0.02500 | +0.0103 | +0.00003 |
| S0 | B5b | 100 | 0.10000 | +4.282 | +1.4765 |
| S0 | B5b | 200 | 0.05000 | +3.295 | +0.9648 |
| S0 | B5b | 400 | 0.02500 | +3.018 | +0.7194 |
| S0 | B5b | 800 | 0.01250 | +2.970 | +0.4689 |
| S0 | B5b | 1600 | 0.00625 | +2.875 | +0.2503 |
| S0 | B5b | 3200 | 0.00313 | +2.734 | +0.1557 |
| S0 | B5b | 1600 (L=40) | 0.02500 | +0.0107 | +0.00003 |
| S0 | B5c | 100 | 0.10000 | +8.138 | +4.1033 |
| S0 | B5c | 200 | 0.05000 | +5.770 | +2.8447 |
| S0 | B5c | 400 | 0.02500 | +5.027 | +2.5042 |
| S0 | B5c | 800 | 0.01250 | +5.099 | +2.6598 |
| S0 | B5c | 1600 | 0.00625 | +5.591 | +2.9772 |
| S0 | B5c | 3200 | 0.00313 | +6.238 | +3.2263 |
| S0 | B5c | 1600 (L=40) | 0.02500 | +0.2380 | +0.03462 |

**T10. Razao (v_f/v)_S0/(v_f/v)_S1 na mesma carga fisica (N = 800, tau = 0,2).** Janela da matriz 0,2-0,8L (criterio), janela 0,6-0,8L (diagnostico) e L = 40 (janela 0,2-0,8L).

| Influente | Carga | RH | 0,2-0,8L | desvio | 0,6-0,8L | desvio | L=40 | desvio |
|---|---|---|---|---|---|---|---|---|
| B5b | LS1 | 1.1355 | 1.1603 | +2.18 % | 1.1408 | +0.46 % | 1.1356 | +0.011 % |
| B5b | LS0 | 1.2310 | 1.2380 | +0.57 % | 1.2315 | +0.04 % | 1.2310 | +0.000 % |
| B5c | LS1 | 1.0949 | 1.1187 | +2.18 % | 1.1192 | +2.22 % | 1.0974 | +0.228 % |
| B5c | LS0 | 1.1732 | 1.2014 | +2.41 % | 1.1777 | +0.38 % | 1.1733 | +0.009 % |

Figuras (`figuras/`, fundo branco, 200 dpi):

![posição e atraso](figuras/fig1_posicao_e_atraso.png)

Fig. 1. Posição da frente de massa e atraso em relação à RH (x_f/L; faixa cinza clara: janela spec; escura: janela dev).

![perfis](figuras/fig2_perfis_frente.png)

Fig. 2. Perfis de Sa/Sa0 e de Y em torno da frente (S1, salmoura, x_f = 0,7 L): malha e τ; tracejado, onda progressiva do modelo contínuo.

![refino](figuras/fig3_refino.png)

Fig. 3. Refino: erro de velocidade nas duas janelas (N = 100 a 3200, e 6400 em S1/água doce); largura 10–90 % contra dx (tracejado: onda progressiva); offset/offset da onda contra dx/(v_f τ), com τ = 0,2, 0,05 e 0,0125 colapsando numa só curva.

![velocidade entre códigos](figuras/fig4_velocidade_entre_codigos.png)

Fig. 4. v_f/v do saltfines contra o PHREEQC: modo casado (banda de ±1 %; círculos: janela da matriz 0,2–0,8 L; cruzes: janela 0,6–0,8 L, diagnóstico) e modo físico (barras: janela 0,2–0,8 L; losangos: janela 0,6–0,8 L, diagnóstico; traço: previsão estrutural da onda desenvolvida). A diferença entre barra e losango é o transitório de formação da onda.

![PHREEQC](figuras/fig5_phreeqc.png)

Fig. 5. PHREEQC: desvio de posição da frente (menos de 1 célula em todos os shifts), forma da frente contra a do saltfines (n casado) e inclinação medida contra N.

![transitório](figuras/fig6_transitorio_refino_malha.png)

Fig. 6 (r2). Erro de velocidade contra dx em L = 10, τ = 0,2, carga LS1, nas duas janelas, para S1 e S0 (salmoura e água doce); estrela: diagnóstico em L = 40 com o mesmo dx = 0,025. Faixa cinza: ±0,5 %.

### 6.1 Leitura dos resultados

**Velocidade de RH do próprio saltfines.** Na janela da onda desenvolvida a velocidade medida coincide com a RH: em S1/salmoura, 800 células, τ = 0,2, `vf_code` = +0,006 % (T1); em L = 40 (T2) fica abaixo de 4·10⁻⁵ % em dez dos onze casos de diagnóstico, na janela 0,6–0,8 L, e em 0,035 % no décimo primeiro (S0/água doce/carga LS1); na janela 0,2–0,8 L o diagnóstico em L = 40 fica abaixo de 0,24 % em todos os onze (T2). A velocidade não depende de τ (0,2; 0,05; 0,0125) nem de dt (dt/2 em N = 400: 0,009 % na janela dev para salmoura, 0,12 % para água doce) nas duas entradas, na janela dev (`vf_indep_tau_dev_*`). A janela dev (0,6–0,8 L) é um diagnóstico acrescentado pelo executor; não é critério da matriz, e a escolha dela não tem registro anterior aos resultados (seção 12).

Na janela da matriz (0,2–0,8 L) o critério de 0,5 % **não** é atendido com τ = 0,2 e L = 10: +0,775 % (salmoura) e +2,86 % (água doce) em 800 células. A causa é um transitório pré-assintótico de formação da onda: o atraso x_RH − x_f parte de zero, passa por um máximo (Fig. 1) e só depois se estabiliza, de modo que a inclinação local em 0,2–0,4 L é 3,6 % (salmoura) e 7,7 % (água doce) acima da RH, em 0,4–0,6 L, 0,23 % e 2,2 %, e em 0,6–0,8 L, 0,006 % e 0,43 %.

*Dependência do transitório em dx, τ e L (corrigido na r2).* Na r1 este texto afirmava que o erro "não cai com dx" e "converge para 2,86 %". A auditoria r2 mostrou que isso era falso; o refino além de N = 800, feito agora com o próprio saltfines (T9, Fig. 6; coincide com o resolvedor independente da auditoria, `auditoria_r2.md` seção 7.1), dá em L = 10 e τ = 0,2:
- S1/salmoura, janela spec, N = 100 a 3200: +1,69; +1,20; +0,95; +0,78; +0,69; +0,64 %. Cai de modo monótono, com ordem observada 0,85 nos três níveis mais finos, sem ter chegado a um valor limite;
- S1/água doce, janela spec, N = 100 a 6400: +4,04; +3,12; +2,88; +2,86; +2,77; +2,62; +2,47 %. Há um patamar entre N = 400 e 800 e depois a queda volta, de 0,10 a 0,15 ponto percentual por duplicação de N; não há convergência nem ordem identificável até N = 6400. O valor "2,86 %" de N = 800 era um ponto de inflexão, não um limite. Na janela dev o mesmo caso cai com ordem 1,6 (+0,43; +0,20; +0,11; +0,08 % de N = 800 a 6400);
- S0/água doce, janela spec, N = 100 a 3200: +8,14; +5,77; +5,03; +5,10; +5,59; +6,24 %; janela dev: +4,10; +2,84; +2,50; +2,66; +2,98; +3,23 %. Depois de N = 400 o erro **cresce** com o refino. S0/salmoura se comporta como S1 (spec: +4,28; +3,30; +3,02; +2,97; +2,88; +2,73 %).
O erro de velocidade na janela da matriz em L = 10 depende, portanto, de dx, de τ e de L, a dependência em dx tem sinal diferente conforme o caso, e o valor a N = 800 não é o do modelo contínuo: não está convergido em malha. Também não se sabe explicar por que S0/água doce piora com o refino; o que se sabe é que, em L = 40 (mesmo dx = 0,025), o erro some (abaixo).

*Por que a classe é D (e o que essa classe não mostra).* A velocidade assintótica é a RH: com L = 40 e o mesmo dx, `vf_code` fica entre 0,000 e 0,24 % na janela spec e abaixo de 0,035 % na janela dev (T2, T9), nos onze casos com diagnóstico; a auditoria r2, com refino adicional em L = 40 (dx = 0,0125 e 0,00625), obteve 0,0061 e 0,0005 % para S0/água doce na janela dev (`auditoria_r2.md` seção 7.1). A forma fechada da lei não é contradita, o que exclui a classe M; também não se trata de C ou E. Resta D, mas a convenção 2.6 pede que o desvio "caia na ordem esperada" com dx, dt ou τ, e isso **não** se verifica na janela spec: a queda com τ (+0,775 % → +0,0005 % de τ = 0,2 a 0,05) é muito mais rápida que ordem 1, e a dependência em dx é não monotônica. A classe D deve ser lida aqui como "efeito pré-assintótico da configuração do teste (domínio de L/(v_f τ) finito e fit incluindo o início da onda), sem erro da lei", e não como erro de discretização de ordem conhecida. Só na janela dev, para S1/água doce, a queda com dx é próxima de ordem 1.

*τ e L não são evidências independentes.* Por invariância de escala, (x, t, τ) → (x, t, τ)/4 mapeia a rodada com L = 10, τ = 0,05, N células na de L = 2,5, τ = 0,0125, N células; as séries x_f(t) das duas coincidem a 0 (bit a bit; `invariancia_escala_tau_L_*`), e a razão de largura e de offset é exatamente 4. Pelo mesmo argumento, τ = 0,05 em L = 10 é τ = 0,2 em L = 40 com a mesma razão dx/(v_f τ). Assim, "o erro cai com τ" e "o erro cai com L" são a mesma observação (o parâmetro é L/(v_f τ), com dx/(v_f τ)), não duas confirmações. A verificação de que o transitório é de partida e não efeito do contorno de saída (`transitorio_L10_vs_L40_mesmo_dx`: S1/água doce/LS1, N = 400 em L = 10 e N = 1600 em L = 40, mesmo dx e dt, trajetórias x_f(t) iguais a 2,6·10⁻⁷ até x_f = 7; ajuste em x_f entre 6 e 8: +0,688 % em L = 10 e +0,689 % em L = 40) vale por construção: com upwind e u > 0 nenhuma célula recebe informação de jusante. Ela exclui um efeito de saída; não traz mais nada. Não há erro de `dis_ret`/`dis_susp` nem do acoplamento com φ, que seria classe M.

O caso mais lento é S0/água doce/carga LS1 (ω_in = 0, Δc grande e Sa0 pequeno, regime limitado pela cinética: Sa decai com taxa Sa/τ enquanto o déficit de Y supera Sa): o atraso ainda varia em x_f = 0,85 L (inclinação local +1,6 % em 0,8–0,9 L). Em L = 40 o erro cai de +2,66 % (janela dev) para +0,035 % e, com τ = 0,05 em L = 10, para +0,11 % (`diag_tau_S0_fresh_LS1`).

Refino com as constantes S0 (acrescentado na r1, T8; estendido a N = 3200 na r2, T9): o comportamento é o mesmo. Na janela spec, S0/salmoura vai de +2,97 % (τ = 0,2, N = 800) a +0,037 % e +0,006 % (τ = 0,05; 0,0125); S0/água doce, de +5,10 % a +0,38 % e +0,14 %. Os critérios de independência de malha e de τ falham para S0 na janela spec nas duas entradas e na janela dev em três dos quatro casos (S0/água doce nos dois, S0/salmoura em malha, 1,0 %); todos foram classificados D, porque o erro desaparece com τ = 0,05 (`vf_indep_*_S0`). Com o refino estendido (N = 100 a 3200), `vf_malha_estendida_*` reprova nas quatro linhas de S0 (spec e dev, salmoura e água doce) e em três das quatro de S1 (só S1/salmoura na janela dev passa).

**Modo casado.** Na janela da matriz (0,2–0,8 L, L = 10), 6 dos 20 casos passam de 1 % (máximo +5,10 %, S0/água doce/LS1; `rel_P_max_spec`), e 2 dos 12 casos com n do PHREEQC (1,6029; 3,324; 4,0; conjuntos S1 e S0; duas entradas) também (água doce, n = 1,6029: +1,96 % com S1 e +2,03 % com S0; `rel_P_max_spec_n_PHREEQC`). Nos seis casos que falham, o diagnóstico em L = 40 dá |rel_P| ≤ 0,24 % (T3, última coluna), o que sustenta a classe D (pré-assintótico). Na janela dev (diagnóstico), 1 dos 20 passa de 1 % (+2,66 %, S0/água doce/LS1) e os 12 casos com n do PHREEQC ficam em |rel_P| ≤ 0,53 % (S0/salmoura/n = 4: −0,53 %, que em L = 40 vira −1,3·10⁻⁵ %).

**Modo físico.** As previsões da matriz são reproduzidas pelo código: fatores 0,9637 × 0,8513 × 1,0595 = 0,8692 (salmoura) e 0,9637 × 0,8513 × 0,9998 = 0,8203 (água doce) para S1 e Sa0 = 0,010903; (v_f/v)_sf = 0,7297 e 0,8277 contra (v_f/v)_PQ = 0,7012 e 0,7976 (+4,07 % e +3,77 %). Com a carga do teto de S0 (0,021762) e as constantes S1, a previsão é +8,30 % e +7,83 %: são os "+8,3 % e +7,8 %" da matriz (ver seção 8, item 1).

Medido na janela da matriz (0,2–0,8 L, L = 10), o desvio de S1 é +4,87 e +6,74 % (carga LS1, salmoura e água doce) e +8,44 e +8,44 % (carga LS0), contra +4,07; +3,77; +8,30 e +7,83 % previstos; `delta_estr` é −2,85; −16,14; −0,30 e −1,94 % (B5b/LS1, B5c/LS1, B5b/LS0, B5c/LS0), e `delta_estr_max_S1` **falha** (−16,1 %, classe D). Para S0, `delta_estr_max_S0` é −51,8 % (S0/água doce/LS1; os outros três: −2,4; −16,8; −17,0 %), também D. Os valores da r1 (−2,47 % e −27,6 % como máximos; "entre −0,022 % e +0,126 % nos casos sem transitório") eram da janela dev (0,6–0,8 L) e agora são diagnóstico (`delta_estr_dev_max_*`). `delta_estr` amplifica o erro de velocidade, porque G = 1/(v_f/v) − 1: a razão G_med/produto é muito mais sensível que v_f/v quando v_f/v é grande (água doce com S0: v_f/v = 0,91).

Com a velocidade de L = 40 (janela 0,2–0,8 L) o desvio de S1 é +4,066; +3,785; +8,303 e +7,827 % e `delta_estr` fica abaixo de 0,06 % nos quatro casos (T4, última coluna): a previsão do produto de fatores é exata para a onda desenvolvida. Para S0, `delta_estr` em L = 40 é abaixo de 0,07 % em três casos e −2,53 % em S0/água doce/LS1; esse caso tem o erro de velocidade ainda em +0,24 % em L = 40, amplificado em G (v_f/v = 0,91). A linha `delta_estr_diagL40_S0_fresh_LS1` reprova e leva classe D porque `|vf_code|` em L = 40 está dentro de 0,5 %; a classe de `delta_estr_*` segue o diagnóstico de velocidade, não o valor de `delta_estr` em L = 40 (regra declarada em `compara.py`).

Atribuição da diferença: para S1 a diferença contra o PHREEQC é prevista pelo produto de três fatores estruturais (classe E): o PHREEQC não representa o poro ocupado pela halita (0,964), nem o poro liberado que a salmoura saturada reocupa (0,851: o saltfines dissolve o cristal e recolhe volume de salmoura, o PHREEQC mantém 1 kgw), e define ω_in por kg de água, não por volume de salmoura (1,060 na salmoura; 1,000 na água doce). Na janela da matriz a diferença medida acrescenta ao previsto um excesso de +0,1 a +3,0 pontos percentuais, que é o transitório (D) e some em L = 40 (+4,07 %, +3,79 %, +8,30 %, +7,83 % medidos). A classe E das linhas `desvio_fisico_S1_*` é a da componente prevista. Para S0 (c_s = 0,26 e ω₀ = 0,13 declarados, não convertidos para volume de cristal) o mesmo produto dá +18,2 % e +13,6 % com a carga LS1 e +33,3 % e +26,5 % com a carga LS0; medidos na janela spec, +21,7; +19,4 (transitório); +34,3 e +30,3 %, e em L = 40, +18,2; +13,9; +33,3 e +26,5 %. A maior parte desses desvios desaparece trocando S0 por S1 e é classe C (calibração).

Incerteza de calibração (acrescentado na r1). O piso de tolerância de V01 para V05–V12 é a largura total da banda: 3,44 % para c_s e 2,70 % para ω₀ (`V01_ancoras/resultados/bandas.csv`). O desvio físico de S1 (+4 %) tem a mesma ordem. Recalculando o desvio previsto (produto de fatores, carga LS1 com Sa0 = φ₀·s_wr·ω₀) nos extremos da banda de c_s e de ω₀, ele fica entre +2,31 % e +4,72 % (salmoura) e entre +3,02 % e +3,85 % (água doce), contra +4,07 % e +3,77 % nos valores centrais (`desvio_fisico_S1_LS1_banda_V01_*`). A atribuição E é algébrica e exata para os valores centrais; o sinal e a ordem de grandeza (+2 a +5 %) resistem à banda, mas o valor numérico do desvio não é conhecido melhor que cerca de um ponto percentual.

Comparação S0 × S1 na mesma carga (T10): na janela da matriz a razão medida de (v_f/v)_S0/(v_f/v)_S1 é igual à de RH a 1 % em **1** das 4 combinações (salmoura/LS0: +0,57 %); falham salmoura/LS1 (+2,18 %), água doce/LS1 (+2,18 %) e água doce/LS0 (+2,41 %), todas classe D. Na janela dev (diagnóstico, resultado da r1) eram 3 de 4 (só água doce/LS1 falhava, +2,22 %); a diferença vem do transitório, que na janela dev está quase todo fora. Em L = 40 (janela 0,2–0,8 L) as quatro razões ficam a menos de 0,23 % da RH (`S0_vs_S1_diagL40_*`).

**Forma da frente: largura e deslocamento da meia altura.** A referência é a onda progressiva do modelo contínuo (seção 4). A referência da matriz, α_num + v·τ = 0,679, não é a largura da frente (a largura medida em N = 800 é 1,25) e é apenas registrada. Na onda, a largura 10–90 % de Sa tem dois trechos: a cauda, limitada por Sa, com comprimento v_f·τ, e a cabeça, limitada pelo déficit de Y, com comprimento λ = τ(u − v_f·φ_f)/[φ_f(1 − c_s)]. Por isso a largura não é um múltiplo fixo de v_f·τ nem de v·τ: nas 20 rodadas de 800 células (T7), largura/(v_f τ) vai de 2,34 a 4,83 e largura/(v τ) de 1,87 a 2,34. A onda reproduz a largura medida nas 20 rodadas com razão medido/onda entre 1,018 e 1,055 em N = 800 (T7).

- Largura, S1/LS1, τ = 0,2: medida 1,486; 1,363; 1,291; 1,251 (N = 100 a 800) contra 1,206 da onda (salmoura); ordem observada em dx 0,85 (N = 200, 400, 800); valor extrapolado (Richardson, ordem observada) 1,201, a −0,44 % da onda. Água doce: 1,562; 1,430; 1,354; 1,310 contra 1,260; ordem 0,82; extrapolado 1,254 (−0,47 %). Com τ = 0,0125 em L = 2,5 (N = 400 a 3200): salmoura 0,0930; 0,0852; 0,0807; 0,0782 contra 0,0754, ordem 0,85, extrapolado −0,45 %; água doce, ordem 0,83, extrapolado −0,46 % (`largura_vs_onda_progressiva_*`). A ordem observada em dx cai em 0,7–1,3, a faixa a priori para "ordem 1".
- Offset da meia altura. O offset da onda é proporcional a τ: 0,1056; 0,0264; 0,0066 para τ = 0,2; 0,05; 0,0125 (salmoura), isto é, 0,158 v·τ (0,217 v_f·τ); em água doce, 0,1496; 0,0374; 0,00935 (0,224 v·τ). O critério da matriz, ordem 1 em τ com N = 800 fixo, **falha**: as ordens observadas são 1,16 e 1,69 (salmoura) e 1,11 e 1,41 (água doce), fora da faixa 0,7–1,3 (`offset_ordem_tau_*`, classe D). A superlinearidade não é física: com N = 800, o offset medido/onda vale 0,923; 0,738; 0,284 (salmoura) para τ = 0,2; 0,05; 0,0125, porque Da = dx/(v_f τ) cresce de 0,026 a 0,41 (v_f τ = 0,030 no último caso, 2,4 células) e a frente deixa de ser resolvida. Na r1 foi acrescentado o refino de dx com τ pequeno: com τ = 0,0125 em L = 2,5, o offset medido/onda é 0,738; 0,856; 0,923 para N = 800; 1600; 3200 (salmoura), o extrapolado é +0,00668 contra 0,00660 da onda (+1,2 %, ordem 0,81) e, em água doce, +0,00940 contra 0,00935 (+0,6 %, ordem 0,78). Com τ = 0,2 (N = 100 a 800), o extrapolado fica a +2,1 % (salmoura, ordem 0,75) e +1,2 % (água doce, ordem 0,78) da onda. O offset medido/onda depende só de Da: rodadas com o mesmo dx/(v_f τ) e τ, L, N diferentes dão a mesma razão (cópias em escala exata: 0,738 e 0,738; entre τ = 0,2, L = 10 e τ = 0,05 ou 0,0125 em L = 2,5, diferem até 1,2 % na salmoura e 3,4 % na água doce, pelo comprimento de domínio medido em unidades de τ, `offset_colapso_Da_*`; Fig. 3, painel direito).
- Os limites 5 % para largura e offset extrapolados e a faixa de ordem 0,7–1,3 foram fixados na revisão r1, depois de o autor do teste conhecer as séries com τ = 0,2; a série com τ = 0,0125 em L = 2,5 foi rodada depois de fixar os limites.
- Perfil em L = 10 contra onda desenvolvida (r2, ressalva da auditoria): os perfis em x_f = 0,7 L de L = 10 ainda não são os da onda desenvolvida. Com o mesmo dx = 0,025, em L = 40 (x_f = 28) a largura de S1/água doce é 1,3496 contra 1,3536 em L = 10 (−0,3 %) e o offset +0,1344 contra +0,1368 (−1,8 %); em S1/salmoura, 1,2905 nas duas e offset −0,2 %; em S0/água doce o offset muda −5,5 % (`forma_L10_vs_L40_*`). A aprovação contra a onda (extrapolação a 5 %) não muda para S1, mas o offset de L = 10 tem esse viés de transitório, de até 2 % em S1. A ordem do offset em dx com τ = 0,2 (0,75, 0,78) está perto do limite inferior da faixa 0,7–1,3.

**Balanço de sal com influxo.** `|salt_err_in|` máximo 1,5·10⁻¹¹ (S1/água doce/N = 100), valores entre 7·10⁻¹⁴ e 1,5·10⁻¹¹, com sinal variável; 51 das 70 rodadas excedem 10⁻¹². O erro é relativo (normalizado pela maior parcela do balanço, cerca de 0,55) e não é monótono em N (S1/salmoura, N = 100 a 800: −9,9·10⁻¹²; −1,5·10⁻¹²; 8,6·10⁻¹³; 2,8·10⁻¹²). O critério de parada do Newton do pacote (`snes_atol = 1·10⁻¹¹`, em `SOLVER_PARAMETERS` de `model.py`) é um resíduo absoluto; o erro observado é da mesma ordem, mas essa comparação é apenas indicativa (grandezas diferentes), e a explicação não foi testada com `snes_atol` menor, porque isso exigiria alterar o resolvedor do pacote além dos patches P1/P2. Evidência indireta a favor (auditoria r2, seção 4, não repetida aqui): um balanço independente refeito dos perfis gravados e do efluente dá −1,1·10⁻¹¹ em x_f = 0,7 L (S1/água doce/N = 100), crescendo linearmente no tempo, e a solução exata do esquema discreto (resolvedor independente) coincide com a do saltfines a 2·10⁻¹⁰ em x_f; ambos são compatíveis com o erro de fechamento ser a tolerância do Newton. O critério de 10⁻¹² da matriz é mais estrito do que o resolvedor garante; é registrado como desvio de especificação e permanece reprovado. Não há sobreoscilação: max(Y − c_s) = 8,3·10⁻¹⁷, max A = 2,6·10⁻¹⁶ e Sa ≥ 0 em todas as 70 rodadas.

**PHREEQC.** O desvio de posição da frente em relação ao analítico fica abaixo de 1 célula em todos os shifts, com máximo de 0,906 célula (T5); a inclinação medida difere do analítico em 1,46 % (N = 20), 0,49 % (40), 0,16 % (80) e 0,026 % (160) com os pontos de borda da escada no ajuste, e em 3,4 %, 0,34 %, 0,17 % e 0,023 % sem eles; o analítico é a referência. Ponte com a bateria (60 °C, 148,04 atm, n = 4): (v_f/v) analítico local 0,51659 e 0,61031, iguais aos da bateria a 5,7·10⁻⁶ e 1,9·10⁻⁶ (relativo). Sensibilidade ao CO₂(g) (2,176091): m_sat cai de 6,3179 para 6,1911 e (v_f/v)_PQ muda −1,03 % (n = 1,6029, salmoura), −0,41 % (água doce), −1,77 % e −0,79 % (n = 4,0).



**Escada (regra 2.7, leitura revista pelas decisões do autor de 13/10/2026; `00_mapas/DECISAO_AUTOR_escada.md`, matriz seção 9).** Nenhuma reprovação do V05 é de classe M de código ou modelo (as 37 de classe D são pré-assintóticas da onda de L = 10; a de `salt_err_in_max` é classe S, abaixo), de modo que o V05 não é reprovado pela regra 2.7. As comparações de frente deste teste (velocidade de Rankine-Hugoniot, posição e largura da onda) são interpretadas com as ressalvas registradas no V02, no V03 e no V06 (decisão D2): conservação a cerca de 10⁻¹¹, e não à precisão da máquina; ordens pré-assintóticas que seguem a forma fechada; e os cortes de passo do V06 com Cr ≤ 1, ainda sem explicação. A auditoria r3 (seção 7) demonstrou a causa do `salt_err_in_max`: com `setTolerances(atol = 1e-15, rtol = 1e-14)` no pior caso (S1/B5c/LS1/N100/τ = 0,2) o `salt_err_in` cai de −1,5·10⁻¹¹ a 2,1·10⁻¹⁶, e a solução do saltfines muda 2·10⁻¹⁰ em x_f. A afirmação acima de que a explicação "não foi testada com `snes_atol` menor" vale para a versão do executor e foi superada por essa auditoria; a linha `salt_err_in_max` é hoje classe **S** (solver), com evidência **demonstrada**, e não "none"; `passou = não` e o valor ficam como estavam (a nota da linha na tabela da seção 7 traz o texto do executor e, no fim, a frase da decisão).

## 7. Tabela de veredito

Gerada de `resultados/veredito.json` por `vcomum.tabela_veredito_md` (135 linhas, 38 reprovadas, 67 aprovadas, 30 só registradas). As linhas com "janela dev" (`vf_code_dev_*`, `*_dev_*`, `*_dev`), "diagL40", "onda_progressiva", `*_S0`, `colapso`, `banda_V01`, `transitorio_L10_vs_L40`, `vf_malha_estendida_*`, `invariancia_escala_*` e `forma_L10_vs_L40_*` são acréscimos desta execução ou das revisões r1 e r2 (seção 8); não são critérios da matriz. Desde a r2, `rel_P_max_spec*`, `delta_estr_max_*`, `S0_vs_S1_*` e `desvio_fisico_*` (sem `_dev`) são julgados na janela da matriz 0,2–0,8 L; as linhas `_dev` são diagnóstico, como `vf_code_dev_*`. Os critérios 0,7–1,3 (ordem) e 5 % (forma contra a onda progressiva) foram fixados na revisão r1. A classe D de uma falha na janela spec exige que o diagnóstico em L = 40 cumpra o critério de velocidade na mesma janela (regra em `compara.py`), com a leitura da seção 6.1 (D como efeito pré-assintótico, não como erro de discretização de ordem conhecida). Na coluna Classe, "none" com "não" na coluna Passou é o `salt_err_in` (desvio de especificação, sem classe D/M/C/E).

| Métrica | Valor | Referência | Critério | Passou | Classe | Nota |
|---|---|---|---|---|---|---|
| `vf_code_spec_brine_S1_N800` | 0.0077508 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2) | **não** | D | velocidade RH 0.72969 v; inclinacao local em 0,2-0,4L / 0,4-0,6L / 0,6-0,8L: +3.590 / +0.227 / +0.0060 %. Pre-assintotico (transitorio de formacao da onda em L = 10): a amplitude depende de dx, de tau e de L e NAO esta convergida em malha a N = 800 (vf_malha_estendida_*: N = 100 ... +1.687, +1.196, +0.948, +0.775, +0.686, +0.637 %); a velocidade assintotica e a RH (diagnostico L = 40) |
| `vf_code_dev_brine_S1_N800` | 5.977e-05 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L) | sim | none | diagnostico acrescentado pelo executor (nao e criterio da matriz, que fixa 0,2L-0,8L); a escolha de 0,6-0,8L nao tem registro anterior aos resultados |
| `vf_code_spec_fresh_S1_N800` | 0.028607 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,2L-0,8L, tau = 0,2) | **não** | D | velocidade RH 0.82772 v; inclinacao local em 0,2-0,4L / 0,4-0,6L / 0,6-0,8L: +7.732 / +2.193 / +0.4278 %. Pre-assintotico (transitorio de formacao da onda em L = 10): a amplitude depende de dx, de tau e de L e NAO esta convergida em malha a N = 800 (vf_malha_estendida_*: N = 100 ... +4.036, +3.117, +2.881, +2.861, +2.765, +2.615 %); a velocidade assintotica e a RH (diagnostico L = 40) |
| `vf_code_dev_fresh_S1_N800` | 0.004278 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela da onda desenvolvida, 0,6L-0,8L) | sim | none | diagnostico acrescentado pelo executor (nao e criterio da matriz, que fixa 0,2L-0,8L); a escolha de 0,6-0,8L nao tem registro anterior aos resultados |
| `vf_code_dev_max_todas_N800` | 0.026598 | 0 | max abs(vf_code) (janela 0,6-0,8L) sobre as 20 rodadas de 800 celulas, tau = 0,2 | **não** | D | pior caso: S0_B5c_LS1_N800_tau0.2; rodadas acima de 0,5 %: S0_B5b_n4p0_N800_tau0.2 (-0.53 %), S0_B5c_LS1_N800_tau0.2 (+2.66 %) |
| `vf_code_dev_diagL40_S0_brine_LS0` | -2.946e-09 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: -0.016 % (janela 0,6-0,8L), +0.699 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0000 % |
| `vf_code_dev_diagL40_S0_brine_LS1` | 3.275e-07 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +0.469 % (janela 0,6-0,8L), +2.970 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0107 % |
| `vf_code_dev_diagL40_S0_brine_n4p0` | -1.338e-07 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: -0.533 % (janela 0,6-0,8L), -0.008 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: -0.0000 % |
| `vf_code_dev_diagL40_S0_fresh_LS0` | 3.587e-07 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +0.374 % (janela 0,6-0,8L), +2.991 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0087 % |
| `vf_code_dev_diagL40_S0_fresh_LS1` | 3.462e-04 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +2.660 % (janela 0,6-0,8L), +5.099 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.2380 % |
| `vf_code_dev_diagL40_S0_fresh_n1p6029` | 4.622e-08 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +0.106 % (janela 0,6-0,8L), +2.032 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0016 % |
| `vf_code_dev_diagL40_S1_brine_LS0` | 9.422e-11 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: -0.054 % (janela 0,6-0,8L), +0.129 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0000 % |
| `vf_code_dev_diagL40_S1_brine_LS1` | 4.281e-09 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +0.006 % (janela 0,6-0,8L), +0.775 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0000 % |
| `vf_code_dev_diagL40_S1_fresh_LS0` | -1.675e-08 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: -0.006 % (janela 0,6-0,8L), +0.572 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0000 % |
| `vf_code_dev_diagL40_S1_fresh_LS1` | 3.048e-07 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +0.428 % (janela 0,6-0,8L), +2.861 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0103 % |
| `vf_code_dev_diagL40_S1_fresh_n1p6029` | 7.593e-08 | 0 | abs(v_med/v_RH - 1) <= 0,5 % (janela 0,6-0,8L) em dominio 4x maior (L = 40, dx = 0,025), diagnostico do transitorio | sim | none | mesmo caso em L=10, N=800: +0.118 % (janela 0,6-0,8L), +1.964 % (janela 0,2-0,8L); em L=40 janela 0,2-0,8L: +0.0020 % |
| `vf_code_spec_max_todas_N800` | 0.05099 | 0 | max abs(vf_code) (janela 0,2-0,8L) sobre as 20 rodadas de 800 celulas, tau = 0,2 | **não** | D | pior caso: S0_B5c_LS1_N800_tau0.2; rodadas acima de 0,5 %: 11 de 20, das quais 9 tem diagnostico L = 40 e 9 delas o cumprem na mesma janela; a classe D das demais e extrapolacao do mesmo mecanismo (sem diagnostico proprio) |
| `vf_indep_tau_spec_brine` | 0.0077305 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,2-0,8L) | **não** | D | vf_code por tau: +0.7751 %; +0.0005 %; +0.0000 % |
| `vf_indep_tau_dev_brine` | 5.980e-05 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,6-0,8L) | sim | none | vf_code por tau: +0.0060 %; -0.0000 %; +0.0001 % |
| `vf_indep_tau_spec_fresh` | 0.028278 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,2-0,8L) | **não** | D | vf_code por tau: +2.8607 %; +0.0363 %; +0.0055 % |
| `vf_indep_tau_dev_fresh` | 0.0042695 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,6-0,8L) | sim | none | vf_code por tau: +0.4278 %; +0.0014 %; +0.0002 % |
| `vf_malha_estendida_spec_brine_S1` | 0.010397 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,2-0,8L), constantes S1, carga LS1, tau = 0,2, L = 10 | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200): +1.687 %; +1.196 %; +0.948 %; +0.775 %; +0.686 %; +0.637 %. Variacao a cada duplicacao de N (pontos percentuais): -0.491, -0.249, -0.173, -0.089, -0.049. Ordem observada nos tres niveis mais finos (de |vf_code|): 0.85 |
| `vf_malha_estendida_dev_brine_S1` | 0.0020543 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,6-0,8L), constantes S1, carga LS1, tau = 0,2, L = 10; diagnostico (janela fora da matriz) | sim | none | vf_code por N (100, 200, 400, 800, 1600, 3200): +0.210 %; +0.072 %; +0.017 %; +0.006 %; +0.004 %; +0.004 %. Variacao a cada duplicacao de N (pontos percentuais): -0.138, -0.054, -0.011, -0.002, -0.000. Ordem observada nos tres niveis mais finos (de |vf_code|): 1.91 |
| `vf_malha_estendida_spec_fresh_S1` | 0.015246 | 0 | (max-min)/media de v_f/v para N = 100-6400 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,2-0,8L), constantes S1, carga LS1, tau = 0,2, L = 10 | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200, 6400): +4.036 %; +3.117 %; +2.881 %; +2.861 %; +2.765 %; +2.615 %; +2.466 %. Variacao a cada duplicacao de N (pontos percentuais): -0.919, -0.235, -0.021, -0.096, -0.150, -0.149. Ordem observada nos tres niveis mais finos (de |vf_code|): 0.01 |
| `vf_malha_estendida_dev_fresh_S1` | 0.013258 | 0 | (max-min)/media de v_f/v para N = 100-6400 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,6-0,8L), constantes S1, carga LS1, tau = 0,2, L = 10; diagnostico (janela fora da matriz) | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200, 6400): +1.413 %; +0.929 %; +0.688 %; +0.428 %; +0.204 %; +0.111 %; +0.080 %. Variacao a cada duplicacao de N (pontos percentuais): -0.485, -0.241, -0.260, -0.224, -0.093, -0.031. Ordem observada nos tres niveis mais finos (de |vf_code|): 1.60 |
| `vf_malha_estendida_spec_brine_S0` | 0.015004 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,2-0,8L), constantes S0, carga LS1, tau = 0,2, L = 10 | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200): +4.282 %; +3.295 %; +3.018 %; +2.970 %; +2.875 %; +2.734 %. Variacao a cada duplicacao de N (pontos percentuais): -0.987, -0.276, -0.048, -0.095, -0.141. Ordem observada nos tres niveis mais finos (de |vf_code|): -0.57 |
| `vf_malha_estendida_dev_brine_S0` | 0.01312 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,6-0,8L), constantes S0, carga LS1, tau = 0,2, L = 10; diagnostico (janela fora da matriz) | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200): +1.476 %; +0.965 %; +0.719 %; +0.469 %; +0.250 %; +0.156 %. Variacao a cada duplicacao de N (pontos percentuais): -0.512, -0.245, -0.250, -0.219, -0.095. Ordem observada nos tres niveis mais finos (de |vf_code|): 1.21 |
| `vf_malha_estendida_spec_fresh_S0` | 0.029358 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,2-0,8L), constantes S0, carga LS1, tau = 0,2, L = 10 | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200): +8.138 %; +5.770 %; +5.027 %; +5.099 %; +5.591 %; +6.238 %. Variacao a cada duplicacao de N (pontos percentuais): -2.368, -0.744, +0.072, +0.493, +0.646. Ordem observada nos tres niveis mais finos (de |vf_code|): -0.39 |
| `vf_malha_estendida_dev_fresh_S0` | 0.015518 | 0 | (max-min)/media de v_f/v para N = 100-3200 (extensao da matriz, que fixa 100-800) <= 0,5 % (janela 0,6-0,8L), constantes S0, carga LS1, tau = 0,2, L = 10; diagnostico (janela fora da matriz) | **não** | D | vf_code por N (100, 200, 400, 800, 1600, 3200): +4.103 %; +2.845 %; +2.504 %; +2.660 %; +2.977 %; +3.226 %. Variacao a cada duplicacao de N (pontos percentuais): -1.259, -0.341, +0.156, +0.317, +0.249. Ordem observada nos tres niveis mais finos (de |vf_code|): 0.35 |
| `invariancia_escala_tau_L_brine` | 0 | 0 | max abs(x_f(t) com tau = 0,05, L = 10 dividido por 4 - x_f(t/4) com tau = 0,0125, L = 2,5) <= 1e-6 (mesmo N, S1, LS1): invariancia de escala (x, t, tau) -> (x, t, tau)/4 | sim | none | max |t/4 - t'| = 0.0e+00; largura 4.000000 e offset 4.000000 em razao (esperado 4). Consequencia: variar tau e variar L/(v_f tau) a dx/(v_f tau) fixo sao a mesma familia; a queda do erro com tau nao e evidencia independente da queda com L |
| `invariancia_escala_tau_L_fresh` | 0 | 0 | max abs(x_f(t) com tau = 0,05, L = 10 dividido por 4 - x_f(t/4) com tau = 0,0125, L = 2,5) <= 1e-6 (mesmo N, S1, LS1): invariancia de escala (x, t, tau) -> (x, t, tau)/4 | sim | none | max |t/4 - t'| = 0.0e+00; largura 4.000000 e offset 4.000000 em razao (esperado 4). Consequencia: variar tau e variar L/(v_f tau) a dx/(v_f tau) fixo sao a mesma familia; a queda do erro com tau nao e evidencia independente da queda com L |
| `forma_L10_vs_L40_S1_fresh` | -0.0029146 | 0 | registrado: largura 10-90 % no perfil em x_f = 0,7 L, L = 40 (x_f = 28) contra L = 10 (x_f = 7), mesmo dx e tau = 0,2; o perfil de L = 10 ainda nao e o da onda desenvolvida | registrado | none | largura 1.3536 (L=10) contra 1.3496 (L=40); offset +0.13678 contra +0.13438 (-1.75 %); onda progressiva 1.2595 e +0.14959 |
| `forma_L10_vs_L40_S1_brine` | -3.153e-05 | 0 | registrado: largura 10-90 % no perfil em x_f = 0,7 L, L = 40 (x_f = 28) contra L = 10 (x_f = 7), mesmo dx e tau = 0,2; o perfil de L = 10 ainda nao e o da onda desenvolvida | registrado | none | largura 1.2905 (L=10) contra 1.2905 (L=40); offset +0.09052 contra +0.09036 (-0.18 %); onda progressiva 1.2064 e +0.10558 |
| `forma_L10_vs_L40_S0_brine` | -0.0024053 | 0 | registrado: largura 10-90 % no perfil em x_f = 0,7 L, L = 40 (x_f = 28) contra L = 10 (x_f = 7), mesmo dx e tau = 0,2; o perfil de L = 10 ainda nao e o da onda desenvolvida | registrado | none | largura 1.3824 (L=10) contra 1.3790 (L=40); offset +0.12975 contra +0.12659 (-2.44 %); onda progressiva 1.2804 e +0.14430 |
| `forma_L10_vs_L40_S0_fresh` | -0.013813 | 0 | registrado: largura 10-90 % no perfil em x_f = 0,7 L, L = 40 (x_f = 28) contra L = 10 (x_f = 7), mesmo dx e tau = 0,2; o perfil de L = 10 ainda nao e o da onda desenvolvida | registrado | none | largura 1.4553 (L=10) contra 1.4352 (L=40); offset +0.16801 contra +0.15872 (-5.53 %); onda progressiva 1.3394 e +0.17556 |
| `vf_indep_malha_spec_brine` | 0.0090146 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,2-0,8L) | **não** | D | vf_code por N: +1.687 %; +1.196 %; +0.948 %; +0.775 % |
| `vf_indep_malha_dev_brine` | 0.0020346 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,6-0,8L) | sim | none | vf_code por N: +0.210 %; +0.072 %; +0.017 %; +0.006 %; diagnostico acrescentado (janela fora da matriz) |
| `largura_ordem_dx_brine` | 0.85263 | 1 | ordem observada da largura 10-90 % em dx (N = 200, 400, 800) na faixa bilateral 0,7-1,3 (fixada a priori) | sim | none | larguras (N=100,200,400,800) = 1.4858, 1.3626, 1.2905, 1.2506; ordem (100,200,400) = 0.774; Da_dis = 0.150, 0.075, 0.037, 0.019 |
| `largura_vs_onda_progressiva_brine` | -0.0043834 | 0 | largura 10-90 % extrapolada (Richardson, ordem observada, N = 200, 400, 800) contra a onda progressiva analitica do modelo continuo, tolerancia 5 % (fixada na revisao r1) | sim | none | onda progressiva 1.2064 (= 2.48 v_f tau = 1.81 v tau); extrapolada 1.2011; N=800 medida 1.2506 (+3.7 %); comprimentos: cauda v_f tau = 0.4865, cabeca lambda = 0.2412; a referencia alpha_num + v tau = 0.6792 da matriz nao e a largura da onda (registrada, ver LEIAME) |
| `largura_vs_onda_progressiva_tau0p0125_brine` | -0.0044842 | 0 | idem com tau = 0,0125, L = 2,5 (extrapolacao com os tres niveis mais finos, N = 800, 1600, 3200; dx/(v_f tau) = 0,25; 0,125; 0,0625) e ordem em 0,7-1,3 | sim | none | onda progressiva 0.07540; extrapolada 0.07506; medidas 0.08515, 0.08066, 0.07816; ordem 0.851 |
| `largura_vs_alpha_mais_vtau_brine` | 1.2506 | 0.67917 | registrado (referencia da matriz, nao e a largura da onda): largura 10-90 % contra alpha_num + v tau (v = u/phi0, Cr = 1) | registrado | none | alpha_num = 0.0125; v tau = 0.6667; v_f tau = 0.4865; onda progressiva = 1.2064 |
| `vf_indep_malha_spec_fresh` | 0.011384 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,2-0,8L) | **não** | D | vf_code por N: +4.036 %; +3.117 %; +2.881 %; +2.861 % |
| `vf_indep_malha_dev_fresh` | 0.0097724 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,6-0,8L) | **não** | D | vf_code por N: +1.413 %; +0.929 %; +0.688 %; +0.428 %; diagnostico acrescentado (janela fora da matriz) |
| `largura_ordem_dx_fresh` | 0.82281 | 1 | ordem observada da largura 10-90 % em dx (N = 200, 400, 800) na faixa bilateral 0,7-1,3 (fixada a priori) | sim | none | larguras (N=100,200,400,800) = 1.5624, 1.4304, 1.3536, 1.3101; ordem (100,200,400) = 0.778; Da_dis = 0.150, 0.075, 0.037, 0.019 |
| `largura_vs_onda_progressiva_fresh` | -0.0047428 | 0 | largura 10-90 % extrapolada (Richardson, ordem observada, N = 200, 400, 800) contra a onda progressiva analitica do modelo continuo, tolerancia 5 % (fixada na revisao r1) | sim | none | onda progressiva 1.2595 (= 2.28 v_f tau = 1.89 v tau); extrapolada 1.2535; N=800 medida 1.3101 (+4.0 %); comprimentos: cauda v_f tau = 0.5518, cabeca lambda = 0.1644; a referencia alpha_num + v tau = 0.6792 da matriz nao e a largura da onda (registrada, ver LEIAME) |
| `largura_vs_onda_progressiva_tau0p0125_fresh` | -0.004616 | 0 | idem com tau = 0,0125, L = 2,5 (extrapolacao com os tres niveis mais finos, N = 800, 1600, 3200; dx/(v_f tau) = 0,25; 0,125; 0,0625) e ordem em 0,7-1,3 | sim | none | onda progressiva 0.07872; extrapolada 0.07836; medidas 0.08902, 0.08435, 0.08173; ordem 0.831 |
| `largura_vs_alpha_mais_vtau_fresh` | 1.3101 | 0.67917 | registrado (referencia da matriz, nao e a largura da onda): largura 10-90 % contra alpha_num + v tau (v = u/phi0, Cr = 1) | registrado | none | alpha_num = 0.0125; v tau = 0.6667; v_f tau = 0.5518; onda progressiva = 1.2595 |
| `vf_indep_malha_spec_brine_S0` | 0.012688 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,2-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por N: +4.282 %; +3.295 %; +3.018 %; +2.970 % |
| `vf_indep_tau_spec_brine_S0` | 0.029349 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,2-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por tau: +2.9701 %; +0.0373 %; +0.0057 % |
| `vf_indep_malha_dev_brine_S0` | 0.0099845 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,6-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por N: +1.476 %; +0.965 %; +0.719 %; +0.469 % |
| `vf_indep_tau_dev_brine_S0` | 0.00468 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,6-0,8L), constantes S0, carga LS1 | sim | none | vf_code por tau: +0.4689 %; +0.0015 %; +0.0002 % |
| `vf_indep_malha_spec_fresh_S0` | 0.029349 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,2-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por N: +8.138 %; +5.770 %; +5.027 %; +5.099 % |
| `vf_indep_tau_spec_fresh_S0` | 0.048634 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,2-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por tau: +5.0990 %; +0.3824 %; +0.1443 % |
| `vf_indep_malha_dev_fresh_S0` | 0.015522 | 0 | (max-min)/media de v_f/v para N = 100-800 <= 0,5 % (janela 0,6-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por N: +4.103 %; +2.845 %; +2.504 %; +2.660 % |
| `vf_indep_tau_dev_fresh_S0` | 0.025895 | 0 | (max-min)/media de v_f/v para tau = 0,2; 0,05; 0,0125 <= 0,5 % (janela 0,6-0,8L), constantes S0, carga LS1 | **não** | D | vf_code por tau: +2.6598 %; +0.1061 %; +0.0460 % |
| `offset_ordem_tau_brine` | [1.1619, 1.6879] | 1 | ordem observada de abs(offset) em tau a N = 800 (0,2 -> 0,05 -> 0,0125), ambas na faixa bilateral 0,7-1,3 (faixa fixada a priori, restaurada na revisao r1) | **não** | D | offset (x_meia - x_massa) = 0.09750, 0.01947, 0.00188; offset da onda progressiva = 0.10558, 0.02640, 0.00660 (proporcional a tau); medido/onda = 0.923, 0.738, 0.284; Da_dis (dx/(v_f tau)) = 0.026, 0.103, 0.411: a ordem superlinear vem da perda de resolucao em tau pequeno (N fixo), nao da fisica |
| `offset_vs_onda_progressiva_tau0p2_brine` | 0.020839 | 0 | offset extrapolado (Richardson, tau = 0,2, L = 10, N = 200, 400, 800) contra o offset da onda progressiva, tolerancia 5 % (fixada na revisao r1), com ordem em dx na faixa 0,7-1,3 | sim | none | onda progressiva +0.10558; extrapolado +0.10778; medidos +0.05845, +0.07881, +0.09052, +0.09750; ordem 0.747; medido/onda no nivel mais fino 0.923 |
| `offset_vs_onda_progressiva_tau0p0125_brine` | 0.011774 | 0 | offset extrapolado (Richardson, tau = 0,0125, L = 2,5, N = 800, 1600, 3200 (nivel 400 so registrado)) contra o offset da onda progressiva, tolerancia 5 % (fixada na revisao r1), com ordem em dx na faixa 0,7-1,3 | sim | none | onda progressiva +0.00660; extrapolado +0.00668; medidos +0.00364, +0.00487, +0.00565, +0.00609; ordem 0.813; medido/onda no nivel mais fino 0.923 |
| `offset_ordem_tau_fresh` | [1.1085, 1.4092] | 1 | ordem observada de abs(offset) em tau a N = 800 (0,2 -> 0,05 -> 0,0125), ambas na faixa bilateral 0,7-1,3 (faixa fixada a priori, restaurada na revisao r1) | **não** | D | offset (x_meia - x_massa) = 0.14286, 0.03073, 0.00436; offset da onda progressiva = 0.14959, 0.03740, 0.00935 (proporcional a tau); medido/onda = 0.955, 0.822, 0.466; Da_dis (dx/(v_f tau)) = 0.023, 0.091, 0.362: a ordem superlinear vem da perda de resolucao em tau pequeno (N fixo), nao da fisica |
| `offset_vs_onda_progressiva_tau0p2_fresh` | 0.011688 | 0 | offset extrapolado (Richardson, tau = 0,2, L = 10, N = 200, 400, 800) contra o offset da onda progressiva, tolerancia 5 % (fixada na revisao r1), com ordem em dx na faixa 0,7-1,3 | sim | none | onda progressiva +0.14959; extrapolado +0.15134; medidos +0.11071, +0.12634, +0.13678, +0.14286; ordem 0.780; medido/onda no nivel mais fino 0.955 |
| `offset_vs_onda_progressiva_tau0p0125_fresh` | 0.0055813 | 0 | offset extrapolado (Richardson, tau = 0,0125, L = 2,5, N = 800, 1600, 3200 (nivel 400 so registrado)) contra o offset da onda progressiva, tolerancia 5 % (fixada na revisao r1), com ordem em dx na faixa 0,7-1,3 | sim | none | onda progressiva +0.00935; extrapolado +0.00940; medidos +0.00669, +0.00768, +0.00840, +0.00882; ordem 0.778; medido/onda no nivel mais fino 0.943 |
| `offset_colapso_Da_brine` | 0.01173 | 0 | registrado: maxima dispersao relativa de offset/offset_onda entre rodadas com o mesmo dx/(v_f tau) e tau, L e N diferentes (invariancia de escala) | registrado | none | grupos (Da, medido/onda): 0.0257, 0.9231; 0.0257, 0.9235 | 0.0514, 0.8559; 0.0514, 0.8574 | 0.1028, 0.7378; 0.1028, 0.7378; 0.1028, 0.7465 | 0.2056, 0.5519; 0.2056, 0.5536 |
| `offset_colapso_Da_fresh` | 0.033601 | 0 | registrado: maxima dispersao relativa de offset/offset_onda entre rodadas com o mesmo dx/(v_f tau) e tau, L e N diferentes (invariancia de escala) | registrado | none | grupos (Da, medido/onda): 0.0227, 0.9431; 0.0227, 0.9550 | 0.0453, 0.8984; 0.0453, 0.9144 | 0.0906, 0.8217; 0.0906, 0.8217; 0.0906, 0.8446 | 0.1812, 0.7156; 0.1812, 0.7401 |
| `dt_meio_velocidade_brine` | 9.445e-04 | 0 | abs(v(dt/2)/v(dt) - 1) <= 0,5 % nas duas janelas (N = 400) | sim | none | janela dev 0.0089 %; janela spec 0.0945 %; largura 1.2905 -> 1.2725; offset 0.0905 -> 0.0914 |
| `dt_meio_velocidade_fresh` | 0.0011927 | 0 | abs(v(dt/2)/v(dt) - 1) <= 0,5 % nas duas janelas (N = 400) | sim | none | janela dev 0.1193 %; janela spec 0.0391 %; largura 1.3536 -> 1.3315; offset 0.1368 -> 0.1378 |
| `salt_err_in_max` | -1.495e-11 | 0 | max abs(salt_err_in) <= 1e-12 sobre todas as rodadas (balances_with_inflow); criterio da matriz mantido e reprovado | **não** | S | pior caso S1_B5c_LS1_N100_tau0.2; 51 de 70 rodadas acima do limite. Desvio de especificacao, nao classe D/M/C/E: o criterio de 1e-12 e mais estrito que o criterio de parada do Newton do pacote (snes_atol = 1e-11, residuo absoluto), e o erro nao e monotono em N (S1/salmoura, N = 100-800: -9.9e-12, -1.5e-12, 8.6e-13, 2.8e-12); nao foi testado com snes_atol menor porque isso exigiria alterar o resolvedor do pacote alem de P1/P2 Decisao do autor D3 (13/10/2026): classe S (solver, tolerancia da iteracao nao linear); era none. Evidencia demonstrada: auditoria r3, secao 7: com setTolerances(1e-14, 1e-15) o salt_err_in cai de 1,5e-11 a 2,1e-16. Uma reprovacao S nao reprova o teste para a regra 2.7. |
| `n_cuts_total` | 0 | 0 | n_cuts == 0 em todas as rodadas (dt fixo) | sim | none |  |
| `invariantes_Y_A_Sa` | 2.644e-16 | 0 | Y <= c_s, A = 0, Sa >= 0 (sem sobre-oscilacao) em todas as rodadas, tolerancia 1e-9 | sim | none | max(Y - c_s) = 8.33e-17; max A = 2.64e-16; max(-Sa) = 0.00e+00 (cada um sobre todas as rodadas) |
| `phreeqc_discretude_shift` | 0.90611 | 1 | max abs(x_f(PHREEQC) - x_f(analitico)) < 1 celula (todos os casos sem CO2, N = 20, 40, 80) | sim | none | 44 corridas; pior v05_B5c_50C_nmS0LS1_N40.pqi |
| `phreeqc_inclinacao_N160` | 2.569e-04 | 0 | abs(v_f/v medido (ajuste 0,2-0,8N) / analitico - 1) <= 0,5 % em N = 160 (extensao da matriz) | sim | none | maximo sobre os casos, ajuste com os pontos de borda 0,2N e 0,8N: N=20 1.46 %, N=40 0.49 %, N=80 0.16 %, N=160 0.026 %; sem os pontos de borda: N=20 3.417 %, N=40 0.341 %, N=80 0.172 %, N=160 0.023 % (a escada do PHREEQC tem pontos exatamente em 0,2N e 0,8N; a inclinacao depende de incluir ou nao esses pontos; a referencia usada nas comparacoes e a analitica) |
| `ponte_bateria60C_B5b` | 0.51659 | 0.51659 | v_f/v analitico local (pitzer 3.8.6, 60 C, 148,04 atm, n = 4) dentro de 5e-4 do valor da bateria (M2) | sim | none | diferenca +5.70e-06; m_sat = 6.2746; inclinacao medida 0.52627; desvio max. de posicao 0.502 celula |
| `ponte_bateria60C_B5c` | 0.61031 | 0.61031 | v_f/v analitico local (pitzer 3.8.6, 60 C, 148,04 atm, n = 4) dentro de 5e-4 do valor da bateria (M2) | sim | none | diferenca +1.91e-06; m_sat = 6.2746; inclinacao medida 0.62645; desvio max. de posicao 0.484 celula |
| `sens_CO2g_B5b_nS1fis` | -0.010322 | - | registrado: efeito de CO2(g) (2,176091 log10 atm) em v_f/v do PHREEQC | registrado | none | v_f/v 0.70118 -> 0.69394; m_sat 6.3179 -> 6.1911 |
| `sens_CO2g_B5b_n4p0` | -0.017671 | - | registrado: efeito de CO2(g) (2,176091 log10 atm) em v_f/v do PHREEQC | registrado | none | v_f/v 0.48461 -> 0.47605; m_sat 6.3179 -> 6.1911 |
| `sens_CO2g_B5c_nS1fis` | -0.0041304 | - | registrado: efeito de CO2(g) (2,176091 log10 atm) em v_f/v do PHREEQC | registrado | none | v_f/v 0.79761 -> 0.79432; m_sat 6.3179 -> 6.1911 |
| `sens_CO2g_B5c_n4p0` | -0.0078827 | - | registrado: efeito de CO2(g) (2,176091 log10 atm) em v_f/v do PHREEQC | registrado | none | v_f/v 0.61229 -> 0.60746; m_sat 6.3179 -> 6.1911 |
| `rel_P_max_spec` | 0.05099 | 0 | max abs(rel_P) <= 1 % sobre 20 casos de modo casado (janela 0,2-0,8L) | **não** | D | pior caso S0_B5c_LS1_N800_tau0.2 (i_n_casado); casos acima de 1 %: 6 de 20; diagnostico L = 40 (janela 0,2-0,8L) cumpre 1 % em 6 dessas 6 |
| `rel_P_max_dev` | 0.026598 | 0 | diagnostico (janela fora da matriz); max abs(rel_P) <= 1 % sobre 20 casos de modo casado (janela 0,6-0,8L) | **não** | D | pior caso S0_B5c_LS1_N800_tau0.2 (i_n_casado); casos acima de 1 %: 1 de 20; diagnostico L = 40 (janela 0,2-0,8L) cumpre 1 % em 1 dessas 1 |
| `rel_P_max_spec_n_PHREEQC` | 0.020324 | 0 | max abs(rel_P) <= 1 % nos 12 casos de modo casado com n da lista do PHREEQC (1,6029; 3,324; 4,0), janela da matriz 0,2-0,8L | **não** | D | pior caso S0_B5c_n1p6029_N800_tau0.2; acima de 1 %: 2 de 12 (S0_B5c_n1p6029_N800_tau0.2 +2.03 % (L=40: +0.002 %), S1_B5c_n1p6029_N800_tau0.2 +1.96 % (L=40: +0.002 %)) |
| `rel_P_max_dev_n_PHREEQC` | -0.0053295 | 0 | max abs(rel_P) <= 1 % nos 12 casos de modo casado com n da lista do PHREEQC (1,6029; 3,324; 4,0), janela 0,6-0,8L, diagnostico | sim | none | pior caso S0_B5b_n4p0_N800_tau0.2; acima de 1 %: 0 de 12 |
| `rel_P_diagL40_S0_brine_n4p0` | -1.319e-08 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: -0.01 % (janela 0,2-0,8L), -0.53 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0000 % |
| `rel_P_diagL40_S0_fresh_n1p6029` | 1.593e-05 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +2.03 % (janela 0,2-0,8L), +0.11 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `rel_P_diagL40_S1_fresh_n1p6029` | 1.960e-05 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +1.96 % (janela 0,2-0,8L), +0.12 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `rel_P_diagL40_S0_brine_LS0` | 1.951e-07 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +0.70 % (janela 0,2-0,8L), -0.02 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0000 % |
| `rel_P_diagL40_S0_brine_LS1` | 1.074e-04 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +2.97 % (janela 0,2-0,8L), +0.47 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `rel_P_diagL40_S0_fresh_LS0` | 8.687e-05 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +2.99 % (janela 0,2-0,8L), +0.37 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `rel_P_diagL40_S0_fresh_LS1` | 0.0023797 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +5.10 % (janela 0,2-0,8L), +2.66 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0346 % |
| `rel_P_diagL40_S1_brine_LS0` | 7.561e-10 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +0.13 % (janela 0,2-0,8L), -0.05 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `rel_P_diagL40_S1_brine_LS1` | 3.401e-07 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +0.78 % (janela 0,2-0,8L), +0.01 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `rel_P_diagL40_S1_fresh_LS0` | 1.035e-07 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +0.57 % (janela 0,2-0,8L), -0.01 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0000 % |
| `rel_P_diagL40_S1_fresh_LS1` | 1.026e-04 | 0 | abs(rel_P) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); diagnostico do transitorio | sim | none | em L=10: +2.86 % (janela 0,2-0,8L), +0.43 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `delta_estr_max_S1` | -0.16143 | 0 | max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto S1, 2 influentes x 2 cargas, janela 0,2-0,8L) | **não** | D | B5b/LS0: -0.304 % (L=40: -0.000 %); B5b/LS1: -2.845 % (L=40: -0.000 %); B5c/LS0: -1.938 % (L=40: -0.000 %); B5c/LS1: -16.143 % (L=40: -0.060 %) |
| `delta_estr_dev_max_S1` | -0.024726 | 0 | diagnostico (janela fora da matriz); max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto S1, 2 influentes x 2 cargas, janela 0,6-0,8L) | **não** | D | B5b/LS0: +0.126 % (L=40: -0.000 %); B5b/LS1: -0.022 % (L=40: -0.000 %); B5c/LS0: +0.021 % (L=40: -0.000 %); B5c/LS1: -2.473 % (L=40: -0.060 %) |
| `delta_estr_max_S0` | -0.51753 | 0 | max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto S0, 2 influentes x 2 cargas, janela 0,2-0,8L) | **não** | D | B5b/LS0: -2.376 % (L=40: -0.000 %); B5b/LS1: -16.827 % (L=40: -0.063 %); B5c/LS0: -16.971 % (L=40: -0.051 %); B5c/LS1: -51.753 % (L=40: -2.532 %) |
| `delta_estr_dev_max_S0` | -0.27637 | 0 | diagnostico (janela fora da matriz); max abs(razao G medida / produto estrutural previsto - 1) <= 1 % (conjunto S0, 2 influentes x 2 cargas, janela 0,6-0,8L) | **não** | D | B5b/LS0: +0.054 % (L=40: -0.000 %); B5b/LS1: -2.723 % (L=40: -0.063 %); B5c/LS0: -2.180 % (L=40: -0.051 %); B5c/LS1: -27.637 % (L=40: -2.532 %) |
| `delta_estr_diagL40_S0_brine_LS0` | -6.690e-07 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -2.38 % (janela 0,2-0,8L), +0.05 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `delta_estr_diagL40_S0_brine_LS1` | -6.265e-04 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -16.83 % (janela 0,2-0,8L), -2.72 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0002 % |
| `delta_estr_diagL40_S0_fresh_LS0` | -5.076e-04 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -16.97 % (janela 0,2-0,8L), -2.18 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0002 % |
| `delta_estr_diagL40_S0_fresh_LS1` | -0.025324 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | **não** | D | em L=10: -51.75 % (janela 0,2-0,8L), -27.64 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.3692 % |
| `delta_estr_diagL40_S1_brine_LS0` | -1.122e-09 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -0.30 % (janela 0,2-0,8L), +0.13 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0000 % |
| `delta_estr_diagL40_S1_brine_LS1` | -1.255e-06 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -2.85 % (janela 0,2-0,8L), -0.02 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0000 % |
| `delta_estr_diagL40_S1_fresh_LS0` | -3.532e-07 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -1.94 % (janela 0,2-0,8L), +0.02 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: +0.0000 % |
| `delta_estr_diagL40_S1_fresh_LS1` | -5.956e-04 | 0 | abs(razao G medida / produto previsto - 1) <= 1 % com a velocidade do dominio L = 40 (janela 0,2-0,8L); se falha, a classe segue |vf_code| em L = 40 (G amplifica o erro de velocidade) | sim | none | em L=10: -16.14 % (janela 0,2-0,8L), -2.47 % (janela 0,6-0,8L); em L=40 janela 0,6-0,8L: -0.0002 % |
| `desvio_fisico_S0_brine_LS0` | 0.34257 | 0.33325 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | C | v_f/v sf 0.7127 (RH 0.7078); excesso sobre a previsao +0.93 pontos percentuais; fatores poro ocupado 0.9275 x poro liberado 0.7400 x base de volume 0.6808 = 0.4672; v_f/v PQ 0.5308; n = 3.3240; com a velocidade de L=40 (janela 0,2-0,8L): +33.325 % |
| `desvio_fisico_dev_S0_brine_LS0` | 0.33304 | 0.33325 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | C | v_f/v sf 0.7076 (RH 0.7078); fatores poro ocupado 0.9275 x poro liberado 0.7400 x base de volume 0.6808 = 0.4672; v_f/v PQ 0.5308; n = 3.3240 |
| `desvio_fisico_S0_brine_LS1` | 0.21679 | 0.18169 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | C | v_f/v sf 0.8532 (RH 0.8286); excesso sobre a previsao +3.51 pontos percentuais; fatores poro ocupado 0.9637 x poro liberado 0.7400 x base de volume 0.6808 = 0.4855; v_f/v PQ 0.7012; n = 1.6029; com a velocidade de L=40 (janela 0,2-0,8L): +18.182 % |
| `desvio_fisico_dev_S0_brine_LS1` | 0.18723 | 0.18169 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | C | v_f/v sf 0.8325 (RH 0.8286); fatores poro ocupado 0.9637 x poro liberado 0.7400 x base de volume 0.6808 = 0.4855; v_f/v PQ 0.7012; n = 1.6029 |
| `desvio_fisico_S0_fresh_LS0` | 0.30286 | 0.26503 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | C | v_f/v sf 0.8537 (RH 0.8289); excesso sobre a previsao +3.78 pontos percentuais; fatores poro ocupado 0.9275 x poro liberado 0.7400 x base de volume 0.5717 = 0.3924; v_f/v PQ 0.6552; n = 3.3240; com a velocidade de L=40 (janela 0,2-0,8L): +26.514 % |
| `desvio_fisico_dev_S0_fresh_LS0` | 0.26976 | 0.26503 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | C | v_f/v sf 0.8320 (RH 0.8289); fatores poro ocupado 0.9275 x poro liberado 0.7400 x base de volume 0.5717 = 0.3924; v_f/v PQ 0.6552; n = 3.3240 |
| `desvio_fisico_S0_fresh_LS1` | 0.19414 | 0.13621 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | C | v_f/v sf 0.9525 (RH 0.9063); excesso sobre a previsao +5.79 pontos percentuais; fatores poro ocupado 0.9637 x poro liberado 0.7400 x base de volume 0.5717 = 0.4077; v_f/v PQ 0.7976; n = 1.6029; com a velocidade de L=40 (janela 0,2-0,8L): +13.891 % |
| `desvio_fisico_dev_S0_fresh_LS1` | 0.16643 | 0.13621 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | C | v_f/v sf 0.9304 (RH 0.9063); fatores poro ocupado 0.9637 x poro liberado 0.7400 x base de volume 0.5717 = 0.4077; v_f/v PQ 0.7976; n = 1.6029 |
| `desvio_fisico_S1_brine_LS0` | 0.084431 | 0.083031 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | E | v_f/v sf 0.5757 (RH 0.5749); excesso sobre a previsao +0.14 pontos percentuais; fatores poro ocupado 0.9275 x poro liberado 0.8513 x base de volume 1.0595 = 0.8366; v_f/v PQ 0.5308; n = 3.3240; com a velocidade de L=40 (janela 0,2-0,8L): +8.303 % |
| `desvio_fisico_dev_S1_brine_LS0` | 0.082451 | 0.083031 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | E | v_f/v sf 0.5746 (RH 0.5749); fatores poro ocupado 0.9275 x poro liberado 0.8513 x base de volume 1.0595 = 0.8366; v_f/v PQ 0.5308; n = 3.3240 |
| `desvio_fisico_S1_brine_LS1` | 0.04873 | 0.040664 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | E | v_f/v sf 0.7353 (RH 0.7297); excesso sobre a previsao +0.81 pontos percentuais; fatores poro ocupado 0.9637 x poro liberado 0.8513 x base de volume 1.0595 = 0.8692; v_f/v PQ 0.7012; n = 1.6029; com a velocidade de L=40 (janela 0,2-0,8L): +4.066 % |
| `desvio_fisico_dev_S1_brine_LS1` | 0.040726 | 0.040664 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | E | v_f/v sf 0.7297 (RH 0.7297); fatores poro ocupado 0.9637 x poro liberado 0.8513 x base de volume 1.0595 = 0.8692; v_f/v PQ 0.7012; n = 1.6029 |
| `desvio_fisico_S1_fresh_LS0` | 0.084441 | 0.078272 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | E | v_f/v sf 0.7105 (RH 0.7065); excesso sobre a previsao +0.62 pontos percentuais; fatores poro ocupado 0.9275 x poro liberado 0.8513 x base de volume 0.9998 = 0.7895; v_f/v PQ 0.6552; n = 3.3240; com a velocidade de L=40 (janela 0,2-0,8L): +7.827 % |
| `desvio_fisico_dev_S1_fresh_LS0` | 0.078204 | 0.078272 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | E | v_f/v sf 0.7065 (RH 0.7065); fatores poro ocupado 0.9275 x poro liberado 0.8513 x base de volume 0.9998 = 0.7895; v_f/v PQ 0.6552; n = 3.3240 |
| `desvio_fisico_S1_fresh_LS1` | 0.067435 | 0.037748 | registrado (janela da matriz 0,2-0,8L): (v_f/v)_sf/(v_f/v)_PQ - 1 no modo fisico; referencia = previsao do produto estrutural. A classe e a da componente prevista; a diferenca para a previsao e o transitorio de formacao da onda (D) | registrado | E | v_f/v sf 0.8514 (RH 0.8277); excesso sobre a previsao +2.97 pontos percentuais; fatores poro ocupado 0.9637 x poro liberado 0.8513 x base de volume 0.9998 = 0.8203; v_f/v PQ 0.7976; n = 1.6029; com a velocidade de L=40 (janela 0,2-0,8L): +3.785 % |
| `desvio_fisico_dev_S1_fresh_LS1` | 0.042188 | 0.037748 | diagnostico (janela 0,6-0,8L, fora da matriz): idem | registrado | E | v_f/v sf 0.8313 (RH 0.8277); fatores poro ocupado 0.9637 x poro liberado 0.8513 x base de volume 0.9998 = 0.8203; v_f/v PQ 0.7976; n = 1.6029 |
| `S0_vs_S1_brine_LS1` | 1.1603 | 1.1355 | razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,2-0,8L) | **não** | D | v_f/v S0 = 0.8532 (RH 0.8286); S1 = 0.7353 (RH 0.7297); desvio da razao +2.18 %; em L=40 (janela 0,2-0,8L) 1.1356, +0.011 % |
| `S0_vs_S1_dev_brine_LS1` | 1.1408 | 1.1355 | diagnostico (janela fora da matriz); razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,6-0,8L) | sim | none | v_f/v S0 = 0.8325 (RH 0.8286); S1 = 0.7297 (RH 0.7297); desvio da razao +0.46 %; em L=40 (janela 0,2-0,8L) 1.1356, +0.011 % |
| `S0_vs_S1_diagL40_brine_LS1` | 1.1356 | 1.1355 | como S0_vs_S1, com S0 e S1 em L = 40 (janela 0,2-0,8L) | sim | none | S0 e S1 em L=40 |
| `S0_vs_S1_brine_LS0` | 1.238 | 1.231 | razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,2-0,8L) | sim | none | v_f/v S0 = 0.7127 (RH 0.7078); S1 = 0.5757 (RH 0.5749); desvio da razao +0.57 %; em L=40 (janela 0,2-0,8L) 1.2310, +0.000 % |
| `S0_vs_S1_dev_brine_LS0` | 1.2315 | 1.231 | diagnostico (janela fora da matriz); razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,6-0,8L) | sim | none | v_f/v S0 = 0.7076 (RH 0.7078); S1 = 0.5746 (RH 0.5749); desvio da razao +0.04 %; em L=40 (janela 0,2-0,8L) 1.2310, +0.000 % |
| `S0_vs_S1_diagL40_brine_LS0` | 1.231 | 1.231 | como S0_vs_S1, com S0 e S1 em L = 40 (janela 0,2-0,8L) | sim | none | S0 e S1 em L=40 |
| `S0_vs_S1_fresh_LS1` | 1.1187 | 1.0949 | razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,2-0,8L) | **não** | D | v_f/v S0 = 0.9525 (RH 0.9063); S1 = 0.8514 (RH 0.8277); desvio da razao +2.18 %; em L=40 (janela 0,2-0,8L) 1.0974, +0.228 % |
| `S0_vs_S1_dev_fresh_LS1` | 1.1192 | 1.0949 | diagnostico (janela fora da matriz); razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,6-0,8L) | **não** | D | v_f/v S0 = 0.9304 (RH 0.9063); S1 = 0.8313 (RH 0.8277); desvio da razao +2.22 %; em L=40 (janela 0,2-0,8L) 1.0974, +0.228 % |
| `S0_vs_S1_diagL40_fresh_LS1` | 1.0974 | 1.0949 | como S0_vs_S1, com S0 e S1 em L = 40 (janela 0,2-0,8L) | sim | none | S0 e S1 em L=40 |
| `S0_vs_S1_fresh_LS0` | 1.2014 | 1.1732 | razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,2-0,8L) | **não** | D | v_f/v S0 = 0.8537 (RH 0.8289); S1 = 0.7105 (RH 0.7065); desvio da razao +2.41 %; em L=40 (janela 0,2-0,8L) 1.1733, +0.009 % |
| `S0_vs_S1_dev_fresh_LS0` | 1.1777 | 1.1732 | diagnostico (janela fora da matriz); razao (v_f/v)_S0/(v_f/v)_S1 medida igual a razao de RH a 1 %, mesma carga (janela 0,6-0,8L) | sim | none | v_f/v S0 = 0.8320 (RH 0.8289); S1 = 0.7065 (RH 0.7065); desvio da razao +0.38 %; em L=40 (janela 0,2-0,8L) 1.1733, +0.009 % |
| `S0_vs_S1_diagL40_fresh_LS0` | 1.1733 | 1.1732 | como S0_vs_S1, com S0 e S1 em L = 40 (janela 0,2-0,8L) | sim | none | S0 e S1 em L=40 |
| `diag_tau_S0_fresh_LS1` | 0.0010609 | 0.026598 | vf_code (janela 0,6-0,8L) do pior caso com tau = 0,05; referencia = valor com tau = 0,2 | sim | none | janela 0,2-0,8L: +5.099 % (tau 0,2) -> +0.382 % (tau 0,05) |
| `transitorio_L10_vs_L40_mesmo_dx` | 2.610e-07 | 0 | max abs(x_f(t) em L=10 - x_f(t) em L=40) <= 1e-5 enquanto x_f <= 7 (mesmo dx e mesmo dt, S1, agua doce, LS1). Verificacao de consistencia: com upwind e u > 0 nenhuma celula recebe informacao de jusante, logo a igualdade vale por construcao; confirma que nao ha efeito do contorno de saida e nada alem disso | sim | none | max |dt| entre as series 0.0e+00; inclinacao local em x_f 6-8 contra RH: L=10 +0.688 %, L=40 +0.689 % |
| `desvio_fisico_S1_LS1_banda_V01_brine` | 0.040663 | [0.023117, 0.047183] | registrado: desvio fisico previsto (S1, carga LS1) no valor central e nos extremos da banda de V01 (c_s em [0.14410, 0.14921], omega_0 em [0.06338, 0.06513]; piso de tolerancia de V05-V12 = 3.44 % para c_s, 2.70 % para omega_0) | registrado | E | central +4.07 %; extremos da banda +2.31 % a +4.72 %; a atribuicao E (produto de fatores) e algebrica e vale para os valores centrais |
| `desvio_fisico_S1_LS1_banda_V01_fresh` | 0.037749 | [0.030241, 0.038526] | registrado: desvio fisico previsto (S1, carga LS1) no valor central e nos extremos da banda de V01 (c_s em [0.14410, 0.14921], omega_0 em [0.06338, 0.06513]; piso de tolerancia de V05-V12 = 3.44 % para c_s, 2.70 % para omega_0) | registrado | E | central +3.77 %; extremos da banda +3.02 % a +3.85 %; a atribuicao E (produto de fatores) e algebrica e vale para os valores centrais |

## 8. Desvios em relação à matriz

1. **Números "+8,3 % e +7,8 %" da matriz.** A matriz os atribui ao "teto de S0". São os desvios do conjunto S1 com a carga do teto de S0 (Sa0 = 0,021762, n = 3,324); o conjunto S0 com a própria carga dá +33,3 % e +26,5 %. A correção é inequívoca porque os valores reproduzem exatamente a conta com c_s e ω₀ de S1 (T4, linhas S1/LS0), e as quatro combinações de conjunto e carga foram rodadas.
2. **Janela de ajuste.** A matriz fixa 0,2–0,8 L. Com L = 10 e τ = 0,2 essa janela contém o transitório de formação da onda e dá +0,78 % (salmoura) e +2,86 % (água doce) mesmo sem erro de código. O veredito mantém a janela da matriz (falha, classe D) e acrescenta, como diagnóstico, a janela 0,6–0,8 L ("dev") e rodadas com L = 40, N = 1600 (dx = 0,025, o de N = 400), hoje 11 rodadas: os 8 casos físicos, os 2 casos de n do PHREEQC que falham na janela da matriz e S0/salmoura/n = 4,0. A janela dev foi escolhida pelo executor como o último terço da janela da matriz; não existe registro dessa escolha anterior aos resultados, e por isso ela é tratada como análise exploratória, não como critério a priori. Na r1 ela foi a única janela usada nos critérios cruzados `delta_estr`, `S0_vs_S1` e `desvio_fisico`, o que contradizia a política declarada; a auditoria r2 apontou isso. Desde a r2 todos os critérios cruzados são julgados na janela da matriz e as versões dev são diagnóstico (seção 12).
3. **"Ordem 1".** A matriz diz "largura com ordem 1 em dx" e "offset → 0 em 1ª ordem com τ" (JSON: linearmente em τ), com "offset de ordem 1" para τ = 0,2 → 0,0125 a 800 células. Fixou-se a faixa bilateral 0,7–1,3 para a ordem observada. Histórico: na execução original o código tinha essa faixa; depois de ver rodadas parciais (offset com ordens 1,2 e 1,7), o critério foi trocado por "ordem ≥ 0,7", o que aprovava o offset. A auditoria r1 apontou a troca de critério depois do resultado. A faixa 0,7–1,3 foi restaurada: `offset_ordem_tau_*` está reprovado (classe D), e `largura_ordem_dx_*` passa nas duas leituras (0,85 e 0,82). A leitura física do offset está corrigida (seção 6.1): o offset do modelo contínuo é exatamente proporcional a τ, e o valor medido a N = 800 fica abaixo dele em τ pequeno por falta de resolução.
4. **x_inventário.** Interpretado como a posição de massa de Sa, x_f = L − ∫Sa dx/Sa0, a mesma da métrica `vf_code`.
5. **v em Da_dis.** v = u/φ₀ (como na matriz); Da = dx/(v_f τ) é registrado ao lado (`Da_dis_vf` em `metricas_saltfines.csv`) e é o parâmetro que organiza offset e largura.
6. **n casado.** A matriz cita "o n do modo casado" sem defini-lo. Foi usado n_m = G_sf·Δm, para cada combinação de conjunto, entrada e carga física (8 valores, 8 casos PHREEQC); somou-se o modo casado com n da lista do PHREEQC (12 rodadas).
7. **Extensões:** N = 160 no PHREEQC (para separar a discretude dos shifts da inclinação); rodadas com L = 40; rodada com τ = 0,05 para S0/água doce/LS1; ponte da bateria avaliada pela razão analítica local contra 0,51659/0,61031 (tolerância de 5·10⁻⁴ escolhida aqui). Na r1: rodadas com τ = 0,0125 em L = 2,5 e N até 3200; refino de malha e de τ com S0.
8. **Passo.** A matriz não fixa dt. Foi usado Cr = u·dt/(φ₀·dx) = 1, e dt/2 em N = 400.
9. **Constantes.** V_hal = 26,99436 cm³/mol (valor de `mapa_unidades.json`; a matriz cita 26,9935, diferença de 0,003 %).
10. **Tolerâncias adotadas aqui:** 1 % para `delta_estr` e `S0_vs_S1`; 5·10⁻⁴ para a ponte com a bateria; 10⁻⁹ para as invariâncias Y ≤ c_s, A = 0, Sa ≥ 0; 5 % para a largura e o offset extrapolados contra a onda progressiva (r1). Regra de classe na r2: uma falha na janela spec é D quando o diagnóstico em L = 40 (mesmo caso, dx = 0,025) cumpre |vf_code| ≤ 0,5 % na mesma janela; caso contrário M. Regra definida antes de ver os resultados do diagnóstico e aplicada sem exceção.
11. **Critério `salt_err_in` ≤ 10⁻¹².** Mantido como está e reprovado. Desvio de especificação: o critério é mais estrito que o critério de parada do Newton do pacote (`snes_atol = 1e-11`, residual absoluto). Não recebia classe D/M/C/E (a convenção 2.6 reserva M para contradição com a forma fechada da lei, o que não ocorre); desde 13/10/2026 a classe é **S** (solver; matriz, seção 9; decisão D3 do autor), com `passou` falso (antes: classe "none"). Quem usar `balances_with_inflow` deve esperar fechamento até cerca de 10⁻¹¹.
12. **Referência de largura.** A matriz pede a largura 10–90 % "contra α_num + v·τ". Esse valor (0,679 em N = 800) não é a largura da frente do modelo (1,25 medida), e a referência correta é a onda progressiva do modelo contínuo (seção 4). A correção é inequívoca pelos dados (a largura medida converge para a da onda a 0,4 %, com ordem 0,85). O valor da matriz continua registrado em `largura_vs_alpha_mais_vtau_*`.
13. **Ajuste da inclinação do PHREEQC.** Os pontos da escada em 0,2 N e 0,8 N entram no ajuste (tolerância 10⁻⁶ célula), e a análise usa n com 8 casas, como no `.pqi`; a versão original dependia do arredondamento de n em 4·10⁻⁸ célula. A inclinação sem os pontos de borda é registrada (T5).

## 9. Achados para o autor do modelo

1. A redissolução reproduz a RH do próprio modelo (+0,006 % na janela dev, N = 800, S1/salmoura; abaixo de 4·10⁻⁵ % na janela dev em L = 40 em dez dos onze casos de diagnóstico e 0,035 % no décimo primeiro; abaixo de 0,24 % na janela da matriz em L = 40 nos onze). O ramo `dis_susp`/`dis_ret` e o acoplamento φ = φ₀ + D − Sa − Sf conservam sal e não deixam Y > c_s nem Sa < 0. A forma da frente também é a do modelo contínuo: largura 10–90 % extrapolada a 0,4 % da onda progressiva e offset a 0,6–2,1 %.
2. A onda de redissolução demora a se estabilizar quando o déficit Δc é grande frente a Sa0/φ₀ (água doce, carga baixa, S0): o atraso da frente ainda varia a 85 % de um domínio de L = 10 com τ = 0,2. A amplitude desse transitório depende de dx, de τ e de L, e a N = 800 não está convergida em malha: em L = 10 e na janela da matriz, S1/água doce vai de +2,86 % (N = 800) a +2,47 % (N = 6400) sem ordem identificável, S1/salmoura cai de +0,78 % a +0,64 % (N = 3200), e S0/água doce **sobe** de +5,0 % (N = 400) a +6,2 % (N = 3200). O sinal da dependência em dx muda de caso para caso, e a causa do aumento em S0/água doce não foi identificada. A velocidade assintótica é a RH (L = 40, erro ≤ 0,24 % na janela da matriz, ≤ 0,035 % na janela final). Recomendação: ao medir velocidade de frente de redissolução em coluna curta, usar L bem maior que v_f τ (L/(v_f τ) ≥ 70 com τ = 0,2 e S1, L = 40) e a janela final, e conferir com refino de dx; em L = 10 não se deve ler o valor a N = 800 como o do contínuo. No domínio de L = 100 do caso base o transitório ocupa uma fração menor do domínio (não testado aqui).
3. A largura da frente de redissolução tem dois trechos: a cauda, limitada por Sa, com comprimento v_f·τ, e a cabeça, limitada pelo déficit de Y, com comprimento λ = τ(u − v_f·φ_f)/[φ_f(1 − c_s)]. A largura não é múltiplo fixo de v·τ nem de v_f·τ: nas 20 rodadas de 800 células, largura/(v_f τ) vai de 2,34 a 4,83 e largura/(v τ) de 1,87 a 2,34; a onda progressiva reproduz as 20 larguras a 1,8–5,5 % em N = 800 (excesso numérico que cai com dx) e a 0,4 % por extrapolação. O offset da meia altura é proporcional a τ (0,158 v·τ na salmoura, 0,224 v·τ na água doce, S1/LS1). Em N = 800 a frente com τ = 0,0125 tem v_f·τ de 2,4 células e não está resolvida (Da = 0,41).
4. O desvio estrutural contra um modelo de sal em equilíbrio por kgw de água (PHREEQC) é de +4 % a +8 % com as constantes S1 e de +14 % a +33 % com as constantes declaradas S0 (c_s = 0,26, ω₀ = 0,13). O desvio de S0 vem da calibração, não da estrutura. Com as constantes declaradas, a velocidade de redissolução é, portanto, 14 a 33 % mais alta que a do PHREEQC com a carga física equivalente. O desvio de S1 (+4 % a +8 %) tem a ordem da incerteza de calibração de c_s e ω₀ (+2,3 % a +4,7 % nos extremos da banda de V01, carga LS1). O valor previsto pelo produto de fatores é recuperado a menos de 0,02 ponto percentual com a velocidade de L = 40; em L = 10 a janela da matriz soma +0,1 a +3,0 pontos de transitório.
5. O fator "base de volume de Δc" (1,06 na salmoura) existe porque ω_in (por volume da salmoura do aquífero, 1059,6 cm³/kgw) e c_s (por volume da salmoura saturada, 1147,2 cm³/kgw) estão em bases de volume por kgw diferentes, e o saltfines as trata como a mesma unidade. Ao injetar salmoura de salinidade diferente da de formação, ω_in deve ser convertido pelo volume dessa salmoura.
6. `salt_err_in` fecha até cerca de 10⁻¹¹, da ordem do critério de parada do Newton (`snes_atol = 1e-11`); o autor pode querer registrar isso em `GUIA.md` se o balanço for comparado a 10⁻¹². O executor não testou outro `snes_atol`; a auditoria r3 (seção 7) o fez, apertando só a tolerância do objeto SNES (`setTolerances(atol = 1e-15, rtol = 1e-14)`): o `salt_err_in` do pior caso cai de −1,5·10⁻¹¹ a 2,1·10⁻¹⁶, o que demonstra a causa (classe S desde 13/10/2026). A evidência indireta da auditoria r2 (solução exata do esquema discreto igual à do saltfines a 2·10⁻¹⁰; erro de fechamento crescendo linearmente no tempo) é compatível com ela.

## 10. Limitações

- Salmoura monofásica sem CO₂ (c_inlet = 0, S_l = 1, c_g e c_w não exercitados). A sensibilidade ao CO₂ aparece só no lado PHREEQC; S1co2 não foi rodado no saltfines.
- O PHREEQC mantém 1 kgw por célula antes e depois da frente; as diferenças de base de volume são exatamente o que o modo físico mede, e não podem ser removidas.
- Cargas de halita de até Sa0 = 0,067 (modo casado, S0, n = 4); φ ≥ 0,23 > φ_min = 0,06, portanto sem acionar `g_pore` (`ret_salt` é nula porque A = 0).
- A comparação de forma da frente entre os códigos (Fig. 5) é qualitativa: o PHREEQC tem frente em degrau (≤ 1 célula) e o saltfines uma frente cinética de largura 1,25. A verificação quantitativa de forma é contra a onda progressiva do modelo contínuo, não contra o PHREEQC.
- O transitório de formação da onda impede verificar a velocidade assintótica com L = 10 e τ = 0,2; o diagnóstico em L = 40 foi feito para os 8 casos físicos e para os 2 casos de n do PHREEQC que falham (dx = 0,025; o refino até dx = 0,00625 em L = 40 é da auditoria r2, resolvedor independente, não do saltfines). Dos 20 casos do modo casado, 10 não têm diagnóstico próprio (todos dentro de 1 % na janela da matriz); das 11 rodadas de N = 800 com |vf_code| > 0,5 % na janela spec, 2 não têm (S0/salmoura/n = 1,6029 e S1/salmoura/n = 1,6029); a classe D delas, na linha `vf_code_spec_max_todas_N800`, é extrapolação do mesmo mecanismo.
- A amplitude do transitório em L = 10 não está convergida em malha (seção 6.1): refinada até N = 6400 (S1/água doce) e N = 3200 (demais), sem valor limite; a causa do aumento de S0/água doce com o refino não foi identificada.
- A onda progressiva usa a lei de taxa min(φδ, Sa)/τ com A = 0 e S_l = 1; não cobre A > 0, secagem nem CO₂.
- Os limites 5 % e a faixa de ordem 0,7–1,3 para a comparação com a onda progressiva foram fixados na r1, depois da série com τ = 0,2; a janela 0,6–0,8 L não tem registro anterior aos resultados.
- As rodadas usaram 2 processos em uma máquina compartilhada; tempos de CPU em `resultados/sf_*.json` (`tempo_cpu_s`).
- Nenhum `git add`, `git commit` ou `git push` foi executado. O pacote `saltfines` (revisão `28ee03a`, com alterações locais de terceiros), os `.pqi` da bateria e os resultados armazenados não foram editados.

## 11. Arquivos

`casos.py`, `gera_pqi.py`, `roda_phreeqc.py`, `roda_saltfines.py`, `compara.py`, `onda_progressiva.py`; `pqi/` (64 `.pqi` + manifesto); `resultados/` (`phreeqc_*.json/csv`, `sf_*` por rodada: resumo `.json`, série `_serie.csv/.json`, perfis `_perfis.csv/.json`; `metricas_saltfines.csv`, `metricas_phreeqc.csv`, `metricas_cruzadas.csv/.json`, `metricas_forma_frente.csv`, `tabelas_leiame.md`, `veredito.json`, `auditoria_r1.md`, `auditoria_r2.md`); `figuras/fig1` a `fig6`.

## 12. Histórico de revisão

**Revisão r1 (2026-10-07), após `resultados/auditoria_r1.md`.** Todas as métricas relatadas foram recalculadas pela auditoria e coincidem; as mudanças abaixo são de critério, interpretação e texto, mais rodadas novas. As 38 rodadas originais não foram refeitas; `compara.py` e `roda_phreeqc.py` foram reexecutados.

Pontos materiais:

1. *Offset em τ (critério trocado depois do resultado; interpretação errada).* Aceito. A faixa bilateral 0,7–1,3 foi restaurada; `offset_ordem_tau_brine/fresh` passa de aprovado a **reprovado** (classe D; ordens 1,16/1,69 e 1,11/1,41). A interpretação foi corrigida: o offset do modelo contínuo é proporcional a τ (`onda_progressiva.py`, reproduz os valores da auditoria: 0,106; 0,0265; 0,0066), e a superlinearidade vem de Da crescente com N fixo. Para julgar o offset contra a onda analítica com refino de dx em τ pequeno, foram rodadas 8 simulações novas (τ = 0,0125, L = 2,5, N = 400 a 3200, as duas entradas): offset extrapolado a +1,2 % (salmoura) e +0,6 % (água doce) da onda, ordem 0,81 e 0,78 (`offset_vs_onda_progressiva_tau0p0125_*`, aprovado). O texto da seção 6.1 foi reescrito. Ressalva: o limite de 5 % e a faixa de ordem desse teste suplementar foram fixados depois de ver a série com τ = 0,2; a série com τ = 0,0125 foi rodada depois.
2. *Achado 3 (v_f τ, 2,57 v_f τ) contradito pelos dados.* Aceito. Conferido: com N = 800 e τ = 0,2, largura/(v_f τ) vai de 2,34 a 4,83 e largura/(v τ) de 1,87 a 2,34 nas 20 rodadas, e a onda de dois trechos reproduz a largura (T7: razão 1,018 a 1,055; salmoura 1,206 contra 1,251 medido, extrapolado 1,201). O achado 3 (seção 9) e as seções 6.1 e 8 foram reescritos; a referência α_num + v·τ da matriz foi substituída pela largura da onda progressiva (`largura_vs_onda_progressiva_*`, aprovado, −0,44 % e −0,47 %), e a referência da matriz ficou só registrada (desvio 12).

Pontos menores:

- `salt_err_in` classe M: aceito. Passou a "desvio de especificação" (critério inviável 10⁻¹² contra `snes_atol` 10⁻¹¹), mantido como reprovado; no `veredito.json` a classe é "none" porque `vcomum.veredito` só aceita D, M, C, E ou none e o módulo compartilhado não foi alterado. Retiradas a razão "1,5 × snes_atol" e a frase "cai com N". A hipótese da tolerância do Newton não foi testada com `snes_atol` menor, porque exigiria alterar o resolvedor além de P1/P2.
- Excesso de Y − c_s: corrigido (8,3·10⁻¹⁷; 2,6·10⁻¹⁶ é max A). O veredito lista os dois.
- "O transitório decai com o refino de malha": corrigido na r1 para "converge para 2,86 % em dx"; **essa correção estava errada e foi refeita na r2** (ver a revisão r2, ponto 1: o erro não está convergido em N = 800). Ver 6.1. A verificação de que não é efeito de saída foi incorporada como métrica (`transitorio_L10_vs_L40_mesmo_dx`, 2,6·10⁻⁷). Mantido o rótulo D (convenção 2.6, "cai com o refino de τ"), com a redação precisa de que não é erro de discretização espacial.
- Resumo com "12 casos dentro de 0,53 %" só na janela dev: acrescentada `rel_P_max_spec_n_PHREEQC` (2 de 12 acima de 1 %, +1,96 % e +2,03 %, reprovada, D) e o texto do resumo.
- Inclinação do PHREEQC (T5) dependente dos pontos de borda: corrigido (desvio 13); novos valores 1,46 % (N = 20) e 0,026 % (N = 160), coincidentes com os da auditoria; a variante sem pontos de borda é registrada (3,42 % e 0,023 %).
- Janela 0,6–0,8 L "a priori": não verificável; o texto agora diz que a escolha não tem registro anterior aos resultados e que a janela é diagnóstico exploratório. Não se discorda do ponto.
- Piso de tolerância de V01 (3,44 % para c_s): discutido na seção 6.1 com o recálculo do desvio físico de S1 nos extremos das bandas de c_s e ω₀ (+2,3 % a +4,7 %, salmoura).
- Refino de malha e de τ só com S1: acrescentado refino com S0 (9 rodadas, T8, `vf_indep_*_S0`); as falhas são D pelo mesmo transitório.

Sem discordância de mérito com a auditoria. Itens que permanecem em aberto para o autor da matriz: a leitura de "ordem 1" (faixa 0,7–1,3 mantida), a janela de ajuste (0,2–0,8 L com L = 10 inclui o transitório) e a referência de largura.

**Revisão r2 (2026-10-07), após `resultados/auditoria_r2.md`.** A auditoria recalculou todas as métricas relatadas e reproduziu as 55 séries x_f(t) com um resolvedor independente a 2·10⁻¹⁰; não discordo de nenhuma delas. As mudanças são de interpretação, de janela de julgamento e de texto, mais 15 rodadas novas do saltfines (70 no total; `roda_saltfines.py`, grupos `refino_N_r2` e `diag_L40_r2`; as 55 anteriores não foram refeitas). `compara.py` foi reexecutado e regenerou `veredito.json` (135 linhas), as tabelas T1 a T10 e as figuras 1 a 6.

Pontos materiais:

1. *"O transitório não cai com dx / converge para 2,86 %" (seção 6.1, achado 2, notas do veredito).* Aceito: a afirmação era falsa. Reproduzi o refino com o próprio saltfines (T9, `vf_malha_estendida_*`, Fig. 6): S1/água doce, janela spec, N = 800 a 6400: +2,86; +2,77; +2,62; +2,47 % (os mesmos valores do resolvedor independente da auditoria); janela dev: +0,43; +0,20; +0,11; +0,08 %; S0/água doce **cresce** com o refino (+5,10; +5,59; +6,24 % em N = 800, 1600, 3200); S1/salmoura +0,78; +0,69; +0,64 % (N = 800 a 3200). O texto da seção 6.1, o achado 2 (seção 9), as limitações e as notas de `vf_code_spec_*` foram reescritos: a amplitude do transitório em L = 10 depende de dx, de τ e de L; não está convergida em N = 800; o sinal da dependência em dx muda de caso para caso; a recomendação ao autor agora inclui a conferência com refino de dx. A classe D foi mantida, com justificativa reescrita (não contradiz a forma fechada; o erro some em L = 40; mas a "ordem esperada" da convenção só se observa na janela dev de S1/água doce). Novas linhas no veredito: `vf_malha_estendida_{spec,dev}_{brine,fresh}_{S1,S0}` (8 linhas; 7 reprovadas, classe D).
2. *Critérios cruzados julgados só na janela dev.* Aceito. `delta_estr_max_{S1,S0}`, `S0_vs_S1_*` e `desvio_fisico_*` passam a ser julgados na janela da matriz (0,2–0,8 L); as versões dev ficam como diagnóstico (`delta_estr_dev_max_*`, `S0_vs_S1_dev_*`, `desvio_fisico_dev_*`). Resultados na janela da matriz (iguais aos recalculados pela auditoria): `S0_vs_S1` passa em 1 de 4 (salmoura/LS1 +2,18 % e água doce/LS0 +2,41 % reprovadas, mais água doce/LS1 +2,18 %, que já falhava), `delta_estr_max_S1` = −16,1 % e `delta_estr_max_S0` = −51,8 %, desvio físico S1 +4,87; +6,74; +8,44; +8,44 %. Os critérios `rel_P_max_spec` (20 casos) e `rel_P_max_spec_n_PHREEQC` já eram julgados na janela spec; `rel_P_max_dev` e as linhas de diagnóstico L = 40 agora identificam a janela. O resumo do veredito, a seção 6.1, a tabela T4 (reorganizada, com as duas janelas), a nova T10 (S0 × S1) e a legenda da Fig. 4 foram atualizados. Todas as falhas novas são classe D pela regra de L = 40; para isso, rodei diagnóstico em L = 40 para os casos que não o tinham (6 rodadas).

Pontos menores:

- `transitorio_L10_vs_L40_mesmo_dx` vale por construção (upwind, u > 0): aceito; critério e texto reescritos como verificação de consistência (ausência de efeito de saída).
- "Cai com τ" e "cai com L" não são independentes, e a queda com τ é mais rápida que ordem 1: aceito. Acrescentada `invariancia_escala_tau_L_*` (x_f(t) coincide a 0, bit a bit, entre τ = 0,05, L = 10 e τ = 0,0125, L = 2,5, mesmo N) e o texto da seção 6.1 diz que a parte "ordem esperada" da classe D não é demonstrada na janela spec.
- Fig. 4, painel esquerdo sem a janela: corrigido (as duas janelas estão marcadas).
- Perfis de forma em x_f = 0,7 L de L = 10 não são os da onda desenvolvida: acrescentado `forma_L10_vs_L40_*` (S1/água doce: largura −0,3 %, offset −1,8 %; S0/água doce: offset −5,5 %) e a nota na seção 6.1; a aprovação contra a onda não muda.
- Limite de 5 % e faixa de ordem fixados depois da série com τ = 0,2, com a ordem de 0,75 do offset perto do limite inferior: já declarado; acrescentada a observação na seção 6.1.
- `salt_err_in`: a evidência da auditoria (solução exata do esquema contra o saltfines a 2·10⁻¹⁰; balanço independente, −1,1·10⁻¹¹ crescendo linearmente) foi citada como apoio à hipótese da tolerância do Newton; a hipótese continua não testada com outro `snes_atol`. Com as 70 rodadas, 51 estão acima de 10⁻¹² (máximo inalterado, 1,5·10⁻¹¹).
- Cabeçalho de T5: as tabelas T1 a T10 agora são coladas por `tabelas_leiame.md`, sem edição manual.

Observação sobre uma regra de classe: `delta_estr_diagL40_S0_fresh_LS1` reprova (−2,53 %) mesmo em L = 40 e leva classe D, não M, porque o erro de velocidade restante em L = 40 (+0,24 %) é amplificado por G = 1/(v_f/v) − 1 em v_f/v = 0,91. A classe de `delta_estr_*` segue o diagnóstico de velocidade em L = 40, não o valor de `delta_estr` em L = 40. Essa escolha foi feita depois de ver este resultado; ela não altera nenhuma aprovação (a linha continua reprovada). Fica para o autor da matriz decidir se prefere M para esse caso.

Itens que permanecem em aberto para o autor da matriz: a leitura de "ordem 1" (faixa 0,7–1,3 mantida), a janela de ajuste (0,2–0,8 L com L = 10 inclui o transitório e, a N = 800, o erro não está convergido em malha), e a referência de largura. Caso a matriz queira medir a velocidade assintótica, L = 40 (ou τ menor com dx/(v_f τ) pequeno) resolve a janela spec.

**Decisões do autor (13/10/2026).** Origem: `00_mapas/DECISAO_AUTOR_escada.md` (D2, D3) e matriz, seção 9. Reexecução: só `compara.py` (as simulações e as saídas do PHREEQC não foram refeitas); nenhum valor, critério ou resultado de aprovação mudou.

| Mudança | Onde |
|---|---|
| `salt_err_in_max`: classe `none` → **S** (solver), `passou = não` inalterado; evidência **demonstrada** (auditoria r3, seção 7: o erro cai a 2,1·10⁻¹⁶ com a tolerância do SNES apertada). Esta é a única linha do V05 reclassificada; a lista de testes do texto da decisão D3 não cita o V05, e a aplicação a ele segue o critério geral do item 1 (balanço de sal demonstrado como resíduo do Newton) | `resultados/veredito.json`, tabela da seção 7 (`comum/aplica_decisoes.py`) |
| Escada: V05 não é reprovado pela regra 2.7; frente lida com as ressalvas de V02, V03 e V06 (D2) | seção 6.1, parágrafo "Escada" |
| Desvio 11 e achado 6 com a classe S | seções 8 e 9 |

As 37 reprovações de classe D, as 8 e 10 linhas registradas C e E e os demais valores não mudaram. A auditoria vinculante (r3) é anterior e não cobre esta revisão.
