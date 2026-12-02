# V05: auditoria adversarial, rodada 3

Data: 2026-10-07. Escopo: `V05_redissolucao/` após a revisão r2 (70 rodadas do saltfines, 64 `.pqi`, `veredito.json` com 135 linhas, `LEIAME.md`), comparado com a seção V05 de `00_mapas/MATRIZ_VALIDACAO.md` e com a entrada `V05` de `00_mapas/matriz_validacao.json`. A auditoria não alterou nenhum arquivo do teste, do pacote, da bateria ou dos resultados armazenados. `compara.py` não foi reutilizado. Os scripts da auditoria estão num diretório temporário não arquivado (`aud05r3/`):

- `r3_metricas.py`: conformidade de `Params`/patches/`n_cuts` e `vf_code` (janelas spec, dev e locais) das 70 rodadas, a partir de `sf_*.json` e `sf_*_serie.json`;
- `r3_cruzadas.py`: `rel_P`, `delta_estr`, desvio físico, S0/S1 (janelas spec, dev e L = 40);
- `forma.py`, `onda.py`: largura, offset, ordens, extrapolação e onda progressiva (derivação própria, quadratura);
- `r3_pq.py`: reexecução dos 64 `.pqi` e métricas do PHREEQC;
- `esq.c`, `valida.py`, `refino.py`, `anal_ref.py`: resolvedor próprio em C do esquema discreto do saltfines e refino até N = 25600;
- `muscl.c`, `roda_muscl.py`: solução de referência do **modelo contínuo** (volumes finitos MUSCL de 2ª ordem, reação integrada exatamente, divisão de Strang), N até 51200;
- `snes_teste.py`: rodada Firedrake de auditoria com tolerância do Newton apertada (2 rodadas, uma de cada vez).

**Veredito: confirmado.** Todas as métricas-chave foram recalculadas de forma independente e coincidem com as relatadas; as correções exigidas na r2 foram feitas; as decisões de aprovação e as classes estão justificadas e declaradas. A auditoria acrescenta duas evidências que fecham itens deixados em aberto pelo executor (seções 6 e 7) e alguns pontos menores (seção 8). Nenhum deles altera aprovação ou classe.

## 1. Conformidade com a matriz

- **Lado PHREEQC:** os 64 `.pqi` foram lidos e rerodados (`r3_pq.py`, cwd temporário, CLI 3.8.6, `pitzer.dat`). Todos ASCII, código de retorno 0, nenhum ERROR; único aviso: "Database file from DATABASE keyword is used; command line argument ignored". Em todos: `temp 50`, `pressure 150` (atm), `-dispersivities N*0`, `-diffusion_coefficient 0`, `-boundary_conditions flux flux`, `-punch_frequency 1`, `SOLUTION 1001` + `Halite 0 10` copiada para 1..N, `Halite 0 n` (8 casas), influente 2,5568 ou 0,001 mol/kgw. m_sat = 6,317914 (sem CO₂) e 6,191063 (com `CO2(g) 2.176091`, 1 mol residual). As cópias da bateria diferem do original só na linha `DATABASE` (`diff`).
- **Lado saltfines (70 rodadas):** `c_s`, `omega_0` exatos do conjunto (S1 de `conjuntos.json`, S0 declarado), `c_inlet = sigma_ai = alpha_diss = c_e = 0`, `porosidade = 0,3`, `u_darcy = 1`, `tau_salt`, `mesh_cells`, `domain_length` da tarefa, `dt_init = dt_max = Cr·φ₀·dx/u`, ω_in = ω₀ (salmoura) ou 0 (água doce), dois patches (P1, P2) gravados nos metadados, `n_cuts = 0` em todas, x_f final/L ≥ 0,809. Sa0 físico = φ₀·s_wr·ω₀ (0,0109034 e 0,021762). No modo casado, Sa0 usa n = 1,602862 e 3,323976 (valores exatos de `casos.py`), não os arredondados 1,6029/3,324 da matriz (diferença −2,4·10⁻⁵ e −7·10⁻⁶ relativa); coerente com o n escrito nos `.pqi`.
- **Balanço:** `balances_with_inflow(m, Probe)` em `roda_saltfines.py:181`.
- **Desvios declarados (seção 8 do LEIAME):** razoáveis e declarados. Ver 8.1 sobre a classe M prevista pela matriz.

## 2. Unidades e bases (re-derivadas)

- c_s = m_sat·V_hal/v_sat (cristal por volume de salmoura saturada); ω₀ = m₀·V_hal/v_b0 (por volume da salmoura do aquífero). V_hal = 26,99436 cm³/mol, v_sat = 1147,225 cm³/kgw, v_b0 = 1059,64 cm³/kgw (`mapa_unidades.json`).
- RH do saltfines, derivada do sal total φY + Sa (φ = φ₀ − Sa, u constante porque o volume de cristal dissolvido vira volume de salmoura, ∂ₓu = 0): v_f/v = Δc/[Δc + (Sa0/φ₀)(1 − c_s)], v = u/φ₀. Confere com a matriz.
- PHREEQC, balanço de sal por shift: v_f/v = Δm/(n + Δm). Confere.
- Carga física: n = (Sa0/V_hal)/[(φ₀ − Sa0)/v_sat] = 1,602862 e 3,323976. Confere.
- G_sf/G_PQ = (1 − Sa0/φ₀)(1 − c_s)·Δm·V_hal/(v_sat·Δc), verificado por asserção (< 10⁻¹²) nas 8 combinações; fatores 0,9637 × 0,8513 × 1,0595 = 0,8692 (salmoura) e 0,8203 (água doce).
- Tempo: as inclinações não dependem da convenção (t_n ou t_n − dt/2 só deslocam o intercepto); PV e face/célula não entram nas métricas de velocidade. Cr = u·dt/(φ₀·dx) = 1 (0,5 na rodada dt/2).

## 3. PHREEQC (recalculado de `.sel` rerodados)

| Métrica | Relatado | Recalculado |
|---|---|---|
| desvio máximo de posição (N = 20 / 40 / 80 / 160) | 0,875 / 0,906 / 0,906 / 0,906 célula | 0,8749 / 0,9061 / 0,9061 / 0,9061 |
| inclinação com pontos de borda | 1,458 / 0,486 / 0,161 / 0,026 % | iguais |
| inclinação sem pontos de borda | 3,417 / 0,341 / 0,172 / 0,023 % | iguais |
| sensibilidade CO₂ (n = 1,6029 salmoura / água doce; n = 4 salmoura / água doce) | −1,03 / −0,41 / −1,77 / −0,79 % | −1,032 / −0,413 / −1,767 / −0,788 % |
| v_f/v medido N = 160 (14 casos) contra analítico | ≤ 2,6·10⁻⁴ | igual (ex.: 0,82757 contra 0,82772) |

Ponte com a bateria: 0,51659 e 0,61031 são Δm/(n + Δm) com m_sat = 6,2746 a 60 °C, n = 4, m_in = 2,0 e 0,01; o valor de referência é o local de M2 (a bateria dá 0,51663/0,61033, −8·10⁻⁵). Dentro da tolerância de 5·10⁻⁴ nos dois casos.

## 4. Esquema do saltfines: verificação independente

`esq.c` implementa, sem usar código do executor nem da auditoria r2, o esquema que o pacote resolve com A = 0 e S_l = 1 (Euler implícito, upwind DG0, φ = φ₀ − Sa, taxa `dis_ret` = min(max(φ(c_s − Y), 0), Sa)/τ conforme `kinetics.py` e a tabela de `equations.py`). Com u > 0 o sistema é triangular e cada célula se reduz a uma equação escalar em Sa (regime limitado por Sa em forma fechada; regime limitado pelo déficit por bissecção). Diferença máxima de x_f(t) contra `sf_*_serie.json`:

| Rodada | max abs(Δx_f) |
|---|---|
| S0/B5c/LS1/N800 | 5,1·10⁻¹¹ |
| S1/B5b/LS1/N800 | 4,8·10⁻¹¹ |
| S0/B5c/LS1/N3200 (nova na r2) | 1,5·10⁻¹⁰ |
| S1/B5c/LS1/N6400 (nova na r2) | 2,9·10⁻¹¹ |
| S0/B5c/LS1/N1600, L = 40 | 2,2·10⁻¹¹ |
| S0/B5b/n4p0/N800 | 4,4·10⁻¹¹ |

As rodadas novas da r2 são, portanto, a solução do esquema declarado a menos da tolerância do Newton.

## 5. Recálculo independente das métricas

| Métrica | Relatado | Recalculado | Concorda |
|---|---|---|---|
| vf_code spec S1 salmoura / água doce N800 | +0,775 / +2,861 % | +0,7751 / +2,8607 % | sim |
| vf_code dev S1 salmoura / água doce | +0,006 / +0,428 % | +0,00598 / +0,4278 % | sim |
| inclinações locais 0,2–0,4 / 0,4–0,6 / 0,6–0,8 L (salmoura; água doce) | +3,590 / +0,227 / +0,006; +7,732 / +2,193 / +0,428 | iguais | sim |
| refino S1 salmoura spec, N = 100…3200 | 1,69; 1,20; 0,95; 0,78; 0,69; 0,64 % | 1,687; 1,196; 0,948; 0,775; 0,686; 0,637 % | sim |
| refino S1 água doce spec, N = 100…6400 | 4,04; 3,12; 2,88; 2,86; 2,77; 2,62; 2,47 % | 4,036; 3,117; 2,881; 2,861; 2,765; 2,615; 2,466 % | sim |
| refino S1 água doce dev, N = 800…6400 | 0,43; 0,20; 0,11; 0,08 % | 0,428; 0,204; 0,111; 0,080 % (ordem 1,58 nos 3 níveis finos) | sim |
| refino S0 água doce spec / dev, N = 400…3200 | 5,03→6,24 % / 2,50→3,23 % | 5,027; 5,099; 5,592; 6,238 % / 2,504; 2,660; 2,977; 3,226 % | sim |
| ordem S1 salmoura, 3 níveis finos | 0,85 | 0,86 | sim |
| max vf_code spec / dev (20 rodadas N800) | +5,10 / +2,66 % | +5,099 / +2,660 % (S0/B5c/LS1); dev também S0/B5b/n4p0 −0,533 % | sim |
| rodadas N800 com abs(spec) > 0,5 % | 11 de 20; 9 com L = 40 (≤ 0,24 %), 2 sem | 11; 9 com L = 40 (máx. 0,238 %); sem diagnóstico: S0/B5b/n1p6029 e S1/B5b/n1p6029 | sim |
| L = 40, janela dev | ≤ 4·10⁻⁵ % em 10 de 11; 0,035 % | máx. 3,6·10⁻⁵ % em 10; 0,0346 % (S0/B5c/LS1) | sim |
| rel_P spec, 20 casos | máx. +5,10 %; 6 > 1 % | +5,099 %; 6 | sim |
| rel_P spec, 12 casos com n do PHREEQC | máx. +2,03 %; 2 > 1 % (+1,96; +2,03) | +2,032 %; 2 (+1,964 S1; +2,032 S0) | sim |
| rel_P dev 20 / 12 casos | +2,66 % / −0,533 % | +2,660 % / −0,533 % | sim |
| rel_P em L = 40 | ≤ 0,24 % | máx. 0,238 % | sim |
| delta_estr spec S1 (B5b/LS1, B5c/LS1, B5b/LS0, B5c/LS0) | −2,85; −16,14; −0,30; −1,94 % | −2,85; −16,14; −0,30; −1,94 % | sim |
| delta_estr spec S0 | −2,4; −16,8; −17,0; −51,8 % | −2,38; −16,83; −16,97; −51,75 % | sim |
| delta_estr dev máx. S1 / S0 | −2,47 / −27,6 % | −2,473 / −27,637 % | sim |
| delta_estr L = 40 | S1 ≤ 0,06 %; S0 ≤ 0,07 % e −2,53 % | S1: −0,000; −0,060; −0,000; −0,000 %; S0: −0,000; −0,063; −0,051; −2,532 % | sim |
| desvio físico S1 spec / L = 40 | +4,87; +6,74; +8,44; +8,44 % / +4,066; +3,785; +8,303; +7,827 % | iguais | sim |
| desvio físico S0 spec / L = 40 | +34,3; +21,7; +30,3; +19,4 % / +33,3; +18,2; +26,5; +13,9 % | +34,26; +21,68; +30,29; +19,41 % / +33,33; +18,18; +26,51; +13,89 % | sim |
| previsão estrutural S1 / S0 | +4,07; +3,77; +8,30; +7,83 % / +18,17; +13,62; +33,32; +26,50 % | iguais | sim |
| S0/S1 spec (B5b/LS1, B5b/LS0, B5c/LS1, B5c/LS0) | 1,1603; 1,2380; 1,1187; 1,2014; passa 1 de 4 | iguais; desvios +2,18; +0,57; +2,18; +2,41 % | sim |
| S0/S1 em L = 40 | < 0,23 % da RH | +0,011; 0,000; +0,228; +0,009 % | sim |
| banda V01 do desvio físico S1/LS1 | +2,31 a +4,72 % (salmoura); +3,02 a +3,85 % (água doce) | iguais (4 extremos de c_s × ω₀) | sim |
| largura S1 LS1, ordem em dx; extrapolada contra onda | 0,853 / 0,823; −0,44 / −0,47 % | 0,8526 / 0,8228; 1,20110 (−0,44 %) / 1,25353 (−0,47 %) | sim |
| largura τ = 0,0125, L = 2,5 | ordem 0,85 / 0,83; −0,45 / −0,46 % | 0,851 / 0,831; 0,07506 / 0,07836 | sim |
| offset: ordem em τ (N800) | [1,16; 1,69] / [1,11; 1,41] | [1,162; 1,688] / [1,108; 1,409] | sim |
| offset extrapolado τ = 0,2 / τ = 0,0125 | +2,08 / +1,17 %; +1,18 / +0,56 % | +2,09 % (ordem 0,747) / +1,17 % (0,780); 0,006677 (ordem 0,813) / 0,009401 (0,778) | sim |
| forma L10 × L40 (mesmo dx) | S1 água doce −0,3 % / −1,75 %; S1 salmoura 0,0 / −0,18 %; S0 água doce offset −5,53 % | iguais | sim |
| dt/2 (N = 400) | 0,094 / 0,119 % | spec −0,0945 / dev −0,1193 % | sim |
| invariância de escala τ–L | 0 (bit a bit) | 0,0 em x_f e t (fator 4) | sim |
| L10 × L40 até x_f = 7 | 2,6·10⁻⁷ | 2,61·10⁻⁷ | sim |
| salt_err_in | máx. −1,495·10⁻¹¹; 51 de 70 > 10⁻¹² | −1,4948·10⁻¹¹; 51 de 70 | sim |
| invariantes | max(Y − c_s) 8,3·10⁻¹⁷; max A 2,6·10⁻¹⁶; Sa ≥ 0 | 8,33·10⁻¹⁷; 2,64·10⁻¹⁶; min Sa = 2·10⁻¹⁰³; min φ = 0,2333 | sim |
| veredito.json | 135 linhas, 38 reprovadas | 135: 38 False, 67 True, 30 registradas | sim |

As tabelas T1 a T10 do LEIAME coincidem linha a linha com `resultados/tabelas_leiame.md` (176 linhas de tabela, `comm` sem diferença).

## 6. Novo: limite contínuo do erro na janela da matriz (causa do aumento em S0/água doce)

O executor declarou não saber por que o erro de S0/água doce cresce com o refino. Para separar o efeito do esquema do efeito do modelo contínuo, a auditoria fez duas coisas.

(a) Refino do esquema do saltfines (`esq.c`, validado na seção 4) além de N = 3200, e separação de dx e dt em S0/B5c/LS1 (L = 10, τ = 0,2, janela spec / dev):

| N | Cr | spec | dev |
|---|---|---|---|
| 800 | 1 | +5,099 % | +2,660 % |
| 800 | 1/8 (dt/8) | +5,505 % | +2,888 % |
| 6400 | 8 (dt de N = 800) | +5,477 % | +2,954 % |
| 6400 | 1 | +6,854 % | +3,192 % |
| 12800 | 1 | +7,315 % | +2,813 % |
| 25600 | 1 | +7,604 % | +2,344 % |

Refinar só dt ou só dx aumenta o erro de N = 800 em cerca de 0,4 ponto; os dois juntos, mais. Os incrementos por duplicação de N na janela spec já diminuem (0,61; 0,46; 0,29), e a janela dev passa por um máximo em N ≈ 6400 e depois cai. Demais casos (spec / dev): S1/B5c/LS1, N = 12800: +2,349 / +0,068 %; N = 25600: +2,264 / +0,061 %. S1/B5b/LS1, N = 6400: +0,611 / +0,004 %; N = 12800: +0,596 / +0,004 %. S0/B5b/LS1, N = 6400: +2,595 / +0,122 %; N = 12800: +2,487 / +0,107 %.

(b) Solução de referência do modelo contínuo com um método diferente (`muscl.c`: volumes finitos explícitos de 2ª ordem com limitador MC, SSP-RK2, reação integrada exatamente com o sal total fixo, divisão de Strang; resultado igual com CFL 0,4 e 0,2):

| Caso (L = 10, τ = 0,2, LS1) | N = 6400 | 12800 | 25600 | 51200 | saltfines N = 800 |
|---|---|---|---|---|---|
| S1 salmoura, spec / dev | +0,577 / +0,004 | +0,576 / +0,004 | +0,575 / +0,004 | +0,574 / +0,004 | +0,775 / +0,006 |
| S1 água doce, spec / dev | +2,123 / +0,053 | +2,106 / +0,052 | +2,096 / +0,052 | +2,090 / +0,051 | +2,861 / +0,428 |
| S0 salmoura, spec / dev | +2,287 / +0,089 | +2,273 / +0,088 | +2,264 / +0,087 | +2,259 / +0,087 | +2,970 / +0,469 |
| S0 água doce, spec / dev | +7,960 / +1,567 | +7,987 / +1,505 | +8,002 / +1,468 | +8,012 / +1,445 | +5,099 / +2,660 |

Leitura:

- O esquema do saltfines converge, com o refino, para os mesmos valores que a solução MUSCL (S1 salmoura 0,637 → 0,611 → 0,596, limite 0,574; S1 água doce 2,47 → 2,35 → 2,26, limite 2,09; S0 salmoura 2,73 → 2,60 → 2,49, limite 2,26; S0 água doce 6,24 → 6,85 → 7,32 → 7,60, limite 8,01). Não há indício de erro de código.
- Os valores limite são propriedade do **modelo contínuo** na configuração L = 10, τ = 0,2: com dx, dt → 0 a janela 0,2–0,8 L dá cerca de +0,57 % (S1/salmoura), +2,09 % (S1/água doce), +2,26 % (S0/salmoura) e +8,0 % (S0/água doce). Nenhum dos quatro cumpre 0,5 %, mesmo sem erro de discretização. A falha de `vf_code_spec` é, portanto, efeito pré-assintótico do problema contínuo (L/(v_f τ) finito), como o LEIAME já afirma na seção 6.1; o refino de malha só muda a amplitude que se mede a N = 800.
- O "aumento com o refino" de S0/água doce é a convergência, por baixo, para um transitório contínuo maior (+8,0 %) que o valor de N = 800 (+5,1 %). Mecanismo plausível: com ω_in = 0, Δc = 0,26 e Sa0 = 0,0109, a água que entra fica subsaturada por muito tempo (G = 0,103) e avança à velocidade v à frente da frente de Sa; nesse trecho a dissolução é limitada por Sa (φδ > Sa até x ≈ 4 com τ = 0,2), e o limite entre água subsaturada e saturada é uma descontinuidade de contato no modelo contínuo. A difusão numérica do upwind implícito suaviza esse contato e acelera a formação da onda; a convergência de contatos com esquemas de 1ª ordem é lenta, o que explica a sequência não monótona em N. Esta explicação do mecanismo é inferência da auditoria; os números das tabelas acima são medidos.
- Em todos os casos a velocidade assintótica é a RH: na janela dev o limite contínuo é 0,004 % (S1/salmoura) e 0,05–0,09 % (S1/água doce, S0/salmoura); S0/água doce ainda tem +1,4 % em 0,6–0,8 L de L = 10, coerente com a inclinação local de +1,6 % em 0,8–0,9 L citada no LEIAME e com 0,035 % em L = 40.

Consequência para a classe: nada muda nas aprovações. A classe D atribuída por exclusão é coerente com a convenção 2.6 pelo ramo "τ → τ/2" (o erro some com τ, e τ → 0 recupera o modelo de equilíbrio cuja solução é o choque de RH), não pelo ramo dx: em dx o erro converge para um valor não nulo. O LEIAME pode citar estes limites e retirar "a causa ... não foi identificada" e "sem valor limite" (S1/salmoura tem limite ≈ 0,57 %).

## 7. Novo: `salt_err_in` e a tolerância do Newton

O executor declarou não ter testado a hipótese porque isso exigiria alterar o resolvedor além de P1/P2. A auditoria rodou o pior caso (S1/B5c/LS1/N100/τ = 0,2) com o mesmo roteiro (P1, P2, `run_fixed`, `Probe`, `balances_with_inflow`) e apertou só a tolerância do objeto SNES em tempo de execução (`m.solver.snes.setTolerances(atol=1e-15, rtol=1e-14)`, nenhum arquivo do pacote editado; `snes_teste.py`):

| Tolerâncias SNES (rtol, atol) | n_cuts | salt_err_in | max abs(Δx_f) contra a série gravada |
|---|---|---|---|
| padrão (1e-9, 1e-11) | 0 | −1,495·10⁻¹¹ (idêntico ao gravado) | 0 |
| (1e-14, 1e-15) | 0 | 2,1·10⁻¹⁶ | 2,0·10⁻¹⁰ |

A hipótese do executor está confirmada: o fechamento de 10⁻¹¹ é a tolerância de parada do Newton, e não perda de conservação do esquema. A diferença de 2·10⁻¹⁰ em x_f é a mesma que a auditoria r2 encontrou entre a solução exata do esquema e o saltfines. O tratamento como desvio de especificação (reprovado, sem classe D/M/C/E) continua adequado; a afirmação "não testado" pode ser substituída por esta evidência. Observação: alterar a tolerância é uma intervenção de tempo de execução diferente de P1/P2; foi feita só na auditoria.

## 8. Pontos menores

1. **Classe M prevista pela matriz.** A aceitação da V05 diz que a falha de `|vf_code| ≤ 0,5 %` é "classe M". O executor atribui D e justifica na seção 6.1 (a forma fechada não é contradita; L = 40 dá RH), mas a troca não aparece como desvio numerado na seção 8. A justificativa é correta e as seções 6 e 4 desta auditoria a reforçam (o esquema é o declarado e o erro é do contínuo em L = 10); convém registrar a troca na seção 8.
2. **Desvio 10 e a regra de classe de `delta_estr`.** O desvio 10 diz que a regra de classe foi "aplicada sem exceção" e definida antes de ver o diagnóstico; a seção 12 admite que a extensão da regra a `delta_estr` foi escolhida depois de ver `delta_estr_diagL40_S0_fresh_LS1 = −2,53 %`. A informação está no documento, mas as duas frases devem ser compatibilizadas. A amplificação foi conferida: com v_f/v = 0,9085 em L = 40 (+0,238 %), G cai de 0,1034 para 0,1008, ou −2,5 %.
3. **Diagnósticos L = 40 que repetem rodadas de τ.** Por invariância de escala com fator 16, `S1_B5b_LS1_N1600_tau0.2_L40` e `S1_B5c_LS1_N1600_tau0.2_L40` são idênticas bit a bit (x_f/16 e t/16) a `S1_*_LS1_N1600_tau0.0125_L2.5` da r1 (o mesmo `salt_err_in`, 9,28·10⁻¹³ e 8,15·10⁻¹³). A rodada S1/salmoura/LS1 em L = 40 da r2 não trouxe informação nova; a contagem "11 diagnósticos L = 40" inclui duas cópias de rodadas de τ pequeno. O LEIAME já declara que τ e L são uma família de escala; basta citar estes dois pares.
4. **`rel_P` com n casado.** Com n_m = G_sf·Δm e o PHREEQC analítico, `rel_P` dos 8 casos `i_n_casado` é idêntico a `vf_code` da mesma rodada (conferido). O teste do PHREEQC propriamente dito está na inclinação medida (≤ 2,6·10⁻⁴ em N = 160). O uso do analítico está declarado na seção 4 do LEIAME.
5. **Ponte com a bateria.** A referência 0,51659/0,61031 é o valor local de M2 (mesma fórmula com o m_sat local), não o da bateria (0,51663/0,61033). A diferença (−8·10⁻⁵) está dentro da tolerância; a frase "iguais aos da bateria a 5,7·10⁻⁶" deveria dizer "iguais ao valor local de M2".
6. **"Sem ter chegado a um valor limite" (S1/salmoura).** Com ordem 0,86 nos três níveis finos, a extrapolação de Richardson dá cerca de 0,58 %, e a solução contínua da seção 6 dá 0,574 %. A frase pode ser trocada pelo valor limite.

## 9. O que se confirma

- Os `.pqi` e as saídas do PHREEQC são os declarados; todas as métricas do PHREEQC foram reproduzidas.
- As 70 rodadas usam os `Params` e os patches declarados, com `n_cuts = 0`, e são a solução do esquema discreto declarado (resolvedor próprio em C, ≤ 1,5·10⁻¹⁰ em x_f, inclusive nas rodadas novas da r2).
- Todas as métricas relatadas, em todas as janelas e no diagnóstico L = 40, coincidem com o recálculo independente; o veredito tem 135 linhas, 38 reprovadas.
- As referências analíticas (RH dos dois códigos, carga física, produto de três fatores, onda progressiva com cauda v_f τ e cabeça λ) foram re-derivadas e conferem.
- As correções exigidas na r2 foram feitas: a afirmação "converge para 2,86 %" foi retirada, o refino além de N = 800 foi feito com o próprio saltfines, e os critérios cruzados passaram a ser julgados na janela da matriz, com as versões dev como diagnóstico.
- As falhas na janela da matriz são efeito pré-assintótico do modelo contínuo com L = 10 e τ = 0,2 (seção 6); a velocidade assintótica é a RH, e a diferença física contra o PHREEQC é o produto de fatores estruturais (S1, classe E) mais calibração (S0, classe C).
