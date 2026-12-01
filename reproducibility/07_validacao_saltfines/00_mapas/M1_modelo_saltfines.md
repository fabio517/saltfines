# M1. Ficha do modelo saltfines e receitas de harness

Mapeamento para os projetistas de teste da validação saltfines x PHREEQC.
Fonte: leitura de todos os módulos de `co2-injection/participants/fabio_martins/saltfines`
(`parameters`, `state`, `kinetics`, `equations`, `observables`, `model`, `flow`,
`relperm`, `physics`, `cases`, `verification`, `uflutils`, `outputs`, `chemistry/README`,
`GUIA.md`, `README.md`) e de execuções reais no venv do Firedrake
(`OMP_NUM_THREADS=1`). Nenhum arquivo do pacote foi alterado.

Convenção de confiança: itens marcados **[testado]** foram executados e o resultado
numérico está citado; itens marcados **[derivado]** vêm da leitura do código e não foram
rodados.

Arquivos de apoio desta pasta (verificados):

| arquivo | função |
|---|---|
| `harness_saltfines.py` | biblioteca de harness: `build_model`, `set_state`, `run_fixed`, `snapshot`, `Probe`, `balances_with_inflow`, etc. |
| `selftest_harness.py` | cinco asserções que reproduzem os resultados desta ficha (25 s) |

Uso: `export OMP_NUM_THREADS=1` e `/home/labmec/Documentos/venv-firedrake/bin/python script.py`.
Dentro do script: `sys.path.insert(0, "<esta pasta>")` e `from harness_saltfines import *`
(o scipy existe no venv).

---

## 1. As nove leis de conservação

Escalas básicas do caso base: `L = 100`, `u = 1`, `phi0 = 0,30`, malha de 1000 células
(`dx = 0,1`). Tudo é adimensional e coerente entre si.

Forma discreta (`equations.build_residual`), por célula K e campo X:

```
[ (a X)^{n+1} - (a X)^n ] |K| / dt  +  soma_facetas [ u G_X(estado a montante) . n ]^{n+1}  -  S_X |K|  =  0
```

com `a = phi` (campos "por volume poroso") ou `a = 1` (campos "por volume total"), e o
resíduo de cada equação dividido por `scale` (apenas condicionamento do Newton). Fluxo
`G_X` avaliado a montante (upwind de composição, estado inteiro, não só a concentração).
As fontes `S_X` são taxas **por volume total de rocha por unidade de tempo**.

| campo | significado | base | acumulação | fluxo `G_X` | fonte `S_X` | condição inicial | fluxo de entrada |
|---|---|---|---|---|---|---|---|
| `C` | CO2 total (dissolvido + gasoso) | por vol. poroso | `phi C` | `F_C = f(1-w_g) + (1-f) chi` | 0 | 0 | `c_inlet` (padrão 1) |
| `Y` | sal dissolvido (vol. de sal) | por vol. poroso | `phi Y` | `psi_l Y` | `-cry + dis_susp + dis_ret` | `omega_0` | 0 |
| `A` | cristais de sal suspensos | por vol. poroso | `phi A` | `psi_salt A` | `+cry - dis_susp - ret_salt` | 0 | 0 |
| `M` | mineral dissolvido | por vol. poroso | `phi M` | `psi_l M` | `+gamma_diss r_d` | 0 | 0 |
| `P` | finos suspensos | por vol. poroso | `phi P` | `psi_fines P` | `+fines_release + detach - ret_fines` | 0 | 0 |
| `Sa` | sal cristalizado retido | **por vol. total** | `Sa` | imóvel | `+ret_salt - dis_ret` | 0 | n/a |
| `Sf` | finos retidos | **por vol. total** | `Sf` | imóvel | `+ret_fines` | 0 | n/a |
| `D` | poro criado por dissolução | **por vol. total** | `D` | imóvel | `+r_d` (sinal duplo) | 0 | n/a |
| `N` | finos ainda aderidos à rocha | **por vol. total** | `N` | imóvel | `-detach` | `sigma_ai` | n/a |

Ordem dos campos no espaço misto: `C, Y, A, M, P, Sa, Sf, D, N`
(`harness_saltfines.FIELDS`, `IDX`). Espaço: `DG0` em malha `IntervalMesh`.

Observações importantes:

* **Todas as frações são volumétricas nas equações**, mas os valores do caso base de
  `c_s` (0,26) e `omega_0` (0,13) vêm de fração mássica (26 wt%). A auditoria
  (`python -m saltfines chemistry`, 50 C / 150 bar, pitzer.dat) dá as conversões para
  volume de cristal: `c_s -> 0,14866`, `omega_0 -> 0,06513`, `c_g -> 0,02630`
  (volumétrico), fator sobre o sal depositado 1,996 **[testado]**
  (`unit_audit().corrections()` devolve exatamente `{c_s, omega_0, c_g}`; `c_w` e
  `c_e` não são corrigidos). `Params.from_json` aceita esse arquivo de calibração.
* O fluxo de entrada dos campos diferentes de `C` é o **fluxo fracionário**
  `G_X = psi_X X`, não a concentração; a entrada é imposta como fluxo, sem estado de
  entrada. `C = 1` na entrada significa vazão total toda de CO2 seco (não há água nem
  sal entrando). Em `u.n < 0` impõe-se o valor, em `u.n > 0` sai o estado interno.
* A água não tem equação. É o complemento de volume: `inv_water = phi (S_g w_g + S_l (1-chi) - Y)`.
  Seu balanço **não fecha** por construção (hipótese de velocidade total uniforme H3):
  `water_err ~ -4e-3` a 0,1 PVI e `+2e-2` a 0,35 PVI no caso base **[testado]**.
  Sal e finos fecham em 1e-12 a 1e-15 **[testado]**.
* Salvaguardas: `q_floor = 1e-3`, `s_min = 1e-3`, `phi_min = 0,2 phi0`, `phi_max = 1,05 phi0`.
  Solver: `newtonls`, busca linear `bt`, `rtol 1e-9`, `atol 1e-11`, `max_it 40`, LU direto.

### 1.1 Partição de volume e flash (`state.phase_state`)

```
phi   = max(phi0 + D - Sa - Sf, phi_min)            porosidade aberta ao fluido (por vol. total)
q     = max(1 - A - P, q_floor)                     fração do poro ocupada por gás+salmoura
z     = clip(C / q, 0, 1)                           fração de CO2 no fluido
s_hat = clip((z - c_g) / a, 0, 1),  a = 1 - c_w - c_g   saturação de gás normalizada (largura da janela bifásica a = 0,76)
S_g   = s_hat q ,   S_l = (1 - s_hat) q
chi   = min(z, c_g)                                 CO2 dissolvido por vol. de salmoura
w_g   = min(c_w, 1 - z)                             água por vol. de gás
```

Identidade `S_g (1 - w_g) + S_l chi = C` vale nos três regimes (salmoura, bifásico, seco).
Cristais e finos suspensos **ocupam poro** (`q = 1 - A - P`) e, por isso, reduzem `S_l`.
Consequência **[testado]**: num reator fechado a solubilidade efetiva é
`Y_eq = c_s S_l = c_s (1 - A - P)`, e não `c_s`. Com `Y+A = T0` fixo:
`Y_eq = c_s (1 - T0) / (1 - c_s)`.

Regimes: `z <= c_g` salmoura monofásica (`S_g = 0`); `c_g < z < 1 - c_w` bifásico;
`z >= 1 - c_w` gás seco (`S_l = 0`, `w_g` cai de `c_w` a 0 quando `z -> 1`).
`omega = min(Y / max(S_l, s_min), 1)` é só diagnóstico: satura em 1 na zona seca,
**mascarar** `S_l > 0,05` antes de usar.

### 1.2 Mobilidades e portadores

```
krg, krw  = Brooks-Corey(s_hat, 1 - s_hat);  s_gr = 0, s_wr = 0,558, n_g = 3,2, n_w = 2,9, krg_max = 0,3319, krw_max = 1
R_dmg     = 1 + beta_a Sa + beta_f Sf                  (beta_a = 1000, beta_f = 500: provisórios)
krg_eff   = krg / R_dmg^chi_d  (chi_d = gas_damage_split = 0 no caso base: sem efeito)
lam_g = krg_eff / mu_g (0,014),  lam_l = krw / mu_l (0,55),  lam_t = max(lam_g + lam_l, tiny)
f     = lam_g / lam_t                                   fluxo fracionário do gás
psi_l = (1 - f) / max(S_l, s_min)                       portador dos solutos (velocidade da água / u)
psi_g = f / max(S_g, s_min)                             portador do gás
psi_salt  = (1 - chi_gas_salt)  psi_l + chi_gas_salt  psi_g     (chi_gas_salt = 0: cristais viajam só na água)
psi_fines = (1 - chi_gas_fines) psi_l + chi_gas_fines psi_g     (chi_gas_fines = 1: finos viajam só no gás)
```

`krw = 0` para `s_hat >= 1 - s_wr = 0,442` (S_l <= 0,558 q): a salmoura residual é **imóvel**
e `psi_l = 0`, logo `Y`, `A` (com `chi_gas_salt = 0`) e `M` não são advectados fora da
região de salmoura móvel. Os finos (`chi_gas_fines = 1`) são transportados pelo gás
mesmo na zona seca. Velocidade intersticial de uma espécie no seu portador:
`v_X = u psi_X / phi`.

Consequência **[testado]**: no caso base `lambda_salt = 0` não muda nada (`Sa = 0,02941`,
skin 115,552 idênticos): os cristais nascem na zona de salmoura imóvel (`psi_salt = 0`)
e a retenção do sal é toda por **encalhe**. A filtração de sal só atua onde há salmoura
móvel.

### 1.3 Leis de taxa (`kinetics.compute_rates`), todas por volume total / tempo

Portas de capacidade de poro:

```
g_pore = clip((phi - phi_min) / (phi0 - phi_min))      fecha poro (retenção, re-precipitação)
g_rock = clip((phi_max - phi) / (phi_max - phi0))      abre poro (dissolução)
```

Sal (cinética de cristalização, relaxação com `tau_salt = 0,2`):

```
Psi      = phi (Y - c_s S_l)                           excesso de sal dissolvido, linear nas incógnitas
cry      = max( Psi, 0) / tau_salt
dis_susp = min( max(-Psi, 0), phi A ) / tau_salt        redissolve primeiro o suspenso
dis_ret  = min( max(-Psi - phi A, 0), Sa ) / tau_salt   depois o retido
```

`cry` **não** tem porta `g_pore`. O volume de sal é conservado 1:1 entre `Y`, `A` e `Sa`
(soma das fontes = 0). Inventário de sal: `phi (Y + A) + Sa`.

Captura (sal e finos, mesma lei; `X = A` ou `P`, `psi` e `chi` correspondentes):

```
lam_amp = 1 + b_lambda (Sa + Sf) / phi0                (b_lambda = 5)
theta_dry = clip(1 - S_l / sl_film)                    (sl_film = 0,02)
ret_X   = g_pore [ lambda_X lam_amp |u| psi_X X  +  (1 - chi_gas_X) phi X theta_dry / tau_strand ]   (tau_strand = 0,05)
```

com `lambda_salt = lambda_fines = 0,5` [1/L]. O segundo termo (encalhe) só existe com
`use_stranding = True` e só age sobre a fração que viaja na salmoura `(1 - chi_gas_X)`:
no caso base age integralmente nos cristais e nada nos finos.

Dissolução mineral (Wang et al. 2022), sinal duplo:

```
c_eq    = c_e chi / c_g                                (c_e = 0,015; = 0 se c_g = 0)
drive   = phi (c_eq S_l - M) / (eps_diss gamma_diss)   (eps_diss = 15, gamma_diss = 0,042)
r_d     = max(drive,0) g_rock + min(drive,0) g_pore    (dissolve com g_rock, re-precipita com g_pore)
solute_source = gamma_diss r_d ;   fines_release = alpha_diss max(r_d, 0)   (alpha_diss = 0,075)
```

Num reator fechado, `dM/dt = (c_eq S_l - M)/eps_diss` (relaxação exponencial de M ao
equilíbrio acidificado). `D` pode ficar negativo (re-precipitação).

Destacamento por menisco (MRF):

```
N_eq   = sigma_ai (1 - s_hat^b_mrf)                    (sigma_ai = 0,04, b_mrf = 1)
detach = max(N - N_eq, 0) / tau_men                    (tau_men = 0,1)
```

Em salmoura monofásica `s_hat = 0 -> N_eq = sigma_ai = N(0)`: destacamento nulo
**[testado]**.

### 1.4 Dano e skin (`observables`)

```
kc    = (phi/phi0)^n_kc [(1 - phi0)/(1 - phi)]^2         Kozeny-Carman (n_kc = 3)
kappa = k/k0 = kc / R_dmg^(1 - chi_d)                    (use_kozeny_carman = False -> kc = 1)
k_glob = |Omega| / integral(1/kappa dx)                  média harmônica no domínio
skin_k = integral( (1/kappa - 1) w_r dx ),   w_r = s/(r_w + s x),  s = (r_skin - r_w)/L     (Hawkins; integral(w_r dx) = ln(r_skin/r_w))
skin_ap= integral( (lam_t0/(kappa lam_t) - 1) w_r dx ),  lam_t0 = krw_max/mu_l          (inclui a mobilidade total)
RD     = 1 + skin_k / (ln(r_e/r_w) - 0,75)               r_w = 0,1; r_skin = 10; r_e = 500
RP = IP_ratio = 1/RD ;  FD = 1 - 1/RD ;  RD_ap análogo com skin_ap
J      = integral(1/(kappa lam_t) dx) / (mesmo no estado inicial)    razão de queda de pressão da coluna em série
```

`observables()` devolve: `t, pvi, k_glob, J, skin_k, skin_ap, RD, RD_ap, RP, FD,
IP_ratio, water_err, salt_err, fines_err`. Campos para perfil (`m.field`/`m.profile`):
`C Y A M P Sa Sf D N S_g S_l s_hat omega phi kappa lam_t`.

Referências do caso base (200 células, 0,1 PVI): `skin_k = 53,947`, `k_glob = 0,3357`,
`RD = 7,945`, `salt_err = 1,7e-12` **[testado]**; valores idênticos (todas as casas) ao
`tests/reference_v3.json` do pacote, 153 passos.

Convergência de malha do `skin_k` (dt controlado, base): 0,1 PVI: 100 cél 54,34, 200
cél 53,95, 400 cél 52,89, 1000 cél 51,27; 0,35 PVI: 200 cél 121,74, 400 cél 117,91,
800 cél 115,18, 1000 cél 114,50 **[testado]**. Ordem observada ~0,5 (choque, upwind de
1ª ordem, ver GUIA).

---

## 2. Tempo, espaço e passo

### 2.1 Escalas

* `pvi = t u / (phi0 L) = t / 30` no caso base (`Params.pvi_scale = 1/30`). 1 PVI = t 30.
  `advance_to_pvi(pvi)` chama `advance_to(pvi / pvi_scale)`.
* Velocidade intersticial total (salmoura monofásica): `v = u/phi0 = 3,333`. Tempo de
  trânsito de L: 30.
* Número de Courant por portador: `Cr_X = u psi_X dt / (phi dx)`. Total: `Cr_tot = u dt/(phi0 dx)`
  (`harness_saltfines.courant(m, dt)`). Para `dt_max = 0,02`: `Cr_tot = 0,667` com
  1000 células (`dx = 0,1`), 0,133 com 200 células (`dx = 0,5`).
* Medido no caso base (400 células, `dt = 0,02`): `Cr_g` e `Cr_fines` máximos ~1,18;
  `Cr_l` ~0,29 **[testado]**. O esquema é implícito: Cr > 1 é permitido, mas o Newton
  falha em Cr_tot alto no início (ver 2.3).
* Difusão numérica do esquema (Euler implícito + upwind): **[testado]** para o
  traçador, `alpha_num` (dispersividade) = `dx (1 + Cr)/2`, isto é `D_num = v dx (1+Cr)/2`.
  Perfil de `Y` do traçador coincide com `Y = omega_0 * 0,5 * erfc((v t - x)/(2 sqrt(D_num t)))`
  com erro máximo 1,6e-3 (1,2% da amplitude) a Cr = 0,667, 200 células, t = 15.
  No limite Cr -> 0, `alpha_num -> dx/2` (valor do modelo de células misturadas do PHREEQC
  **[derivado]**, não comparado).

### 2.2 O que controla o `dt`

Parâmetros: `dt_init = 5e-3`, `dt_min = 1e-7`, `dt_max = 2e-2`. Controlador
(`Model.step`):

* o passo pedido é limitado a `[dt_min, dt_max]`;
* Newton falha (`ConvergenceError`): restaura o estado, `dt *= 0,5`, repete; abaixo de
  `dt_min` levanta `RuntimeError("Newton falhou com dt < dt_min ...")`; cada corte
  incrementa `n_cuts`;
* sucesso: `dt_next = min(1,4 * dt_next, dt_max)` (cresce a partir do próprio `dt_next`, não
  do passo curto de fechamento); após falha, `dt_next` = passo reduzido.

Medido: de `dt_init = 0,005` o passo chega a `dt_max` no 6º passo
(0,005; 0,007; 0,0098; 0,01372; 0,01921; 0,02) **[testado]**. Resultado: o número de
passos independe da malha: 153 passos a 0,1 PVI e 528 a 0,35 PVI (~1500 por PVI) para
100 a 1000 células, zero cortes **[testado]**.

`advance_to(t_end)`: se `restante <= 1,05 dt` fecha em um passo; se `< 2 dt` usa
`0,5 restante`; logo o último(s) passo(s) **não** têm o `dt` nominal. Para
`dt_max = dt_init = 0,1` e `advance_to(1,05)` os passos foram `0,05, 0,05, 0,07, 0,098,
0,1...` (o primeiro passo falhou e foi cortado) **[testado]**.

### 2.3 Como forçar `dt` fixo **[testado]**

Receita (já em `harness_saltfines.py`): `dt_init = dt_max = dt` e laço próprio com
`m.step(dt)`; não usar `advance_to`.

```python
from harness_saltfines import *
p = fixed_dt_params(Params(mesh_cells=200, c_inlet=0.0), 0.1)   # dt_init = dt_max = 0.1
m = build_model(p)
run_fixed(m, 150, 0.1)           # exatamente 150 passos; m.t = 15.0
assert m.n_cuts == 0             # se > 0 o dt efetivo deixou de ser fixo
```

Pontos de atenção:

* `m.step(dt_alvo)` com `dt_alvo > dt_max` é truncado em `dt_max`; `run_fixed` recusa.
* Corte por falha do Newton viola o `dt` fixo (`n_cuts > 0`). Para detectar com exceção,
  usar `dt_min = dt_max = dt`: a primeira falha levanta `RuntimeError` **[testado]**.
* Estabilidade do Newton **[testado]**: no caso base (injeção de CO2, 25 primeiros passos)
  `n_cuts = 0` para `Cr_tot <= 0,33` em qualquer malha (`dt` 0,005 a 0,05 em dx = 0,5;
  0,005 e 0,01 em dx = 0,1), 1 corte a `Cr_tot = 0,667` (dx = 0,5 com `dt = 0,1`;
  dx = 0,1 com `dt = 0,02`), 14 cortes a 1,67 e 39 a 3,33 (dx = 0,1). Para dt fixo sem
  cortes desde o primeiro passo use `Cr_tot <= 0,3` na injeção de CO2 com frente; no
  traçador monofásico `Cr_tot = 0,667` passa sem cortes. Com o controlador (rampa a partir
  de `dt_init`), `Cr_tot = 0,667` (1000 células, `dt_max`) roda sem cortes: o corte vem de
  saltar direto para o `dt` grande no estado inicial.
* O `dt` do `Model` controla também a precisão no tempo: o esquema é de 1ª ordem
  (erro 4x menor quando `dt` cai 4x, ver 3.d reator fechado).

### 2.4 Escalas de comprimento cinéticas (`m.length_scales()`)

Para o caso base: cristalização `u tau_s/phi0 = 0,667`; filtração `1/lambda = 2`;
dissolução `u eps_diss gamma_diss/phi0 = 2,1`; destacamento 0,333 (regularização, não
limita). Regra do pacote: `dx <= l/5`; `m.cells_recommended(5)` dá a malha mínima
(limitante: cristalização). Com 200 células `dx = 0,5` a cristalização (0,667) tem
1,33 célula: **não resolvida**; com 1000 células, 6,7 células **[derivado]**.
Frente seca em malha grossa fica difusa (ver 3.e).

---

## 3. Receitas de isolamento (todas testadas, <= 200 células)

Cabeçalho comum:

```python
import sys; sys.path.insert(0, "/home/labmec/Documentos/hidro-geo-quim/CCS_Injetividade/07_validacao_saltfines")
from harness_saltfines import *
from saltfines import physics
```

### 3.a Deslocamento monofásico / traçador conservativo **[testado]**

`c_inlet = 0` injeta salmoura (fluxo de CO2 nulo) com `Y` de entrada nulo: água doce
varrendo salmoura de salinidade `omega_0`. `Y` vira traçador ideal.

```python
dt = 0.1
p = fixed_dt_params(Params(mesh_cells=200, c_inlet=0.0), dt)   # Cr_tot = 0.667
m = build_model(p); pr = Probe(m)
run_fixed(m, 150, dt, on_step=pr)                              # t = 15 (0.5 PVI), 7 s
s = snapshot(m)
```

Verificações (resultados medidos): `C, A, M, P, Sa, Sf, D, S_g` identicamente 0;
`N = sigma_ai` exato (nenhum destacamento); `kappa = 1`, `phi = 0,3`; todas as taxas
(`r_cry, r_dis_*, r_ret_*, r_dissolution, r_detach, ...`) iguais a 0;
`skin_k = 0`; `salt_err = -1e-15`; `inventories(m)["Y"] = 1,95` (metade do domínio lavado) e efluente acumulado
`pr.out["Y"] = 1,95` (= `omega_0 u t`). Por quê nada reage: sem CO2 `chi = 0` (`c_eq = 0`, `M = 0`:
`drive = 0`); `Psi = phi (omega_0 - c_s) < 0` com `A = 0` e `Sa = 0`: nenhuma redissolução;
`s_hat = 0 -> N_eq = N`: `detach = 0`.

Traçador com sal: o fluxo de entrada de `Y` pode ser não nulo (3.c). `omega_0` é só o
valor inicial de `Y` (com `S_l = 1`).

### 3.b Como desligar cada mecanismo

Catálogo `saltfines.physics` (`physics.disable(*nomes)`, `physics.only(*nomes)`,
`physics.closure`, `physics.silenced_fields`, `physics.active(p)`):

| mecanismo | parâmetros que o desligam | zera (contrato; conferido) |
|---|---|---|
| `deslocamento` | não desligável (é o escoamento) | |
| `dissolucao_co2` | `c_g = 0` | `M, D` [testado] |
| `evaporacao` | `c_w = 0` | `A, Sa` [testado] |
| `precipitacao_de_sal` | `omega_0 = 0` | `Y, A, Sa` [testado] |
| `filtracao_de_sal` | `lambda_salt = 0` | nada; **no caso base não muda nada** [testado] |
| `encalhe` | `use_stranding = False` | nada: `A` (suspenso) passa a ser 0,1028 e `Sa = 0` [testado] |
| `dissolucao_mineral` | `c_e = 0` | `M, D` [testado] |
| `liberacao_de_finos` | `alpha_diss = 0` | nada (menisco ainda libera) |
| `inventario_de_finos` | `sigma_ai = 0` | `N` [testado] (também mata o menisco) |
| `destacamento_por_menisco` | `use_meniscus = False` | nada; `N` fica em `sigma_ai` |
| `filtracao_de_finos` | `lambda_fines = 0` | nada: `Sf = 0` no caso base [testado], `P` sobe |
| `arraste_pelo_gas` | `chi_gas_fines = 0` | nada (finos vão para a água) |
| `amplificacao_da_filtracao` | `b_lambda = 0` | nada |
| `dano_por_sal` / `dano_por_finos` | `beta_a = 0` / `beta_f = 0` | nada (só `kappa`) |
| `kozeny_carman` | `use_kozeny_carman = False` | nada |
| `dano_seletivo_ao_gas` | `gas_damage_split = 0` (já é o padrão) | |

Os 16 desligamentos individuais foram simulados (perfil rápido do pacote: domínio 12,
120 células, 153 passos, `t = 3`) e a coluna "zera" conferida nos 5 casos em que
há contrato. Skin do perfil rápido com cada mecanismo desligado (completo = 115,55):
sem `dano_por_sal` 33,6; sem `dano_por_finos` 83,2; sem `kozeny_carman` 83,0; sem
`encalhe` 28,7; sem `evaporacao` 14,0; sem `precipitacao_de_sal` 27,9; sem
`destacamento_por_menisco` / `inventario_de_finos` 73,2; sem `dissolucao_co2` 138,5;
sem `dissolucao_mineral` 124,8; sem `arraste_pelo_gas` 258,7; sem `filtracao_de_finos`
73,0; sem `amplificacao` 112,2; sem `liberacao` 113,8.

Dois processos **não** têm interruptor: o transporte dos cristais suspensos e a
precipitação na secagem (consequência do balanço). Desliga-se tirando o sal
(`omega_0 = 0`) ou a evaporação (`c_w = 0`).

Casos isolados prontos (`saltfines.cases`): a escada (`imiscivel, miscivel, secagem,
sal_movel, sal_retido, sal_danoso, rocha_dissolve, finos_livres, finos_retidos,
completo`), `so_sal`, `so_finos`, `sem_acoplamento`, `sem_dano`, `equilibrio`
(`tau_salt = tau_strand = 0,005`), `calibrado`. Executar:
`cases.run(cases.get("secagem"), quick=True)`; cada degrau tem invariantes
(`r.failures()`); os seis rodados (imiscivel, miscivel, secagem, sal_movel, sal_retido,
completo) passaram todas **[testado]**.

Isolamentos úteis para PHREEQC:

* `physics.only("evaporacao", "precipitacao_de_sal")` (+ `omega_0` desejado): evaporação
  + cristalização, sem retenção (os cristais ficam suspensos) e sem finos, sem CO2
  dissolvido (`c_g = 0`; **atenção**: `only` também desliga `dissolucao_co2` e portanto
  zera `c_g`, mudando a janela bifásica `a = 1 - c_w`). Para manter `c_g`, usar
  `Params(**physics.disable(...))` apenas com o que se quer desligar, ou
  `physics.only("dissolucao_co2", "evaporacao", "precipitacao_de_sal")` (mantém `c_g`).
* Só equilíbrio gás-salmoura sem evaporação nem sal: `physics.only("dissolucao_co2")`
  (equivale ao degrau `miscivel` da escada); deslocamento imiscível puro:
  `physics.disable(*physics.SWITCHABLE)` (degrau `imiscivel`).

### 3.c Entrada e estado inicial não padrão, sem editar o pacote **[testado]**

Dois canais, ambos em `harness_saltfines.py`.

**(P1) Fluxo de entrada e valor inicial uniforme por campo** antes de construir o `Model`:
`Equation` é um dataclass congelado; `build_model` troca, apenas durante a construção,
as entradas de `saltfines.equations.EQUATIONS` e do alias `saltfines.model.EQUATIONS`
por cópias `dataclasses.replace(eq, inlet=..., initial=...)`, e restaura tudo ao sair
(conferido: `equations.EQUATIONS[1].inlet(p) == 0` depois). É a forma mais limpa: o fluxo
de entrada é uma `fd.Constant` embutida no resíduo na construção, então não dá para mudá-lo
depois (sem entrada variável no tempo).

```python
# (1) injeção de salmoura mais salina (Y_in = 0,20) em aquífero com omega_0 = 0,05
p = fixed_dt_params(Params(mesh_cells=100, domain_length=50.0, c_inlet=0.0, omega_0=0.05), 0.1)
m = build_model(p, inlet={"Y": 0.20}); pr = Probe(m)
run_fixed(m, 100, 0.1, on_step=pr)
balances_with_inflow(m, pr)["salt_err_in"]      # -2.5e-16 ; m.balance_errors()["salt_err"] = 2.67 (ignora influxo)

# (2) injeção de finos na água (finos acompanham a salmoura: chi_gas_fines = 0)
p = fixed_dt_params(Params(mesh_cells=100, domain_length=50.0, c_inlet=0.0,
                           chi_gas_fines=0.0, sigma_ai=0.0), 0.1)
m = build_model(p, inlet={"P": 1e-3}); pr = Probe(m)
run_fixed(m, 100, 0.1, on_step=pr)              # razão entre células vizinhas de Sf ~0,78 a 0,79 (exp(-lambda_fines dx) = 0,7788 sem amplificação); fines_err_in = 2e-14

# (3) cristais suspensos A e mineral dissolvido M injetados: inlet={"A": 0.01, "M": 0.005}
#     A: Sa depositado na entrada (4,8e-4), salt_err_in = -1.9e-12.  M relaxa a c_eq S_l = 0 (r_d < 0, D < 0).
```

Pontos de atenção:

* `inlet` é **fluxo fracionário** `G_X = psi_X X`. Em salmoura com portador `psi_l = 1`
  (monofásico, `chi_gas_*` irrelevante para Y) é a concentração. Para os finos com o
  padrão `chi_gas_fines = 1` o portador é `psi_g = f/S_g = 0` em salmoura: **os finos não
  se movem em fase única**, por isso `chi_gas_fines = 0` em (2).
* `Model.balance_errors()` **não contabiliza influxo**: `salt_err` e `fines_err` só fecham
  com influxo nulo. `balances_with_inflow(m, pr)` inclui o influxo (`pr.inn`), normalizado
  pela maior parcela (o denominador do Model é `|inv0|` e explode quando o inventário
  inicial é nulo: `fines_err = 1e28` com `sigma_ai = 0`). `water_err` não tem sentido com
  `c_inlet < 1` (o influxo de água não é contado).
* `initial=` aceita valores fora do que `Params` valida (por exemplo `Y = 0,40 > c_s`).

**(P2) Estado inicial não uniforme (ou qualquer valor) depois de construir:** escrever nas
`Function` do `Model` e reiniciar as referências de balanço.

```python
p = fixed_dt_params(Params(mesh_cells=100, domain_length=50.0, c_inlet=0.0), 0.1)
m = build_model(p)
set_state(m, Sa=lambda x: np.where(x < 10, 0.05, 0.0),      # sal retido nos primeiros 10
              M=0.002,                                      # mineral dissolvido inicial
              C=lambda x: np.where(x > 40, C_from_sg(p, 0.3), 0.0))   # S_g = 0,3 nos últimos 10
# set_state escreve m.Z.subfunctions[i].dat.data, copia Z -> Z_old e REINICIA m._inv0, m._dp0, m._accum, m.t
```

Resultado medido: `S_g` máx 0,3 (exato), `phi` mín 0,25, `kappa` mín 0,0099, e depois de 20
passos de água doce `salt_err = 2e-14` (o `Sa` inicial redissolve rápido: `Sa[0]` de 0,05 a
1,5e-5 em t = 2, redissolução pela água doce com `tau_salt = 0,2`). **Sem a reinicialização
das referências, os `*_err` e `J` ficam sem sentido** (`_inv0` e `_dp0` são fixados na
construção). Em sequência de células a ordem de `dat.data` é a de `m.x`; para perfis em ordem
de x usar `m.order`.

Auxiliares de estado coerente: `C_from_sg(p, S_g, A, P)`, `Y_from_omega(omega, S_l)`,
`residual_brine_state(p, S_l=None, omega=None)` (devolve `{"C","Y"}` para salmoura
residual imóvel; padrão `S_l = s_wr`).
Lembrete: `Y = omega S_l`; o padrão `Y = omega_0` corresponde a `S_l = 1`.

### 3.d Extração de dados

Todas as funções abaixo estão em `harness_saltfines.py` e foram executadas.

| necessidade | como | detalhe |
|---|---|---|
| centros de célula | `m.x[m.order]` ou `x_centres(m)` | `x_i = (i + 0,5) dx`; célula 0 é a da entrada |
| perfil de campo/saturação | `m.profile("S_g","S_l","omega","A","Sa")` | já ordenado em x; inclui `x` |
| perfil de tudo + taxas + portadores | `snapshot(m)` | chaves: campos, `S_g S_l s_hat omega phi kappa lam_t`, `z chi w_g f psi_l psi_g psi_salt psi_fines krg krw`, `r_cry r_dis_susp r_dis_ret r_ret_salt r_ret_fines r_dissolution r_solute_source r_fines_release r_detach r_g_pore r_g_rock r_theta_dry` |
| qualquer expressão UFL | `cell_values(m, expr)` | interpola em DG0 |
| histórico temporal | laço `m.advance_to_pvi(x)` (ou `run_fixed(..., on_step=...)`) + `m.observables()` | `Model` não guarda histórico; `outputs.Recorder` grava CSV/VTK/PNG se preciso |
| inventários por campo | `inventories(m)` | `phi X dx` (campos por poro) ou `X dx`; unidade = volume x comprimento adimensional; inclui `water` |
| inventário e saída do modelo | `m.diag.assemble("inv_salt")`, `m._accum["out_salt"]` | `salt = Y+A+Sa`, `fines = P+Sf+N`; `m.diag.forms` lista as formas |
| efluente em x = L por espécie | `Probe`; `pr.out[campo]`, `pr.hist[-1][campo]` | fluxo volumétrico `u G_X` em x = L (instantâneo e acumulado `dt * forma(estado novo)`, mesma regra do Model); campos `C Y A M P water` |
| influxo em x = 0 | `pr.inn[campo]` | `dt u G_inlet` |
| erros de balanço | `m.balance_errors()`; `balances_with_inflow(m, pr)` | |
| observáveis de dano | `m.observables()` | `skin_k, skin_ap, RD, RD_ap, RP, FD, IP_ratio, J, k_glob` |
| posição da frente seca | `dry_front(m)` | maior x com `S_l < 2 sl_film` (convenção de `cases.run`); resolução = dx |
| Courant | `courant(m, dt)` | |

Exemplo medido (`Probe`, caso base, 100 células, PVI 0,9, `dt` adaptativo): CO2 chega a
x = L perto de 0,36 a 0,4 PVI (`out C` = 3e-16 em 0,35; 0,54 em 0,4; 13,2 em 0,9); fluxo
de água efluente acumulado igual a `(1 - omega_0)` vezes o volume deslocado
(1,305 a 0,05 PVI) **[testado]**.

Uso com `dt` adaptativo e `Probe` (o `Probe` acumula por passo efetivo): envolver `m.step`:

```python
orig = m.step
def step(dt=None):
    got = orig(dt); pr(m, got); return got
m.step = step
m.advance_to_pvi(0.1)
```

### 3.e Célula 0D e frente de secagem

**Célula fechada com vazão (evaporação de salmoura imóvel por gás seco)** **[testado]**.
Pelo upwind, a célula 0 (entrada) de qualquer malha é um reator autônomo: seu histórico não
depende das demais. Medido: `|hist(2 células) - hist(20 células)|` = 0 (dx igual).
Receita: estado inicial de salmoura residual, `c_inlet = 1`, ler a célula 0:

```python
off = physics.only("evaporacao", "precipitacao_de_sal")       # atenção: c_g = 0 aqui
p = fixed_dt_params(Params(mesh_cells=2, domain_length=1.0, c_inlet=1.0, **off), 0.05)   # dx = 0,5
m = build_model(p, initial=residual_brine_state(p))           # C e Y de S_l = s_wr = 0,558, omega_0
run_fixed(m, 60, 0.05)
S_l0 = m.field("S_l")[m.order][0]; Y0 = m.field("Y")[m.order][0]; A0 = m.field("A")[m.order][0]
```

Medido (dx = 0,5): `S_l` da célula 0 = 0,529 (t 0,05), 0,355 (0,35), 0,171 (0,65), 0 (0,95);
`Y` cai a 0,0235 em t = 0,95 e a 0,0001 em t = 2,15 (atraso cinético `tau_salt = 0,2`,
não é instantâneo); `A` final = 0,07254 (esperado `omega_0 s_wr = 0,07254`: **teto do sistema
fechado**). `omega` do diagnóstico satura em 1 na zona seca.

Tempo de secagem da célula (balanço de CO2: `C` vai de `c_g + (1-S_l0) a` a `1 - c_w`, com
fluxo líquido `u c_w` entrando): `t_dry = phi0 dx S_l0 (1 - c_w - c_g) / (u c_w)`.
Com `c_g = 0`, `dx = 0,5`: 0,963 **[derivado]**; medido por extrapolação linear de `S_l`
(taxa medida -0,58 por unidade de tempo contra -0,58 prevista) 0,93 a 0,95, e `S_l = 0`
em t = 0,95 **[testado]**.
O tempo de residência escala com `dx`: para outro tempo de secagem basta mudar `dx` ou `u`.

**Frente de secagem 1D** **[testado]**, mesma configuração com `mesh_cells = 200` ou `400`,
`domain_length = 100`: frente cresce linearmente com velocidade (medida por inventário de
água líquida `integral(1 - S_l/s_wr) dx`) 0,508 (200 células, dx = 0,5) e 0,496 (400
células, dx = 0,25), por unidade de tempo, constante de t = 10 a 30. Previsão por
Rankine-Hugoniot de `C` (caso `c_g = 0`, uma só onda):
`v = u (1 - F_C,antes) / (phi0 (C_seco - C_antes))`, com `F_C,antes = 1 - c_w`, `C_antes = c_g + (1 - S_l0)(1 - c_w - c_g)`
e `C_seco = 1 - omega_0 S_wr` (os cristais ocupam poro: `q = 1 - A`). Para `c_g = 0`:
`v = 0,512` **[derivado]**, 3% acima do medido em 400 células (a diferença cai com o
refino). O limiar `S_l < 2 sl_film` dá posições ~0,25 a 0,5 abaixo (resolução de célula).
No caso base completo (injeção de CO2, 400 células) a frente por limiar fica em
0,375, 1,375, 2,125, 2,875, 3,875, 4,625, 5,375 para PVI 0,05 a 0,35 (velocidade ~0,5 por
unidade de tempo) **[testado]**.

**Reator fechado sem fluxo (`u_darcy = 0`)** **[testado]**: o modelo roda com
`u_darcy = 0` (sem validação contra isso): não há advecção nem entrada; sobram só as
cinéticas. Para células sem fluxo, `mesh_cells >= 2` e a cinética de cristalização
isolada fica verificável contra solução analítica.

```python
p = Params(mesh_cells=2, domain_length=1.0, u_darcy=0.0, c_inlet=0.0,
           **physics.only("evaporacao", "precipitacao_de_sal"))
m = build_model(fixed_dt_params(p, 0.005), initial={"Y": 0.40})   # supersaturado (c_s S_l = 0,26)
run_fixed(m, 80, 0.005)
# analítico: Y(t) = Yeq + (T0 - Yeq) exp(-(1 - c_s) t / tau_salt),  Yeq = c_s (1 - T0)/(1 - c_s),  T0 = Y + A
```

Erro em t = 0,4: +2,31e-3 (dt = 0,02), +5,86e-4 (0,005), +1,47e-4 (0,00125): ordem 1
exata em `dt`, `Y + A` conservado, `salt_err ~ 1e-15`. Redissolução: `A0 = 0,1, Y0 = 0,05` (subsaturado)
decai como `A = A0 exp(-t/tau_salt)` (`dis_susp` limitado por `phi A`): A = 7,2e-4 em t = 1.
Não há PVI neste caso (`pvi_scale = 0`): usar `advance_to(t)`.

---

## 4. Custo computacional (1 CPU, `OMP_NUM_THREADS=1`) **[testado]**

Medições com 8 processos em paralelo na mesma máquina (24 CPUs); sozinho o caso 200
células / 0,1 PVI levou 9,2 s de marcha + 0,6 s de construção (compilação dos formulários
inclusa, ~10 s totais; 11,4 s com contenção).

| células | dx | s por passo | 0,1 PVI (153 passos) | 0,35 PVI (528 passos) | skin_k 0,1 / 0,35 PVI |
|---|---|---|---|---|---|
| 100 | 1,0 | 0,066 | 10 s | n/m | 54,34 / n/m |
| 200 | 0,5 | 0,074 | 11 s | 34 s | 53,95 / 121,74 |
| 400 | 0,25 | 0,12 | 20 s | 62 s | 52,89 / 117,91 |
| 800 | 0,125 | 0,245 | n/m | 129 s | n/m / 115,18 |
| 1000 | 0,1 | 0,32 | 54 s | 170 s | 51,27 / 114,50 |

Regras de bolso: custo = passos x s/passo; passos ~ 1500 por PVI (dt_max = 0,02,
independente da malha); s/passo ~ 0,06 s (<= 200 células) a 0,32 s (1000 células),
aproximadamente linear acima de 200. Cortes (`n_cuts`) = 0 em todos. Rodar até 1 PVI com
100 células custa ~ 100 s (0,9 PVI: 1353 passos, medido). Traçador monofásico, 200 células,
150 passos de dt fixo: 7 s. Autoteste do harness: 25 s. Rodadas em paralelo são viáveis
(`xargs -P`): 16 rodadas de ~30 s simultâneas funcionaram sem problema (24 CPUs).

---

## 5. Armadilhas e limitações encontradas

1. `Model.balance_errors()` ignora influxo e a fonte de sal; com `inlet` não nulo ou
   estado inicial reescrito sem `reset_references`, os erros reportados são artefato.
2. `omega` (diagnóstico) satura em 1 na zona seca; usar `Y/S_l` mascarado.
3. Os cristais suspensos reduzem `S_l` (`q = 1 - A - P`): a solubilidade efetiva em
   fração do poro é `c_s (1 - A - P)`, não `c_s`.
4. A filtração de sal não tem efeito no caso base (`lambda_salt = 0` idêntico); a retenção
   do sal é só encalhe (`tau_strand`, `sl_film`).
5. `physics.only(...)` sempre desliga `dissolucao_co2` (`c_g = 0`) a menos que seja pedido.
   Isso altera a janela bifásica `a = 1 - c_w - c_g` e as frentes. Idem `precipitacao_de_sal`
   (`omega_0 = 0`) elimina `Y` do aquífero.
6. `Params.__post_init__` exige `omega_0 <= c_s` e `c_g + c_w < 1`, mas `initial=` e `set_state`
   escapam dessa validação.
7. O fluxo de entrada de `P`, `Y`, `A`, `M` é fluxo fracionário; sem CO2 (`c_inlet = 0`) o
   portador dos finos com o padrão `chi_gas_fines = 1` é nulo.
8. Constantes `c_g`, `c_w`, `c_s` são fechamentos fixos (não variam com a salinidade nem com
   a atividade da água); `c_w = 0,08` é um valor agregado, o físico é ~0,002 (massa).
9. Com 200 células (`dx = 0,5`) a cristalização (0,667) e o destacamento (0,333) não são
   resolvidos; 1000 células resolve a primeira com 6,7 células. Sensibilidade do skin à
   malha na seção 1.4 (4 a 7% entre 200 e 1000 células).
10. O pacote é somente leitura: não importar `saltfines` a partir do diretório do pacote com
    `PYTHONDONTWRITEBYTECODE` indefinido gera `__pycache__` ali; usar o import editável do venv
    (`from saltfines import ...` funciona de qualquer diretório).
