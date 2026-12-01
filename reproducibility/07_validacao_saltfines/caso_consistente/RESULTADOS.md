# Caso termodinamicamente consistente (TC): resultados das rodadas

**Data:** 20/10/2026. **Pacote:** saltfines `28ee03a` com o caso padrão trocado (TC-B; alterações locais de 16/10/2026, sem mudança nas equações nem no solver). Nenhum patch de tempo de execução.

As previsões e os critérios foram fixados antes das rodadas, em [PROPOSTA.md](PROPOSTA.md) (seção 5). Os números vêm de `analisa_tc.py` (`resultados/metricas_tc.json` e `resultados/criterios_tc.md`), e as figuras da tese, de `figuras_tc.py` (`thesis/Figures/tc-*.pdf`).

## 1. Rodadas

| id | o que é | malha | horizonte | tempo |
|---|---|---|---|---|
| TC-A | só sal e secagem (c_e = 0, σ_ai = 0) | L = 100, 1000 células | 10 PVI, amostras a cada 0,25 | 20,1 min |
| TC-B | modelo completo = caso padrão do pacote | L = 100, 1000 células | 10 PVI, amostras a cada 0,25 | 22,0 min |
| TC-A_L12_N120_dt0.02 | TC-A truncado (identidade de truncamento) | L′ = 12, Δx = 0,1, Δt ≤ 0,02 | t = 300 | 16,5 min |
| TC-A_L12_N240_dt0.02 | refino em Δx | Δx = 0,05 | t = 300 | 18,0 min |
| TC-A_L12_N120_dt0.01 | refino em Δt | Δt ≤ 0,01 | t = 300 | 27,1 min |
| TC-A_L12_N240_dt0.01 | refino conjunto | Δx = 0,05, Δt ≤ 0,01 | t = 300 | 28,6 min |
| TC-A_L12_N480_dt0.005 | tendência do sal fantasma | Δx = 0,025, Δt ≤ 0,005 | t = 300 | 53,7 min |
| TC-B_V12B_N800 | protocolo do caso base do V12 | 800 células | 0,42 PVI | 3,3 min |
| TC-B_V12L_N400 | protocolo das rodadas longas do V12 | 400 células | 10 PVI | 17,7 min |

Antes delas rodou a suíte de testes 1D do pacote: 214 testes rápidos e 59 lentos passaram; os pulados exigem `phreeqpython` ou a malha do five-spot 2D.

## 2. Núcleo termodinâmico (TC-A) contra os critérios a priori

| # | Grandeza | Previsto | Medido | Critério | Atende |
|---|---|---|---|---|---|
| 1 | salinidade bifásica Y/S_ℓ | 0,063421 (PHREEQC) | 0,063419 (forma fechada do modelo a 1,5·10⁻¹³) | 0,1 % | sim |
| 2 | ω/c_s no início da cristalização | 1 | 0,9978 a 1,0019 (Δt ≤ 0,02); 0,9989 a 1,0009 (Δt ≤ 0,01 com Δx = 0,1); o intervalo escala com Δt/Δx | 0,1 % | não (D) |
| 3 | velocidade da frente seca (por PVI) | 0,2865 a 0,3065 | 0,2959 | no intervalo | sim |
| 3b | contra Rankine–Hugoniot do CO₂ com os estados medidos | 0,2967 (lei a priori, estados medidos) | −0,27 % (−0,11 % com Δx/2, −0,05 % com Δx/4) | 10⁻³ | não (D) |
| 4 | CO₂ por água na frente, com a água em S_wr (como no V09, critério a priori) | cadeia do V09 | +4,5 % (+1,4 % com a água medida à frente e sua drenagem, correção a posteriori) | 2 % | não |
| 5 | patamar de sal | perto do teto 0,010617 (a priori); RH do V10 com o estado medido: 0,010949 | 0,010972 (+0,21 % da RH; +3,3 % do teto) | 2 % | sim |
| 6 | sal cristalizado depois de S_ℓ = 0, ϑ_V | ≤ 0,05 com Δx e Δt refinados | 0,033 (malha padrão); 0,078 e 0,178 com Δx/2 e Δx/4 | 0,05 | não (M) |
| 7 | defeito de água | ≤ 10⁻³ | 3,78·10⁻⁵, igual ao volume de CO₂ em excesso a 3·10⁻⁶ | 10⁻³ | sim |
| 8 | balanço de sal | ≤ 10⁻¹⁰ | 1,15·10⁻¹⁰ (6·10⁻¹² a 2,8·10⁻¹⁰ nas rodadas refinadas) | 10⁻¹⁰ | não (S) |
| 9 | refino de v_D e do patamar | ≤ 2 % | v_D: −0,01 %, −0,21 %, −0,23 % (−0,84 % com Δx/4); patamar: 4·10⁻⁶, −0,11 %, −0,11 % (−0,17 %) | 2 % | sim |

Cinco das dez comparações atendem o critério como escrito (versão corrigida depois da auditoria independente de 20/10/2026, que achou critérios contados a favor).

Notas para a leitura:
- **Faixa do V09 e sal fantasma.** A faixa supõe salmoura imóvel em S_wr. No domínio completo a salmoura à frente está em S_ℓ = 0,5865 e ainda drena (1 − f = 3,4·10⁻⁵). Com a água que ela de fato tem, descontada a drenagem, a faixa vira 0,2781–0,2974 e v_D fica a 0,08 da largura a partir de v_cry. A dependência da janela do estado à frente (0,4 %, cerca de 0,06 da largura) impede usar essa posição para medir o sal fantasma.
- **Medida do sal fantasma.** É direta: o volume de CO₂ que as células secas não conseguem expulsar, ∫φ(C − q)₊dx, sobre o sal dessas células. Nas rodadas do V09 ela acompanha o ϑ pela velocidade, de 0,010 a 0,017 abaixo dele.
- **O sal fantasma cresce com o refino:** 0,033 (Δx = 0,1), 0,035 (Δt ≤ 0,01), 0,078 (Δx = 0,05), 0,082 (os dois pela metade) e 0,178 (Δx = 0,025 com Δt ≤ 0,005). Com ele, a frente fica 0,84 % mais lenta e o patamar 0,17 % mais baixo nessa malha mais fina, e o defeito de água chega a 1,7·10⁻³. É a tendência do V09: a janela de malha mascara o artefato, não o remove.
- **Rankine–Hugoniot do CO₂ converge com o refino:** o desvio vai de −0,27 % para −0,11 % e −0,05 % (classe D).
- **Identidade de truncamento.** L′ = 12 reproduz o TC-A em [0, 12] com os mesmos 15 003 passos, a frente a 6·10⁻¹⁰ e os perfis a 10⁻⁹.

## 3. Modelo completo (TC-B)

- **Em 0,35 PVI (800 células):** reproduz o S3. Skin 25,957 contra 25,956; s_ap e K_glob iguais a quatro algarismos; x_D 0,0952 contra 0,0949. Não há sal retido. A primeira célula cristaliza desde 0,289 PVI (é onde o c_s menor atua), mas os cristais ainda estão em suspensão e não entram no dano.
- **Em 10 PVI (1000 células):**
  - skin 78,86, s_ap 3,22, K_glob 0,0927, RD 11,15, IP/IP₀ 0,090 (0,71 pela mobilidade);
  - com 400 células, skin 78,40;
  - para comparar: S2 65,30 e S0 388,4, ambos com 400 células.
- **Zona seca:** vai até x_D = 3,22, 10 % além do TC-A, e a frente (0,334 por PVI) passa de v_cry. As células à frente guardam 10 % menos água que no TC-A: os finos retidos baixam a porosidade para φ/φ₀ = 0,92–0,94 e a salmoura ali está em S_ℓ = 0,570, contra 0,5865.
- **Perfil em 10 PVI:**
  - patamar de sal 0,01117, 1,8 % acima do TC-A;
  - salmoura à frente mais salina que o aquífero: 13 % junto à frente, 7 % entre uma e duas unidades adiante e 1 a 3 % além de cinco; contra a salmoura bifásica ω_r, 16 %, 10 % e 4 a 6 %. É efeito da (H3), pelo acoplamento porosidade–concentração do V10: o poro fechado pelos finos retidos sai da salmoura, que guarda o sal (excesso ≈ fração fechada do poro / S_ℓ);
  - finos retidos com pico de 0,035 na frente;
  - k/k₀ de 0,057 na entrada a 0,019 na frente; adiante, de 0,04 a 0,086 em x = 8 e 0,11 na saída.
- **Mesma extensão da zona seca (400 células):** o TC fica 18 a 19 % acima do S2 (47,7 contra 40,0 em x_D = 1; 63,3 contra 53,8 em x_D = 2), perto dos +23 % do S3 sobre o S2 em 0,35 PVI. A maior parte vem do c_e físico, que nesses instantes abriu cerca de um quinto do poro aberto pelo c_e declarado do S2 (um décimo em 0,35 PVI). O c_s com CO₂ também difere, e nenhuma rodada isola sua parte. A comparação com o S0 é confundida pelo tempo: ele chega a x_D = 1 em 0,068 PVI, e o TC em 3,34.
- **Defeito de água:** −2,8 % em 0,35 PVI (igual ao S3), quando o S0 e o S2, cujo c_e declarado tinha aberto de 7 a 10 vezes mais poro, dão +2,0 % e +3,6 %. Em 10 PVI é −3,5 %, perto da variação líquida de poro sobre a água inicial (−3,4 %: os finos retidos fecham 1,56 e a dissolução abre 0,57). Nesse instante o S0, com o domínio seco, dá −1,3 %. O excesso de CO₂ das células secas é 10 vezes o do TC-A para 12 % mais sal: no TC-B ele vem dos processos que o TC-A desliga e não mede o sal fantasma.

## 4. O TC-B como caso base da tese (revisão completa de 20/10/2026)

Na revisão completa da tese o TC-B passou a ser o caso base do Capítulo 3: a Seção 3.3 mostra o TC-B em 10 PVI,
a verificação da Seção 3.2 foi refeita com ele e a Seção 3.5 virou o teste de consistência desse caso base
(TC-A e comparação com S0, S2 e S3). O S0 continua como conjunto declarado do benchmark (Seção 3.4). O pacote não mudou.

Rodadas novas (`roda_tc.py`, todas com o caso `caso_TC_B.json`; as de verificação em modo leve, com perfis e
observáveis a cada 0,25 PVI):

| id | o que é | células | Δt máx | passos | cortes | min |
|---|---|---|---|---|---|---|
| BC-hist_N1000 | histórico fino do caso base (amostras de 0,02 PVI até 0,5 e de 0,1 depois) | 1000 | 0,02 | 15005 | 1 | 30,1 |
| VK-tau{2, 0.5, 0.1, 0.02} | limite τ_s → 0 | 1000 | 0,02 | 15005–15009 | 1–3 | 19–23 |
| VR-base_N{150, 300, 600} | refino conjunto, Δt = 8/N | 150–600 | 0,053–0,013 | 5645–22521 | 0 | 7–27 |
| VR-lento_N{150, 300, 600} | idem com cinética lenta (τ_s = 1, λ = 0,2, τ_st = 0,25) | 150–600 | idem | idem | 0 | 6–26 |
| VR-bc_N{500, 2000, 4000} | refino do caso base, Δt = 20/N | 500–4000 | 0,04–0,005 | 7524–60002 | 0–2 | 9–106 |
| VT-dt{0.08, 0.04, 0.02, 0.01} | teto de Δt | 200 | 0,08–0,01 | 3768–30001 | 0–1 | 5–28 |

`analisa_verificacao.py` grava `resultados/verificacao_tc.json|md`; `figuras_caso_base.py` grava
`thesis/Figures/base-case-tc-{profiles,displacement,skin}.pdf` (estilo de `thesis/visuals/plots/base_case.py`).

Achados que mudaram o texto da tese:
- **Dois estágios.** O choque de Buckley–Leverett atravessa o domínio a ~400 por PVI e chega à saída em 0,25 PVI,
  levando com o gás o pulso de finos soltos pelos meniscos (c_f ≈ 0,024); a célula de entrada só satura em halita em
  0,23 PVI e seca em 0,38; depois as células secam uma a uma, a cada ~0,3 PVI (v_D ≈ 0,33 por PVI).
- **Os cristais não andam.** A halita só satura com S_ℓ ≈ 0,25, abaixo de S_wr = 0,558 (até uma célula cheia de
  salmoura saturaria em S_ℓ = 1 − f* = 0,44): em todas as 120 amostras do BC-hist, onde há A > 10⁻⁸ vale ψ_s = 0 e
  S_ℓ < 0,28. O depósito se forma no lugar; o transporte de cristais da formulação não é exercitado pelo caso base.
- **Banco de finos.** Na secagem, Ŝ → 1 solta o resto dos finos aderidos (~0,023), que o gás leva ~1,3 adiante
  (1/λ_eff, λ_eff ≈ 0,75): o inventário de finos chega a 0,055 (1,4 σ_ai) logo à frente da frente seca.
- **Defeito de água exato:** defeito = D − σ_f − φ c_f + CO₂ em excesso das células secas (a 2·10⁻¹³ em todas as
  amostras); o sal não entra (o cristal ocupa o volume da salmoura que deixa). Em 10 PVI: +2,05 − 5,58 + 0,04 = −3,49 %.
- **Limite cinético em 10 PVI:** sal sólido 0,03457 / 0,03578 / 0,03583 / 0,03583 / 0,03583 (τ_s = 2 / 0,5 / 0,2 /
  0,1 / 0,02); skin 77,74 → 78,90; a fração suspensa (média de 5 a 10 PVI) fica em 0,6–1,0 % para todo τ_s, porque os
  cristais ficam suspensos na célula em secagem até o encalhe.
- **Escada do skin.** Além do crescimento contínuo, o skin sobe em degraus, um por célula que seca (0,6 a 1,4 em 1000
  células, cerca de metade do crescimento depois do deslocamento), porque A só entra no dano depois do encalhe; a oscilação em torno da tendência (ajuste quadrático de 5 a 10 PVI) tem rms ≈ 1,9 Δx.
  Por isso os valores num instante não convergem monotonicamente entre 150 e 600 células.
- **Refino (10 PVI):** s = 78,08 / 78,73 / 78,99 (150/300/600, Δt = 8/N); 79,36 / 78,86 / 78,55 / 78,16 (500/1000/
  2000/4000, Δt = 20/N); K_glob 0,09274 / 0,09274 / 0,09276 / 0,09287. Os incrementos de s não diminuem (−0,30, −0,39):
  a primeira unidade junto à entrada converge em 1ª ordem (15,02 / 14,37 / 14,04 / 13,87 de contribuição ao skin), e a
  frente desacelera com o refino (v_D 0,3362 / 0,3333 / 0,3310 / 0,3277) porque o sal fantasma cresce com τ_s v_D/Δx
  (ϑ_V 0,23 / 0,31 / 0,39 / 0,51; o mineral reprecipitado nas células secas é o mesmo em todas as malhas): classe M.
  Incerteza de discretização do skin em 1000 células ≈ 1 % (camada da entrada).
- **Teto de Δt (200 células):** K_glob 0,093214 → 0,093204 e s 79,459 → 79,444 entre 0,08 e 0,01; iterações de
  Newton 9942 contra 61302 (o teto maior é mais barato, ao contrário do que a tese dizia com o S0).
- **Composição dos depósitos (perfil de 10 PVI):** sem o sal retido s = 51,8; sem os finos retidos s = 18,4 (TC-A: 17,6);
  os dois juntos passam da soma em ~8, porque R (aditivo) multiplica o fator de Kozeny–Carman. A amplificação da captura
  pelo sal não atua: só 6·10⁻⁵ da captura de finos ocorre em células com sal.
- **Terceira liberação de finos:** depois do deslocamento a região bifásica continua drenando (S_g em x = 50 vai de 0,23
  a 0,36), solta mais finos aderidos (σ_a 0,031 → 0,0255) e σ_f sobe de 0,009 a 0,015; é ela que leva K_glob de 0,16 a 0,093.
- **Instantes da célula de entrada** (saturação em 0,23 PVI, seca em 0,38) escalam com Δx; no contínuo a secagem começa
  na entrada desde o início.
- **Excesso de CO₂ das células secas** no TC-B vem sobretudo da reprecipitação do mineral dissolvido (D cai depois da secagem).
- Indicadores do caso base em 10 PVI (1000 células): K_glob 0,0927; s 78,86; s_ap 3,22; RD 11,15; RD_ap 1,414;
  FD 0,910; IP/IP₀ 0,090; IP_ap/IP₀ 0,707; J 1,435. Sem finos e dissolução (TC-A): s 17,6.

## 5. Estudo de convergência em malhas aninhadas (21/10/2026)

Pedido do autor: incorporar à tese uma análise de convergência como a do artigo do EMC 2027 (feito com o caso legado em
PVI 0,30), com figuras do mesmo tipo. Refeito com o caso base TC-B: rodadas CV-N{125, 250, …, 8000} de `roda_tc.py`
(Δt_max = 20/N, Courant 0,67 em u/φ₀, amostras em PVI 0,05–0,20 e a cada 0,25 até 10, monitor do SNES gravando a norma do
resíduo de cada iteração); `analisa_convergencia.py` → `resultados/convergencia_tc.{json,md}` e `convergencia_tabela.tex`;
`figuras_convergencia.py` → `thesis/Figures/convergence-{profiles,errors}.pdf`. A de 8000 células levou 306 min.

- **PVI 0,2 (deslocamento):** erros L¹ de S_g, σ_f e k/k₀ com ordens 0,8–1,5 até 2000 células (1,7 no par 2000–4000, inflado
  pela referência); posição do choque 82,50 → 80,14 (125 → 8000), diferenças 1,01/0,61/0,39/0,20/0,10/0,06 (≈ 1ª ordem).
  O skin salta entre 1000 e 2000 células porque a célula de entrada seca antes de PVI 0,2 nas malhas finas.
- **PVI 10:** 1ª ordem na região bifásica (erro de S_ℓ cai 1,7–2,2× por refino) e na camada da entrada; estagnação na zona
  seca e na frente (erro de S_ℓ 3,8–4,9·10⁻⁴ de 125 a 2000 células), porque a frente recua com o refino: x_D 3,220 (1000),
  3,208, 3,183, 3,143 (8000); v_D −0,7/−1,7/−3,0 %; ϑ_V 0,31 → 0,68 (sal fantasma, classe M). Skin: 82,11 → 77,68;
  em 1000 células +1,5 % sobre a referência, metade da entrada (0,9 % contra a extrapolação de 1ª ordem) e metade da frente.
  K_glob dentro de 0,32 % em todas as malhas.
- **Auditoria (21/10):** em PVI 10 as malhas de 125 a 2000 células estão todas logo depois da secagem da célula que
  termina em x = 3,2 (topo de um degrau), então e_s nesse instante (5,7 → 1,5 %) exagera a regularidade; na média das
  amostras de PVI 7,5–10 (sem fase) e_s cai devagar: 2,5/2,0/1,6/1,3/1,0 % (125–2000) e e_sap 5,5 → 1,9 %. ϑ_V do TC-B tem
  piso que não é sal (reprecipitação do mineral depois da secagem, que varia com a malha), por isso o argumento do sal
  fantasma usa a série de τ_s: em 1000 células τ_s = 0,5 dá v_D 0,3311 (≈ 2000 células, 0,3310) e τ_s = 2 dá 0,3235,
  x_D 3,127, s 77,74 (≈ 8000 células: 0,3232, 3,143, 77,68). c_f (PVI 0,2) e σ_f, k/k₀ na região bifásica (PVI 10)
  convergem com ordem 0,3–0,8; S_g/S_ℓ em ~1. Defeito de água sem o CO₂ em excesso: −3,51 a −3,53 % em toda malha.
- **Newton:** ~15 its/passo no deslocamento (choque cruza ~2,7 células por passo) e ~2 na secagem, em todas as malhas; os passos
  difíceis da secagem (≥ 6 its, 38 em 1000 células) caem a < 0,011 PVI da secagem de uma célula (o mais difícil, 13 its, é o
  da sexta célula); somem com o refino (máx. 38–40 its em 125/250 células, 4 em 4000/8000). Custo 1,9 min (125) → 306 min (8000).
- **Balanços:** sal e finos ≤ 1,2·10⁻¹²; defeito de água −3,51 % (125) a −3,44 % (8000): erro de modelo da (H3).

## 6. Onde isto está na dissertação

Seções 3.2 (verificação), 3.3 (caso base), 3.5 (`sec:tc`, consistência do caso base) do Capítulo 3 e entrada `app:TC`
do Apêndice A; nada disso com commit. As figuras `base-case-profiles.pdf`, `base-case-skin.pdf` (S0) e
`tc-profiles.pdf` deixaram de ser usadas.
