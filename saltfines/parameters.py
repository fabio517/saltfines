"""Parametros do modelo.

Um unico dataclass imutavel reune tudo o que descreve um caso. Ele e a
fronteira entre o usuario e o modelo: nada mais e configuravel, e nenhuma
constante fisica aparece codificada nos outros modulos.

O `__post_init__` valida as combinacoes que produziriam um problema mal posto
(fracoes de equilibrio que somam mais de um, porosidade fora de (0,1), tempos
de relaxacao nulos). Falhar na construcao e muito mais barato do que descobrir
o erro depois de horas de campanha ANOVA.
"""

import json
from dataclasses import asdict, dataclass, fields, replace
from types import MappingProxyType
from typing import Any, Dict, Mapping

# Constantes de equilibrio do caso padrao anterior (ate 16/10/2026): Tabela 1
# do artigo CILAMCE e caso base da dissertacao (resultados_v3). `omega_0` e
# `c_s` estao em fracao MASSICA (26 wt% para `c_s`) onde as equacoes pedem
# volume, e `c_g`, `c_w` e `c_e` sao valores agregados, 6, 51 e 13 vezes os
# do PHREEQC. Os demais campos nao mudaram na troca, de modo que
# `Params.legado()` reconstroi exatamente o caso anterior
# (`exemplos/caso_legado.json`).
LEGADO: Mapping[str, float] = MappingProxyType({
    "c_g": 0.16,
    "c_w": 0.08,
    "c_s": 0.26,
    "omega_0": 0.13,
    "c_e": 0.015,
})

# Horizonte e amostragem do caso padrao, em volumes porosos injetados. Com o
# `c_w` fisico a zona seca so se desenvolve depois de alguns PVI (ver o
# docstring de `Params`). O caso legado usava 0.35 e 0.02.
PVI_PADRAO = 10.0
AMOSTRAGEM_PADRAO = 0.25


@dataclass(frozen=True)
class Params:
    """Caso padrao, termodinamicamente consistente (desde 16/10/2026).

    As cinco constantes de equilibrio saem do PHREEQC 3.8.6 (`pitzer.dat`)
    num unico estado, 50 C, 150 atm e NaCl 2,5568 mol/kgw (13 % em massa), e
    cada uma esta na base de volume em que as equacoes a usam:

    * `omega_0`: volume de CRISTAL de halita por volume de salmoura SEM CO2,
      o aquifero antes da injecao;
    * `c_s`: volume de cristal por volume de salmoura SATURADA EM CO2, no
      ponto de saturacao em halita (m_sat = 6,191 mol/kgw com CO2). A base
      mista e deliberada: o modelo dilui a salinidade por
      (1 - c_w - c_g)/(1 - c_w) quando o CO2 se dissolve, e a halita
      precipita onde a salmoura ja esta saturada de CO2. Com o par misto, o
      inicio da cristalizacao bate com o PHREEQC a 2e-5; com `c_s` sem CO2,
      erra por 2,4 %;
    * `c_g`: CO2 dissolvido, como inchamento aparente da salmoura;
    * `c_w`: agua no gas, y_H2O V_w / V_m sobre a salmoura do aquifero;
    * `c_e`: excesso de Ca da calcita sobre a agua de formacao,
      (Ca_eq - Ca_form) V_cal / V_b, em volume de mineral por volume de
      salmoura, com `gamma_diss` lido como a fracao carbonatica da rocha
      (decisao do autor de 09/10/2026).

    Os valores sao os do teste V01 da validacao contra o PHREEQC
    (`V01_ancoras/resultados/ancoras.json`, conjunto pitzer a 150 atm); a
    justificativa do caso esta em `caso_consistente/PROPOSTA.md`, no material
    da validacao. O que nao e termodinamico (permeabilidades relativas,
    cineticas, finos e dano) ficou como no caso anterior, e os `beta_*`
    continuam provisorios.

    Com o `c_w` fisico a secagem e lenta: a frente seca avanca cerca de 0,3
    unidades de comprimento (0,3 % do dominio) por volume poroso injetado,
    contra cerca de 14 no caso anterior. Por isso o horizonte do caso padrao
    (`caso_base.json`, `saltfines run`) e de 10 PVI, e nao mais 0,35: a zona
    seca chega a x ~ 3, ou 30 celulas.

    O caso anterior continua disponivel, exatamente, em `Params.legado()`.

    Convencoes de unidade, validas em todo o pacote:

    * as equacoes tratam todas as fracoes como VOLUMETRICAS, inclusive
      `omega_0` e `c_s`. No caso legado elas vieram da fonte em fracao
      MASSICA, o que infla o sal depositado por um fator de cerca de dois;
      `python -m saltfines chemistry` audita aquelas constantes;
    * `sigma_*` e `beta_*` referem-se ao volume TOTAL de rocha, nao ao poroso;
    * comprimentos, tempos e velocidade sao adimensionais e coerentes entre si
      (`u_darcy = 1`, `domain_length = 100`), de modo que uma unidade de tempo
      corresponde a `u/(phi0 L) = 1/30` volumes porosos injetados.
    """

    # ---- dominio e discretizacao -------------------------------------------
    domain_length: float = 100.0    # L
    mesh_cells: int = 1000          # dx = 0.1
    dt_init: float = 5.0e-3         # passo inicial; o controlador o ajusta
    dt_min: float = 1.0e-7
    dt_max: float = 2.0e-2          # CFL ~0.7 com 1000 celulas. Tetos maiores
                                    #   nao sao mais baratos: o Newton gasta em
                                    #   iteracoes o que se economiza em passos.

    # ---- petrofisica e fluidos ---------------------------------------------
    porosidade: float = 0.30        # phi0
    visc_gas: float = 0.014         # mu_g
    visc_water: float = 0.55        # mu_l
    u_darcy: float = 1.0            # u, constante e no sentido +x

    # ---- equilibrio gas-salmoura (PHREEQC, 50 C, 150 atm; ver docstring) ---
    # Valores completos de V01 (`ancoras.json`, chaves entre parenteses), e
    # nao arredondados, para que cada um seja rastreavel, bit a bit, ao
    # PHREEQC. O acordo do inicio da cristalizacao (2e-5) nao depende disso.
    c_g: float = 0.02630219901331243        # CO2 dissolvido, aparente (c_g_ap)
    c_w: float = 0.0015587918200960975      # agua no gas (c_w_vol_m0)
    c_s: float = 0.1441043664854804         # solubilidade, com CO2 (c_s_cr_co2)
    omega_0: float = 0.06513456988788671    # aquifero, sem CO2 (omega0_cr)

    # ---- Brooks-Corey (Kamyabi et al., Tab. 1) -----------------------------
    s_gr: float = 0.0
    s_wr: float = 0.558
    n_g: float = 3.2
    n_w: float = 2.9
    krg_max: float = 0.3319
    krw_max: float = 1.0

    # ---- cinetica do sal ---------------------------------------------------
    tau_salt: float = 0.2           # relaxacao de cristalizacao/redissolucao
    lambda_salt: float = 0.5        # coeficiente de filtracao dos cristais [1/L]
    tau_strand: float = 0.05        # encalhe dos suspensos quando a agua seca
    sl_film: float = 0.02           # S_l abaixo do qual o portador liquido some
    chi_gas_salt: float = 0.0       # arraste dos cristais pelo gas (0 = so agua)
    use_stranding: bool = True      # encalhe dos suspensos quando a agua seca

    # ---- finos -------------------------------------------------------------
    sigma_ai: float = 0.04          # inventario de finos aderidos, N(0)
    b_mrf: float = 1.0              # expoente da MRF: N_eq = sigma_ai (1 - s^B)
    tau_men: float = 0.1            # destacamento por menisco
    use_meniscus: bool = True
    lambda_fines: float = 0.5       # coeficiente de filtracao dos finos [1/L]
    b_lambda: float = 5.0           # amplificacao de lambda pelo solido retido
    chi_gas_fines: float = 1.0      # arraste dos finos pelo gas (Amir et al.)

    # ---- dissolucao mineral (Wang et al., 2022) ----------------------------
    c_e: float = 0.0011719917970174425      # mineral dissolvido por volume de
                                            #   salmoura (c_e_dCa_calcite_si-1.0)
    gamma_diss: float = 0.042       # soluto por volume de rocha dissolvida
                                    #   (fracao carbonatica da rocha)
    alpha_diss: float = 0.075       # finos por volume de rocha dissolvida
    eps_diss: float = 15.0          # tempo caracteristico da reacao
    phi_max_ratio: float = 1.05     # phi_max = ratio * phi0
    phi_min_ratio: float = 0.20     # phi_min = ratio * phi0

    # ---- dano (valores provisorios, pendentes de core-flood) ---------------
    beta_a: float = 1000.0          # dano por sal retido
    beta_f: float = 500.0           # dano por finos retidos
    n_kc: float = 3.0               # expoente de Kozeny-Carman
    use_kozeny_carman: bool = True  # dano pela perda de porosidade (KC)
    gas_damage_split: float = 0.0   # chi_d: fracao do dano SELETIVA AO GAS.
                                    #   0 = tudo na permeabilidade absoluta
                                    #       (fechamento de filtracao profunda)
                                    #   1 = tudo em krg (Kamyabi)
                                    #   Os expoentes somam 1, entao a
                                    #   resistencia vista pelo gas nao depende
                                    #   de chi_d: nao ha dupla contagem.

    # ---- geometria do skin (Rosa et al., secao 3.5) ------------------------
    r_w: float = 0.1                # raio do poco
    r_skin: float = 10.0            # raio que o dominio 1D representa
    r_e: float = 500.0              # raio de drenagem

    # ---- injecao -----------------------------------------------------------
    c_inlet: float = 1.0            # CO2 puro e seco
    use_pressure_control: bool = False  # vazao limitada pela pressao no poco:
                                    #   u(t) = min(u_darcy, u_darcy Pi / RD_ap)
                                    #   (ver `Model._update_flow`). Desligado,
                                    #   a vazao e imposta, como sempre foi.
    pressure_ceiling: float = 2.0   # Pi: teto da sobrepressao no poco, em
                                    #   multiplos da sobrepressao inicial a
                                    #   vazao nominal u_darcy. Depende do
                                    #   sitio: (alfa p_frac - p_med) /
                                    #   (p_w - p_med) no inicio da injecao.
                                    #   So e lido com o interruptor ligado.

    # ---- salvaguardas numericas --------------------------------------------
    s_min: float = 1.0e-3           # piso de saturacao nos portadores
    q_floor: float = 1.0e-3         # piso da fracao de poro ocupada por fluido
    tiny: float = 1.0e-12

    # ------------------------------------------------------------- validacao
    def __post_init__(self):
        def exigir(cond: bool, msg: str):
            if not cond:
                raise ValueError(f"Params invalido: {msg}")

        exigir(0.0 < self.porosidade < 1.0, "porosidade fora de (0, 1)")
        exigir(self.mesh_cells >= 2, "mesh_cells < 2")
        exigir(self.domain_length > 0.0, "domain_length <= 0")
        exigir(0.0 < self.dt_min <= self.dt_max, "faixa de dt vazia")
        exigir(self.c_g + self.c_w < 1.0,
               "c_g + c_w >= 1: nao sobra volume para o flash bifasico")
        exigir(0.0 <= self.omega_0 <= self.c_s,
               "salinidade inicial acima da solubilidade")
        exigir(self.s_gr + self.s_wr < 1.0, "saturacoes residuais somam >= 1")
        exigir(min(self.tau_salt, self.tau_strand, self.tau_men,
                   self.eps_diss) > 0.0, "tempo de relaxacao nao positivo")
        exigir(0.0 <= self.gas_damage_split <= 1.0,
               "gas_damage_split fora de [0, 1]")
        exigir(0.0 < self.phi_min_ratio < 1.0 < self.phi_max_ratio,
               "phi_min_ratio < 1 < phi_max_ratio nao satisfeito")
        exigir(self.pressure_ceiling > 0.0, "pressure_ceiling <= 0")
        exigir(not self.use_pressure_control or self.u_darcy > 0.0,
               "use_pressure_control exige u_darcy > 0 (vazao nominal)")

    # -------------------------------------------------------- conveniencias
    @property
    def phi_max(self) -> float:
        """Teto de porosidade da dissolucao."""
        return self.phi_max_ratio * self.porosidade

    @property
    def phi_min(self) -> float:
        """Piso de porosidade do fechamento de poro."""
        return self.phi_min_ratio * self.porosidade

    @property
    def pvi_scale(self) -> float:
        """Fator de conversao tempo -> volumes porosos injetados.

        E o fator a vazao NOMINAL `u_darcy`. Com `use_pressure_control` a vazao
        varia no tempo e o PVI deixa de ser proporcional a t: use
        `Model.pvi`, que acumula a integral de u dt.
        """
        return self.u_darcy / (self.porosidade * self.domain_length)

    @property
    def dx(self) -> float:
        return self.domain_length / self.mesh_cells

    def replace(self, **overrides) -> "Params":
        """Copia com alteracoes (revalidada)."""
        return replace(self, **overrides)

    @classmethod
    def legado(cls, **overrides) -> "Params":
        """O caso padrao anterior, com `overrides` por cima.

        Reproduz os resultados publicados (artigo CILAMCE, dissertacao,
        `resultados_v3`) e e a base do catalogo de cenarios, da verificacao
        numerica e dos testes que simulam: com `c_w = 0.08` a zona seca se
        forma em fracoes de PVI, e cada mecanismo aparece em segundos.
        """
        return cls(**{**LEGADO, **overrides})

    # ------------------------------------------------------ serializacao
    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)

    def to_json(self, path) -> None:
        """Grava o caso ao lado dos resultados: sem isso nao ha reproducao."""
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, indent=2, ensure_ascii=False,
                      sort_keys=True)

    @classmethod
    def from_json(cls, path, **overrides) -> "Params":
        """Le um subconjunto de parametros e devolve o caso base atualizado.

        Aceita tres formas de arquivo: um dump completo de `to_json`; uma
        calibracao PHREEQC offline (`saltfines chemistry --calibration`, que
        traz apenas omega_0, c_s e c_g, convertidos a partir do caso legado:
        sobre o caso padrao ela da um hibrido, com c_s na base sem CO2); e um
        caso da caixa preta (`saltfines template`), reconhecido pela chave
        `parametros`, cujos grupos sao achatados. O que o arquivo nao traz
        vem do caso padrao. Fora do caso da caixa preta, chaves desconhecidas
        sao ignoradas de proposito.
        """
        with open(path, encoding="utf-8-sig") as fh:
            data = json.load(fh)
        if isinstance(data, dict) and isinstance(data.get("parametros"), dict):
            from .blackbox import flatten_parameters   # sem ciclo de import

            data = flatten_parameters(data["parametros"])
        conhecidos = {f.name for f in fields(cls)}
        return cls(**{k: v for k, v in {**data, **overrides}.items()
                      if k in conhecidos})


def default_constants() -> Dict[str, Any]:
    """Valores base em MAIUSCULAS.

    Os drivers de ANOVA leem o caso base por `getattr(modulo, "POROSIDADE")`.
    Esta funcao existe para que essa convencao continue valida sem espalhar
    constantes de modulo pelo pacote.
    """
    return {f.name.upper(): f.default for f in fields(Params)}
