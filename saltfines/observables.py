"""Dano de permeabilidade, indicadores de injetividade e balancos de massa.

Duas escolhas organizam este modulo.

A primeira e derivar os BALANCOS da tabela de `equations.py`. Um inventario e
apenas a soma das acumulacoes de um conjunto de campos, e a sua saida pelo
contorno e a soma dos fluxos desses mesmos campos. Escrever isso uma vez
elimina a possibilidade de o diagnostico e o residuo discordarem, que e
exatamente o tipo de inconsistencia que faz um balanco "fechar" por acidente.

A segunda e reportar DOIS skins. O primeiro usa apenas a permeabilidade
absoluta e mede dano de formacao no sentido de Hawkins. O segundo inclui a
mobilidade total e mede o que um registro de pressao no poco enxergaria. Na
zona de dry-out eles diferem por uma ordem de grandeza, porque o CO2 que ocupa
o poro e muito mais movel do que a salmoura que ele substituiu.
"""

import math
from dataclasses import dataclass
from typing import Any, Callable, Dict, Mapping, Optional, Tuple

import firedrake as fd

from .equations import BY_NAME, FIELD_NAMES
from .kinetics import Rates
from .parameters import Params
from .state import Constants, State
from .uflutils import geometric_dimension, power


@dataclass(frozen=True)
class Balance:
    """Um inventario conservado, definido pelos campos que o compoem."""

    name: str
    members: Tuple[str, ...]
    source: Optional[Callable[[Rates], Any]] = None
    doc: str = ""


BALANCES: Tuple[Balance, ...] = (
    Balance("salt", ("Y", "A", "Sa"),
            doc="dissolvido + suspenso + retido; sem fonte externa"),
    Balance("fines", ("P", "Sf", "N"), source=lambda r: r.fines_release,
            doc="suspenso + retido + aderido; a dissolucao e a unica entrada"),
)


def permeability_ratio(st: State, fields: Mapping[str, Any], p: Params,
                       k: Constants):
    """k/k0: Kozeny-Carman vezes a parcela NAO seletiva do bloqueio.

        k/k0 = (phi/phi0)^n [ (1-phi0)/(1-phi) ]^2 / R^(1 - chi_d)

    A porosidade entra por Kozeny-Carman, sem parametro livre. O expoente
    complementar de `krg_eff` (aplicado em `state.phase_state`) garante que a
    resistencia total vista pelo gas seja KC/R para qualquer chi_d: a mesma
    resistencia e repartida, nunca contada duas vezes.
    """
    if not p.use_kozeny_carman:
        # Desligado, k/k0 responde so ao bloqueio de gargantas, o que permite
        # separar as duas contribuicoes. Ramo de Python: com o padrao (ligado)
        # a expressao e identica a de antes do interruptor existir.
        return k.one / power(st.R_dmg, 1.0 - float(p.gas_damage_split))
    kc = ((st.phi / k.phi0) ** p.n_kc
          * ((k.one - k.phi0) / (k.one - st.phi)) ** 2)
    return kc / power(st.R_dmg, 1.0 - float(p.gas_damage_split))


class Diagnostics:
    """Formas e expressoes derivadas da solucao corrente.

    Construida uma unica vez por modelo. As formas sao montadas sob demanda
    (`fd.assemble` reaproveita o kernel compilado), e as expressoes servem as
    saidas de perfil e de VTK.
    """

    def __init__(self, Z, mesh, p: Params, k: Constants, st: State,
                 rates: Rates, flow=None, linear_skin: Optional[bool] = None):
        from .flow import uniform_flow

        self.p = p
        flow = flow if flow is not None else uniform_flow(p)
        # O skin por mapeamento radial de Hawkins so faz sentido no modelo 1D.
        # Em 2D o skin vem da pressao de poco, que o solver de Darcy fornece
        # diretamente, e nao de um perfil lido sobre um anel.
        if linear_skin is None:
            linear_skin = geometric_dimension(mesh) == 1
        self.linear_skin = linear_skin

        fields = dict(zip(FIELD_NAMES, fd.split(Z)))
        one = k.one
        kappa = permeability_ratio(st, fields, p, k)
        self.kappa = kappa
        self.lam_t = st.lam_t
        um = fd.Function(fd.FunctionSpace(mesh, "DG", 0)).assign(1.0)
        self.domain_measure = float(fd.assemble(um * fd.dx))

        un = fd.dot(flow.velocity, fd.FacetNormal(mesh))
        saida = fd.conditional(fd.gt(un, 0.0), 1.0, 0.0)

        # --- campos para perfis e VTK ---------------------------------------
        self.expr: Dict[str, Any] = {
            "S_g": st.S_g, "S_l": st.S_l, "s_hat": st.s_hat, "omega": st.omega,
            "phi": st.phi, "kappa": kappa, "lam_t": st.lam_t,
            **fields,
        }

        # --- formas escalares ------------------------------------------------
        self.forms: Dict[str, Any] = {
            # media harmonica de k/k0: |dominio| / integral(k0/k)
            "R_int": (1.0 / kappa) * fd.dx,
        }
        if linear_skin:
            # Peso radial de Hawkins, dr/r, com o dominio 1D lido sobre o anel
            # r_w..r_skin: integral(w_r dx) = ln(r_skin/r_w), de modo que um
            # perfil uniforme reproduz s = (k/k_a - 1) ln(r_a/r_w).
            x = fd.SpatialCoordinate(mesh)[0]
            inclinacao = (p.r_skin - p.r_w) / p.domain_length
            w_r = inclinacao / (p.r_w + inclinacao * x)
            lam_t0 = p.krw_max / p.visc_water     # mobilidade do estado inicial
            self.forms.update({
                # queda de pressao da coluna em serie, com mobilidade total
                "dp": (1.0 / (kappa * st.lam_t)) * fd.dx,
                "skin_k": (1.0 / kappa - one) * w_r * fd.dx,
                "skin_ap": (lam_t0 / (kappa * st.lam_t) - one) * w_r * fd.dx,
            })

        # --- balancos derivados da tabela de equacoes ------------------------
        for b in BALANCES:
            inventario = sum(
                (st.phi * fields[n] if BY_NAME[n].accumulation == "pore"
                 else fields[n]) for n in b.members)
            fluxos = [BY_NAME[n].flux_expr(st, fields)
                      for n in b.members if BY_NAME[n].transported]
            self.forms[f"inv_{b.name}"] = inventario * fd.dx
            self.forms[f"out_{b.name}"] = saida * un * sum(fluxos) * fd.ds
            if b.source is not None:
                self.forms[f"src_{b.name}"] = b.source(rates) * fd.dx

        # --- balanco de agua: a medida da hipotese H3 ------------------------
        # A agua nao tem equacao propria: ela e o que sobra do volume de fluido
        # depois do CO2 e do sal dissolvido. O defeito deste balanco e portanto
        # exatamente o volume que as reacoes criam ou consomem e que uma
        # velocidade total uniforme nao consegue acomodar.
        agua = st.phi * (st.S_g * st.w_g + st.S_l * (one - st.chi)
                         - fields["Y"])
        fluxo_agua = (st.f * st.w_g + (one - st.f) * (one - st.chi)
                      - st.psi_l * fields["Y"])
        self.forms["inv_water"] = agua * fd.dx
        self.forms["out_water"] = saida * un * fluxo_agua * fd.ds

    # ------------------------------------------------------------------ uso
    def assemble(self, nome: str) -> float:
        return float(fd.assemble(self.forms[nome]))

    def flux_names(self) -> Tuple[str, ...]:
        """Formas de contorno/fonte que a marcha precisa acumular no tempo."""
        nomes = ["out_water"]
        for b in BALANCES:
            nomes.append(f"out_{b.name}")
            if b.source is not None:
                nomes.append(f"src_{b.name}")
        return tuple(nomes)

    def inventory_names(self) -> Tuple[str, ...]:
        return ("inv_water",) + tuple(f"inv_{b.name}" for b in BALANCES)

    def apparent_damage_ratio(self) -> float:
        """RD_ap do estado corrente (so no 1D, com o skin por mapeamento).

        E a sobrepressao no poco por unidade de vazao, relativa a do estado
        inicial, no regime pseudopermanente de Rosa et al.: a vazao u, a
        sobrepressao relativa vale (u/u_nom) RD_ap. E a grandeza que o
        controle por pressao (`Params.use_pressure_control`) limita, e a mesma
        expressao que `injectivity` reporta como `RD_ap`.
        """
        geo = math.log(self.p.r_e / self.p.r_w) - 0.75
        return 1.0 + self.assemble("skin_ap") / geo

    def injectivity(self, t: float, dp_ref: float) -> Dict[str, float]:
        """Indicadores de injetividade (Rosa, Carvalho e Xavier, secao 3.5).

        No caso 1D o skin vem do mapeamento radial de Hawkins sobre o perfil de
        permeabilidade. Em 2D so a media harmonica e definida aqui; os
        indicadores de poco sao calculados a partir da pressao pelo modelo
        five-spot, que os acrescenta a este dicionario.
        """
        p = self.p
        saida = {
            "t": t,
            "pvi": t * p.pvi_scale,
            "k_glob": self.domain_measure / self.assemble("R_int"),
        }
        if not self.linear_skin:
            return saida

        s_k = self.assemble("skin_k")
        s_ap = self.assemble("skin_ap")
        # regime pseudopermanente, eq. (3.270): a razao de dano segue do skin
        geo = math.log(p.r_e / p.r_w) - 0.75
        rd = 1.0 + s_k / geo
        saida.update({
            "J": self.assemble("dp") / dp_ref,
            "skin_k": s_k,
            "skin_ap": s_ap,
            "RD": rd,
            "RD_ap": 1.0 + s_ap / geo,
            "RP": 1.0 / rd,
            "FD": 1.0 - 1.0 / rd,
            "IP_ratio": 1.0 / rd,
        })
        return saida
