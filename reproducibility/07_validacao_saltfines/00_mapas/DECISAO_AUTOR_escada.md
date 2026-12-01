# Decisões do autor sobre o encadeamento da escada (D1 a D3)

**Data:** 13/10/2026. **Fonte:** o autor do modelo (Fábio Martins) aprovou as três recomendações apresentadas após o relatório (`RELATORIO_VALIDACAO.md`, seção 6.0).

## D1. pH da tabela de salmoura (V01)

O pH passa a ser **grandeza informativa**. `dpH_max_caminho` (4,15·10⁻³ contra 2·10⁻³) fica registrado, sem critério de aprovação, porque o pH não entra em nenhuma equação do saltfines. Densidade, a_w, CO₂ dissolvido, ω e m_sat concordam a 10⁻⁵. **V01 deixa de interromper a escada.**

## D2. Comparações de frente com V02 e V03 reprovados

As comparações de frente de V04 a V06 e de V09 a V11 **são interpretadas com as ressalvas registradas no V02, no V03 e no V06**:

- conservação a cerca de 10⁻¹¹, e não à precisão da máquina;
- custo do Newton quando uma frente entra em região com C = 0 (V02);
- ordens pré-assintóticas que seguem a forma fechada (V03);
- cortes de passo da configuração DEF do V06 com Cr ≤ 1, ainda sem explicação, todos fora da janela de ajuste. Ficam como pendência aberta.

## D3. Classe do piso do solver

1. **Nova classe S (solver: tolerância da iteração não linear)** na seção 2.6 da matriz. Ela cobre os erros que caem com a tolerância de parada do Newton (`snes_rtol`, `snes_atol`), sem mudar a física, e que não caem com dx, dt ou τ. Recebem S as reprovações de balanço de sal e de finos que se demonstrou, ou se atribuiu com evidência, virem do resíduo remanescente do Newton (V02, V04, V07, V08, V10, V11, V12), e as do V02 que vêm do comportamento do Newton em meio virgem (cauda E_ref e cortes do passo inicial). Cada linha reclassificada registra a evidência (demonstrada pelo patch P3 ou atribuída).
2. **Uma reprovação de classe S ou D não reprova o teste para a regra 2.7.** Só reprova uma falha de classe M (modelo ou código). Com isso o V07 não está reprovado, e **as conclusões de sal de V09, V10 e V12 deixam de estar suspensas.**
3. **Recomendação ao pacote, não aplicada:** expor `snes_rtol` e `snes_atol` em `Params` e documentar que as verificações de conservação exigem `snes_rtol = 1e-12`. Não há par único de tolerâncias que sirva com folga ao V07 e ao V12.

O achado de modelo β_f (sal fantasma, V09) continua com classe M, mas é **achado de modelo** (hipótese H3), não defeito de implementação. Ele não aciona a regra 2.7 contra o V09, porque a regra trata de testes que verificam o código. O relatório deve registrar essa leitura explicitamente.
