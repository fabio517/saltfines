function roda_rad(nome, N, variante, pviFim)
% Rodadas radiais do MRST (malha uniforme em ln r) para a comparacao com o saltfines. Passo maximo como nas rodadas do
% saltfines: 0,02 unidade de tempo com 1000 celulas (1/1500 de volume poroso), em proporcao inversa ao numero de celulas.
%   't1'    sal com o volume do cristal (theta = 1), dano do sal com beta_s ajustado
%   'agua'  sal passivo (theta = 0) e sem dano (k = k0): o nucleo CO2-agua em geometria radial
%   'krg'   como 't1', com k_rg subindo linearmente ate 1 na regiao seca
    if nargin < 4, pviFim = 10; end
    switch variante
        case 't1',   P = caso_sal(1);
        case 'agua', P = caso_sal(0);  P.sem_dano = true;
        case 'krg',  P = caso_sal(1);  P.krg_seco = 'linear';
        otherwise, error('variante desconhecida');
    end
    o = bo_radial(P, N, (1/1500)*(1000/N), pviFim, nome);
    fprintf('%s: passos %d its %d cortes %d tempo %.0f s; CO2 erro %.2e; sal erro %.2e; dividas %d (%.3g do sal solido)\n', nome, o.passos, ...
            o.iteracoes, o.cortes, o.tempo_s, o.co2.erro_rel, max(abs(o.bal(:, 5))), o.dividas, o.divida_vol/max(o.sal_solido_fim, realmin));
end
