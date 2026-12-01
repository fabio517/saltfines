function P = caso_cap(Ca, variante)
% Casos para bo_cap.m. Ca = Q mu_g/(4 pi H k Pc0) (Kelly e Mathias, 2018, Eq. 2.18); Ca = inf desliga a pressao capilar.
%   'base'   caso base do artigo (sal com volume de cristal, dano com beta_s ajustado), anel de referencia de 10 m
%   'km'     cenario da Tabela 2 de Kelly e Mathias com as propriedades de 1000 m da Tabela 3 (S2c = 0,5; n = 3; kr10 = 0,3)
%   'otway'  o mesmo cenario com as permeabilidades relativas do conjunto Otway da Tabela 4 (as do caso base do artigo)
%   'viking' o mesmo, com o conjunto Viking no. 1 da Tabela 4
% Em 'km', 'otway' e 'viking' a permeabilidade nao muda com o sal, como naquele artigo, e k_rg sobe linearmente ate 1 acima de 1 - S2c.
    P = caso_sal(1);
    P.r_ref = 10;  P.r_ext = 10;  P.H = 1;  P.Q = 30031/year;  P.k0 = 100*milli*darcy;  P.m_vg = 0.5;
    switch variante
        case 'base'
        case {'km', 'otway', 'viking'}
            P.porosidade = 0.20;  P.H = 30;  P.Q = 15/754;  P.k0 = 1e-13;
            P.c_w = 0.001;  P.c_g = 0.041;  P.visc_gas = 0.064;  P.visc_water = 0.963;
            P.omega_0 = 0.075/(1 - 0.041);                 % 0,075 de NaCl por volume da fase aquosa com CO2
            P.sem_dano = true;  P.krg_seco = 'linear';
            if strcmp(variante, 'km')
                P.s_wr = 0.5;  P.n_g = 3;  P.n_w = 3;  P.krg_max = 0.3;
            elseif strcmp(variante, 'viking')
                P.s_wr = 0.437;  P.n_g = 6.5;  P.n_w = 2.5;  P.krg_max = 0.659;
            end
        otherwise, error('variante desconhecida');
    end
    if isinf(Ca), P.Pc0 = 0; else, P.Pc0 = P.Q*P.visc_gas*1e-3/(4*pi*P.H*P.k0*Ca); end
    % A pressao de secagem de Webb acompanha a pressao de entrada: psi_d = Pcd/Pc0 = 1e9 Pa/19,6 kPa, o valor de Kelly e
    % Mathias. Assim a curva adimensional e a mesma em todo Ca, e mudar Ca por Pc0 equivale a mudar a vazao por metro com a
    % mesma rocha, que e como eles leem o numero capilar. (Ate 20/11/2026 a varredura mantinha Pcd = 1e9 Pa fixo, o que
    % mudava psi_d de 51 000 em Ca = 2,35 para 4 300 em Ca = 0,2; esses resultados estao em resultados/pcd_fixo/.)
    P.psi_d = 1e9/19.6e3;
    P.Pcd = P.psi_d*max(P.Pc0, realmin);
    P.Ca = Ca;
end
