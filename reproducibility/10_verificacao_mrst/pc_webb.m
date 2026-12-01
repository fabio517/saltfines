function [pc, par, pcSl] = pc_webb(Pc0, m, S2c, Pcd)
%PC_WEBB  Pressao capilar de van Genuchten com a extensao de Webb (2000) para a regiao seca, como em Kelly e Mathias
% (2018, Eqs. 2.27 a 2.33):
%     psi = (Se^(-1/m) - 1)^(1/n),                      S_l >  S2m      Se = (S_l - S2c)/(1 - S2c),  n = 1/(1 - m)
%     psi = psi_d exp[ln(psi_m/psi_d) S_l/S2m],         S_l <= S2m      psi = Pc/Pc0,  psi_d = Pcd/Pc0
% com S2m = (1 - S2c) Sem + S2c e Sem da Eq. (2.33), resolvida por iteracao de ponto fixo.
% Devolve pc(sg), funcao da saturacao de gas (S_l = 1 - sg), e pcSl(sl), funcao da saturacao de salmoura, em Pa. Perto de S_l = 1 a derivada de van Genuchten e
% infinita; Se e limitado a 1 - 1e-4 (psi = 0,014), o que so afeta a entrada do gas.
    n = 1/(1 - m);  psid = Pcd/Pc0;
    Sem = 0.1;
    for it = 1:200
        novo = (Sem + S2c/(1 - S2c))/(m*n*(Sem^(1/m) - 1)*log((Sem^(-1/m) - 1)^(1/n)/psid));
        if abs(novo - Sem) < 1e-14, Sem = novo; break; end
        Sem = novo;
    end
    S2m = (1 - S2c)*Sem + S2c;
    psim = (Sem^(-1/m) - 1)^(1/n);
    a = log(psim/psid);
    vg   = @(sl) (min(max((sl - S2c)/(1 - S2c), Sem), 1 - 1e-4).^(-1/m) - 1).^(1/n);
    webb = @(sl) psid*exp(a*max(min(sl, S2m), 0)/S2m);
    pcSl = @(sl) Pc0*((sl > S2m).*vg(sl) + (sl <= S2m).*webb(sl));
    pc = @(sg) pcSl(1 - sg);
    par = struct('Sem', Sem, 'S2m', S2m, 'psim', psim, 'psid', psid, 'n', n);
end
