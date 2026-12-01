function fluid = bo_fluido(P)
%BO_FLUIDO  Fluido black-oil O/G equivalente ao nucleo CO2-agua do saltfines (hipotese A2: fases incompressiveis, mistura sem
% variacao de volume). "Oleo" = salmoura, "gas" = fase rica em CO2. Volumes de referencia = volumes dos componentes puros no
% estado do reservatorio, de modo que
%     rs = chi/(1 - chi),  bO = 1/(1 + rs) = 1 - chi      (chi: fracao volumetrica de CO2 na salmoura, chi <= c_g)
%     rv = w/(1 - w),      bG = 1/(1 + rv) = 1 - w        (w: fracao volumetrica de agua no gas, w <= c_w)
% e o balanco do componente gas do MRST, phi (bG sG + rs bO sO), e o phi C do saltfines; o fluxo, f (1 - w) + (1 - f) chi.
% P: struct com c_g, c_w, visc_gas, visc_water (mPa s), s_gr, s_wr, n_g, n_w, krg_max, krw_max e, opcional, krg_seco
% ('patamar': krg fica em krg_max abaixo de S_wr, como no saltfines; 'linear': sobe linearmente ate 1 em S_l = 0) e a
% pressao capilar (pc_tipo 'nenhuma' | 'vg', com Pc0, m_vg e S_l minimo de regularizacao).
    fluid = initSimpleADIFluid('phases', 'OG', 'mu', [P.visc_water, P.visc_gas]*1e-3, 'rho', [1000, 1000], 'n', [1, 1]);
    rsMax = P.c_g/(1 - P.c_g);
    rvMax = P.c_w/(1 - P.c_w);
    fluid.rsSat = @(p) rsMax + 0*p;
    fluid.rvSat = @(p) rvMax + 0*p;
    fluid.bO  = @(p, rs, flag) 1./(1 + rs) + 0*p;
    fluid.bG  = @(p, rv, flag) 1./(1 + rv) + 0*p;
    fluid.muO = @(p, rs, flag) P.visc_water*1e-3 + 0*p;
    fluid.muG = @(p, rv, flag) P.visc_gas*1e-3 + 0*p;
    fluid.rhoOS = 1000;  fluid.rhoGS = 1000;
    den = 1 - P.s_gr - P.s_wr;
    Se  = @(sg) min(max((sg - P.s_gr)/den, 0), 1);
    if isfield(P, 'krg_seco') && strcmp(P.krg_seco, 'linear')
        % acima de 1 - S_wr o krg sobe linearmente de krg_max ate 1 em S_g = 1
        extra = @(sg) (1 - P.krg_max)*min(max((sg - (1 - P.s_wr))/P.s_wr, 0), 1);
    else
        extra = @(sg) 0*sg;
    end
    fluid.krG  = @(sg) P.krg_max*Se(sg).^P.n_g + extra(sg);
    fluid.krO  = @(so) P.krw_max*(1 - Se(1 - so)).^P.n_w;
    fluid.krOG = fluid.krO;
    if isfield(P, 'pc_tipo') && strcmp(P.pc_tipo, 'vg')
        % van Genuchten sobre a saturacao efetiva da salmoura, S_e = (S_l - S_lr_pc)/(1 - S_lr_pc), regularizada em S_e >= se_min
        m = P.m_vg;  slr = P.slr_pc;  semin = P.se_min;
        SeL = @(sg) min(max(((1 - sg) - slr)/(1 - slr), semin), 1);
        fluid.pcOG = @(sg) P.Pc0*(SeL(sg).^(-1/m) - 1).^(1 - m);
    end
end
