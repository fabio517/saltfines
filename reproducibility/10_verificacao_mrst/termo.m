% Constantes de equilibrio do caso base (50 C, 150 atm, 2,5568 mol/kg NaCl) pelo modelo de Spycher e Pruess (2005) como
% implementado no MRST (co2lab-mit, pvtBrineWithCO2BlackOil: Redlich-Kwong para o CO2, Duan e Sun para a atividade do CO2),
% contra os valores do PHREEQC usados no artigo (analise/resultados/tempo_de_secagem.json, estado TCB).
mrstModule add co2lab-mit
addpath(fullfile(pwd, 'sombra'));                      % impede o download do conjunto de dados (ver sombra/getDatasetPath.m)
assert(~isempty(strfind(which('getDatasetPath'), 'sombra')));
ph = struct('y_H2O', 0.005653849369622304, 'Vm_gas', 65.70791047876, 'V_w', 18.11596784311572, 'c_w', 0.0015587918200960975, ...
            'm_CO2', 0.8070102659766, 'rho_CO2', 665.9879548340408, 'c_g', 0.02630219901331243);
est = {'TCB', 50, 150*1.01325, 2.5568; 'Rostami', 50, 160, 2.5568};
R = struct();
for e = 1:size(est, 1)
    for sv = [0, 1]
        w = warning('off', 'all');
        t = pvtBrineWithCO2BlackOil({'C', est{e, 2}}, {'bar', 'vals', est{e, 3}}, {'m', 'NaCl', est{e, 4}}, sv, 1, 0, 0);
        warning(w);
        Vm = 44.0095/t.gas.rho_co2_kgm3(1)*1e3;        % cm3/mol (CO2 puro, como no modelo de solubilidade)
        y  = t.gas.Y_h2o(1);
        cw = y*ph.V_w/Vm;
        r = struct('T_C', est{e, 2}, 'P_bar', est{e, 3}, 'm_NaCl', est{e, 4}, 'saltVar', sv, 'y_H2O', y, 'y_H2O_agua_pura', t.gas.y_h2o(1), ...
                   'rho_CO2', t.gas.rho_co2_kgm3(1), 'Vm_gas', Vm, 'c_w', cw, 'm_CO2', t.aq.m_co2(1), 'rho_aq', t.aq.rho_aq_kgm3(1), ...
                   'rho_b', t.aq.rho_b_kgm3(1), 'mu_g_cP', t.gas.mu_g_cP(1), 'mu_aq_cP', t.aq.mu_aq_cP(1), 'Rv', t.gas.Rv_Sm3Sm3(1));
        R.(sprintf('%s_saltVar%d', est{e, 1}, sv)) = r;
        fprintf('%-8s saltVar %d: y_H2O %.5f (agua pura %.5f)  rho_CO2 %.1f  Vm %.2f  c_w %.6f  m_CO2 %.4f  mu_g %.4f cP  mu_aq %.4f cP\n', ...
                est{e, 1}, sv, y, t.gas.y_h2o(1), t.gas.rho_co2_kgm3(1), Vm, cw, t.aq.m_co2(1), t.gas.mu_g_cP(1), t.aq.mu_aq_cP(1));
    end
end
r = R.TCB_saltVar1;
fprintf('PHREEQC (artigo): y_H2O %.5f  rho_CO2 %.1f  Vm %.2f  c_w %.6f  m_CO2 %.4f\n', ph.y_H2O, ph.rho_CO2, ph.Vm_gas, ph.c_w, ph.m_CO2);
fprintf('razoes MRST/PHREEQC (TCB, saltVar 1): y %.4f  Vm %.4f  c_w %.4f  m_CO2 %.4f\n', r.y_H2O/ph.y_H2O, r.Vm_gas/ph.Vm_gas, r.c_w/ph.c_w, r.m_CO2/ph.m_CO2);
R.phreeqc = ph;
fid = fopen(fullfile('resultados', 'termo.json'), 'w'); fprintf(fid, '%s', jsonencode(R, 'PrettyPrint', true)); fclose(fid);
