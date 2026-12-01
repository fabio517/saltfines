% Confere pc_webb contra a Tabela 1 de Kelly e Mathias (2018): Sem para S2c = 0,1; 0,3; 0,5; 0,7 (m = 0,5; Pc0 = 19,6 kPa; Pcd = 1e9 Pa)
ref = [0.018927, 0.061082, 0.13051, 0.29856];  S2c = [0.1, 0.3, 0.5, 0.7];
for i = 1:4
    [pc, par] = pc_webb(19.6e3, 0.5, S2c(i), 1e9);
    fprintf('S2c %.1f: Sem %.6f (Tabela 1: %.6g)  S2m %.4f  Pc(S2m) %.1f kPa\n', S2c(i), par.Sem, ref(i), par.S2m, pc(1 - par.S2m)/1e3);
    assert(abs(par.Sem - ref(i)) < 6e-6);
end
[pc, par] = pc_webb(19.6e3, 0.5, 0.558, 1e9);
sl = [1, 0.99, 0.9, 0.8, 0.7, 0.65, par.S2m + 1e-9, par.S2m, 0.6, 0.558, 0.4, 0.2, 0];
fprintf('caso base (S2c = 0,558): Sem %.5f S2m %.5f\n', par.Sem, par.S2m);
fprintf('S_l %s\nPc (kPa) %s\n', mat2str(sl, 4), mat2str(pc(1 - sl)/1e3, 5));
