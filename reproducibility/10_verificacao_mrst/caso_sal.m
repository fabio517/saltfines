function P = caso_sal(theta)
% Caso base do artigo com o sal: constantes do PHREEQC (TC-B) e beta_s ajustado (analise/skin_reanalise.py: BS).
    P = caso_base();
    P.r_w = 0.1;  P.r_skin = 10;
    P.omega_0 = 0.06513456988788671;  P.c_s = 0.1441043664854804;
    P.beta_s = 9.445039518784661;  P.n_kc = 3;  P.phi_min_ratio = 0.20;
    P.theta = theta;
end
