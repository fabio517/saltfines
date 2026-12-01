function roda_cap(nome, variante, Ca, N, rext, pviFim, dtmax, extra)
% Roda bo_cap para um caso de caso_cap.m. extra: struct com campos de P a sobrescrever (opcional).
    P = caso_cap(Ca, variante);
    P.r_ext = rext;
    if nargin > 7 && ~isempty(extra)
        f = fieldnames(extra);
        for i = 1:numel(f), P.(f{i}) = extra.(f{i}); end
    end
    o = bo_cap(P, N, dtmax, pviFim, nome);
    fprintf('%s: Ca %.3g Pc0 %.2f kPa; passos %d its %d cortes %d tempo %.0f s; CO2 erro %.2e; sal erro %.2e; dividas %d\n', nome, Ca, P.Pc0/1e3, ...
            o.passos, o.iteracoes, o.cortes, o.tempo_s, o.co2.erro_rel, max(abs(o.bal(:, 5))), o.dividas);
end
