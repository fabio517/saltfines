function out = bo_linear(P, N, dtPVI, pviFim, nome)
%BO_LINEAR  Injecao de CO2 seco em dominio linear saturado de salmoura: black-oil O/G com disgas e vapoil (MRST).
% P: parametros (ver bo_fluido), mais porosidade e domain_length. N celulas uniformes. dtPVI: passo maximo em volumes porosos.
% Amostras nos mesmos PVI das rodadas do saltfines (roda.alvos). Grava resultados/<nome>.mat.
    mrstModule add ad-core ad-blackoil ad-props
    L = P.domain_length;  phi = P.porosidade;
    G = computeGeometry(cartGrid([N, 1, 1], [L, 1, 1]));
    rock = makeRock(G, 100*milli*darcy, phi);
    fluid = bo_fluido(P);
    model = GenericBlackOilModel(G, rock, fluid, 'disgas', true, 'vapoil', true, 'water', false);
    model.gravity = [0, 0, 0];
    model.toleranceCNV = 1e-7;  model.toleranceMB = 1e-10;
    model.dsMaxAbs = 0.2;
    model.minimumPressure = -inf;
    u = 1e-5;                                   % velocidade de Darcy (m/s); o problema adimensional nao depende dela
    T1 = phi*L/u;                               % duracao de um volume poroso
    W = addWell([], G, rock, 1, 'Type', 'rate', 'Val', u*1, 'compi', [0, 1], 'Radius', 0.01, 'Dir', 'x', 'sign', 1, 'Name', 'I');
    bc = pside([], G, 'xmax', 150*barsa, 'sat', [1, 0]);
    alvos = [(1:100)*0.005, 0.5 + (1:30)*0.05, 2.0 + (1:80)*0.1];
    alvos = alvos(alvos <= pviFim + 1e-12);
    % passos: rampa inicial e depois dtPVI, fechando em cada alvo
    dts = [];  fim = [];  t = 0;
    for a = alvos
        d = a - t;
        n = max(1, ceil(d/dtPVI - 1e-9));
        dts = [dts, repmat(d/n, 1, n)];  %#ok<AGROW>
        fim = [fim, numel(dts)];         %#ok<AGROW>
        t = a;
    end
    rampa = dts(1)*[1e-3, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1];
    resto = dts(1) - sum(rampa);
    if resto > 0
        dts = [rampa, resto, dts(2:end)];  fim = fim + numel(rampa);
    end
    schedule = simpleSchedule(dts*T1, 'W', W, 'bc', bc);
    state0 = initResSol(G, 150*barsa, [1, 0]);
    state0.rs = zeros(G.cells.num, 1);
    state0.rv = repmat(fluid.rvSat(1), G.cells.num, 1);
    nls = NonLinearSolver('maxIterations', 25, 'maxTimestepCuts', 12, 'useRelaxation', true);
    tic;
    [ws, states, rep] = simulateScheduleAD(state0, model, schedule, 'NonLinearSolver', nls, 'Verbose', false);
    tempo = toc;
    x = G.cells.centroids(:, 1);
    k = numel(alvos);
    Sl = zeros(k, N);  rs = Sl;  rv = Sl;  pr = Sl;
    for i = 1:k
        s = states{fim(i)};
        Sl(i, :) = s.s(:, 1)';  rs(i, :) = s.rs';  rv(i, :) = s.rv';  pr(i, :) = s.pressure';
    end
    its = sum(rep.Iterations);
    out = struct('x', x', 'pvi', alvos, 'S_l', Sl, 'rs', rs, 'rv', rv, 'p', pr, 'tempo_s', tempo, 'passos', numel(dts), ...
                 'iteracoes', its, 'N', N, 'dtPVI', dtPVI, 'u', u, 'T1', T1, 'P', P);
    if nargin > 4 && ~isempty(nome)
        save(fullfile(fileparts(mfilename('fullpath')), 'resultados', [nome '.mat']), '-struct', 'out', '-v7');
    end
end
