function out = bo_radial(P, N, dtMaxPVI, pviFim, nome)
%BO_RADIAL  Injecao de CO2 seco num anel radial r_w..r_s saturado de salmoura: black-oil O/G do MRST (disgas + vapoil, com
% equacao de pressao) e sal por separacao de operadores a cada passo.
%
% Malha: N celulas uniformes em ln r. Volumes porosos e transmissibilidades radiais exatos (dois pontos entre os raios
% medios geometricos); injecao por poco com vazao imposta na celula 1; pressao imposta em r_s.
%
% Sal (fora do MRST, apos cada passo convergido):
%   1. a halita dissolvida Md (volume por celula) e transportada com o fluxo volumetrico da fase salmoura (montante, implicito);
%   2. o que excede a solubilidade c_s (volume de halita por volume de salmoura saturada de CO2) precipita no lugar;
%   3. com P.theta = 1 o cristal conserva o seu volume: sai do componente "oleo" (agua + sal dissolvido) e do volume poroso,
%      e a celula e reequilibrada (flash com rs, rv saturados). Com P.theta = 0 o sal e passivo (so contabilidade);
%   4. k/k0 = KC(phi)/(1 + beta_s sigma_s) atualiza as transmissibilidades do passo seguinte.
% O componente oleo do MRST e o volume de agua mais sal dissolvido. Se uma celula seca dentro de um passo com sal ainda
% dissolvido, o gas levou esse volume como se fosse agua e ele condensou a jusante: o volume e devolvido (o gas excedente
% passa a celula seguinte, de onde se retira o mesmo volume do componente oleo), o que conserva CO2 e agua.
%
% P: caso_base() mais r_w, r_skin, omega_0, c_s, beta_s, n_kc, theta; opcional nsub (passos por celula que seca; padrao 10).
    mrstModule add ad-core ad-blackoil ad-props
    io = 1;  ig = 2;
    rw = P.r_w;  rs_ = P.r_skin;  H = 1;  phi0 = P.porosidade;  k0 = 100*milli*darcy;
    re = rw*(rs_/rw).^((0:N)'/N);                          % bordas
    rc = sqrt(re(1:N).*re(2:N+1));                         % raio medio geometrico
    Vb = pi*(re(2:N+1).^2 - re(1:N).^2)*H;                 % volume total de cada celula
    pv0 = phi0*Vb;
    PV = sum(pv0);                                         % volume poroso do anel
    xe = P.domain_length*(re.^2 - rw^2)/(rs_^2 - rw^2);    % coordenada de volume (a do dominio linear do saltfines)
    xc = 0.5*(xe(1:N) + xe(2:N+1));
    dlnr = log(re(2:N+1)./re(1:N));
    G = computeGeometry(cartGrid([N, 1, 1], [N, 1, 1]));
    rock = makeRock(G, k0, phi0);
    fluid = bo_fluido(P);
    model = ModeloOG(G, rock, fluid, 'disgas', true, 'vapoil', true, 'water', false);
    model.gravity = [0, 0, 0];
    model.toleranceCNV = 1e-7;  model.toleranceMB = 1e-10;
    model.minimumPressure = -inf;
    % faces: internas (entre i e i+1) e a de fronteira em r_s
    Nn = G.faces.neighbors;  interna = all(Nn ~= 0, 2);
    Nint = Nn(interna, :);
    assert(all(Nint(:, 2) == Nint(:, 1) + 1) && size(Nint, 1) == N - 1);
    ia = Nint(:, 1);  ib = Nint(:, 2);
    la = log(re(ia + 1)./rc(ia));  lb = log(rc(ib)./re(ia + 1));
    bc = pside([], G, 'xmax', 150*atm, 'sat', [1, 0]);
    assert(numel(bc.face) == 1 && sum(Nn(bc.face, :)) == N);
    bcSinal = 1 - 2*(Nn(bc.face, 2) ~= 0);                 % +1 se a face aponta para fora
    lN = log(rs_/rc(N));  lw = log(rc(1)/rw);
    function [T, Tall] = trans(km)
        T = 2*pi*H*k0./(la./km(ia) + lb./km(ib));
        Tall = ones(G.faces.num, 1)*min(T);
        Tall(interna) = T;
        Tall(bc.face) = 2*pi*H*k0*km(N)/lN;
    end
    [~, Tall] = trans(ones(N, 1));
    model.operators = setupOperatorsTPFA(G, rock, 'trans', Tall, 'porv', pv0);
    Q = 30031/year;                                        % m3/s por metro de espessura: 1 Mt/ano em 50 m (artigo: QporMetro)
    T1 = PV/Q;                                             % duracao de um volume poroso
    W = addWell([], G, rock, 1, 'Type', 'rate', 'Val', Q, 'compi', [0, 1], 'WI', 2*pi*H*k0/lw, 'Dir', 'x', 'sign', 1, 'Name', 'I');
    ctrl = struct('W', W, 'bc', bc, 'src', []);
    [forcas, fstruct] = model.getDrivingForces(ctrl);
    model = model.validateModel(fstruct);
    rsMax = P.c_g/(1 - P.c_g);  rvMax = P.c_w/(1 - P.c_w);
    state = initResSol(G, 150*atm, [1, 0]);
    state.rs = zeros(N, 1);  state.rv = repmat(rvMax, N, 1);
    state = model.validateState(state);
    [model, state] = model.updateForChangedControls(state, fstruct);
    % sem cortes internos: se o passo nao converge, ele e refeito aqui com metade do tamanho, para que cada passo do MRST
    % corresponda a um passo do sal (state.flux so guarda o fluxo do ultimo subpasso)
    nls = NonLinearSolver('maxIterations', 25, 'maxTimestepCuts', 0, 'errorOnFailure', false, 'useRelaxation', true, 'verbose', false);
    % sal
    S = struct('Md', P.omega_0*pv0, 'Ms', zeros(N, 1), 'dividas', 0, 'divida_vol', 0);
    sal0 = sum(S.Md);
    if ~isfield(P, 'nsub'), P.nsub = 10; end
    vD = 0.30/P.domain_length;                             % velocidade aproximada da frente (fracao do dominio por PVI)
    dtCel = (pv0/PV)/vD/P.nsub;                            % passo que seca cada celula em nsub passos
    alvos = [(1:100)*0.005, 0.5 + (1:30)*0.05, 2.0 + (1:80)*0.1];
    alvos = alvos(alvos <= pviFim + 1e-12);
    na = numel(alvos);
    Sl = zeros(na, N);  RS = Sl;  RV = Sl;  PR = Sl;  SG = Sl;  PVc = Sl;  LT = Sl;  MD = Sl;
    hist = zeros(0, 9);                                    % pvi, p_w, p_1, s, s_ap (pressao), s_ap (formula), s_ap sem dano, x_D, iteracoes
    lam0 = P.krw_max/(P.visc_water*1e-3);
    dp0 = Q*log(rs_/rw)/(2*pi*H*k0*lam0);                  % queda de pressao da salmoura monofasica, sem dano
    km = ones(N, 1);
    pvi = 0;  passos = 0;  its = 0;  cortes = 0;  ka = 1;  dtAnt = 1e-4*dtCel(1);  dbg2 = zeros(0, 7);  salSai = 0;  bal = zeros(0, 5);  tic;
    co2 = struct('inj', 0, 'prod', 0);
    while ka <= na
        frente = find(state.s(:, io) > 0, 1);              % primeira celula ainda com salmoura
        if isempty(frente), frente = N; end
        dtp = min([dtMaxPVI, dtCel(frente), 2*dtAnt, alvos(ka) - pvi]);       % rampa: o passo no maximo dobra
        if alvos(ka) - pvi - dtp < 1e-3*dtp, dtp = alvos(ka) - pvi; end
        state0 = state;
        while true
            dt = dtp*T1;
            [state, rep] = nls.solveTimestep(state0, dt, model, forcas{:}, 'controlId', 1);
            its = its + sum(cellfun(@(r) r.Iterations, rep.StepReports));
            if rep.Converged, break; end
            cortes = cortes + 1;  dtp = dtp/2;
            assert(dtp > 1e-12, 'passo nao convergiu em PVI %.6f', pvi);
        end
        dtAnt = dtp;
        % balanco de CO2 no volume de controle das celulas 1..N-1: o que sai e o fluxo do componente gas pela ultima face
        % interna, com as propriedades da celula a montante (a N-1, pois os dois fluxos apontam para fora)
        qu = state.flux(interna, :);  qu = qu(end, :);
        assert(all(qu >= -1e-12*Q));
        co2.inj = co2.inj + Q*dt;
        co2.prod = co2.prod + dt*(qu(ig)/(1 + state.rv(N - 1)) + qu(io)*state.rs(N - 1)/(1 + state.rs(N - 1)));
        if isfield(P, 'dbg')
            c = P.dbg;  pvA = model.operators.pv;  bOa = 1./(1 + state.rs);  bGa = 1./(1 + state.rv);
            Oa = pvA.*(bOa.*state.s(:, io) + state.rv.*bGa.*state.s(:, ig));
            dbgA = [pvi + dtp, Oa(c)/pv0(c), state.s(c, io), state.rv(c - 1)/rvMax, state.rv(c)/rvMax, state.flux(interna, ig)'*0 + 0];
            dbgA = dbgA(1:5);  qg = state.flux(interna, ig);  dbgA(6) = qg(c - 1)/Q;  dbgA(7) = qg(c)/Q;
        end
        if isfield(P, 'dbg2')
            % residuo do balanco discreto de volume de salmoura nas celulas bifasicas saturadas antes e depois do passo
            pvA = model.operators.pv;  VlN = state.s(:, io).*pvA;  VlO = state0.s(:, io).*pvA;
            qf_ = state.flux(interna, io);
            div_ = accumarray(ia, qf_, [N, 1]) - accumarray(ib, qf_, [N, 1]);
            div_(N) = div_(N) + state.flux(bc.face, io)*bcSinal;
            res_ = (VlN - VlO + dt*div_)./pvA;
            bif = state.s(:, io) > 0 & state.s(:, ig) > 0 & state0.s(:, io) > 0 & state0.s(:, ig) > 0;
            bif(1:frente) = false;
            if any(bif)
                [mx, im] = max(abs(res_).*bif);
                dbg2 = [dbg2; pvi + dtp, mx, im, frente, res_(min(frente + 1, N)), res_(min(frente + 2, N)), state.s(min(frente + 1, N), io)]; %#ok<AGROW>
            end
        end
        [state, model, S] = passo_sal(state, model, S, dt);
        salSai = salSai + S.sal_saida;
        if isfield(P, 'dbg')
            pvB = model.operators.pv;  bOb2 = 1./(1 + state.rs);  bGb2 = 1./(1 + state.rv);
            Ob = pvB.*(bOb2.*state.s(:, io) + state.rv.*bGb2.*state.s(:, ig));
            if dbgA(3) < 0.999 && (Oa(c) > 1e-9*pv0(c))
                fprintf('DBG pvi %.6f O/pv0 %.5f -> %.5f  S_l %.4f -> %.4f  rv(c-1)/rvS %.3f rv(c)/rvS %.3f  qg_in/Q %.4f qg_out/Q %.4f  Ms/pv0 %.5f pv/pv0 %.5f\n', ...
                        dbgA(1), dbgA(2), Ob(c)/pv0(c), dbgA(3), state.s(c, io), dbgA(4), dbgA(5), dbgA(6), dbgA(7), S.Ms(c)/pv0(c), pvB(c)/pv0(c));
            end
        end
        sig = S.Ms./Vb;
        if isfield(P, 'sem_dano') && P.sem_dano
            km = ones(N, 1);                               % permeabilidade intacta: a pressao no poco da o skin aparente sem dano
        else
            km = kc(phi0 - sig)./(1 + P.beta_s*sig);
        end
        [T, Tall] = trans(km);
        model.operators.T = T;  model.operators.T_all = Tall;
        pvi = pvi + dtp;  passos = passos + 1;
        % indicadores
        sO = state.s(:, io);  sG = state.s(:, ig);
        lt = fluid.krO(sO)/(P.visc_water*1e-3) + fluid.krG(sG)/(P.visc_gas*1e-3);
        pw = state.pressure(1) + Q/(2*pi*H*k0*km(1)/lw*lt(1));
        dp = pw - 150*atm;
        hist(end + 1, :) = [pvi, pw, state.pressure(1), sum((1./km - 1).*dlnr), log(rs_/rw)*(dp/dp0 - 1), ...
                            sum((lam0./(km.*lt) - 1).*dlnr), sum((lam0./lt - 1).*dlnr), x_frente(xc, sO), ...
                            sum(cellfun(@(r) r.Iterations, rep.StepReports))]; %#ok<AGROW>
        if abs(pvi - alvos(ka)) < 1e-9
            pvC = model.operators.pv;  bO_ = 1./(1 + state.rs);  bG_ = 1./(1 + state.rv);
            invC = pvC.*(bG_.*sG + state.rs.*bO_.*sO);  invC = sum(invC(1:N - 1));
            bal(end + 1, :) = [pvi, co2.inj, co2.prod, invC, (sum(S.Md) + sum(S.Ms) + salSai)/sal0 - 1]; %#ok<AGROW>
            Sl(ka, :) = sO';  SG(ka, :) = sig';  RS(ka, :) = state.rs';  RV(ka, :) = state.rv';  PR(ka, :) = state.pressure';
            PVc(ka, :) = model.operators.pv';  LT(ka, :) = lt';  MD(ka, :) = S.Md';
            if mod(ka, 20) == 0
                fprintf('%s pvi %6.3f passos %d its %d cortes %d t %5.0f s  x_D %.4f s %.4f s_ap %.4f (formula %.4f; sem dano %.4f) dividas %d\n', ...
                        nome, pvi, passos, its, cortes, toc, hist(end, 8), hist(end, 4), hist(end, 5), hist(end, 6), hist(end, 7), S.dividas);
            end
            ka = ka + 1;
        end
    end
    pvF = model.operators.pv;
    bO = 1./(1 + state.rs);  bG = 1./(1 + state.rv);
    co2.fim = pvF.*(bG.*state.s(:, ig) + state.rs.*bO.*state.s(:, io));  co2.fim = sum(co2.fim(1:N - 1));
    co2.erro_rel = (co2.fim - (co2.inj - co2.prod))/co2.inj;
    out = struct('x', xc', 'r', rc', 'r_bordas', re', 'pvi', alvos, 'S_l', Sl, 'sigma_s', SG, 'rs', RS, 'rv', RV, 'p', PR, 'pv', PVc, ...
                 'lam_t', LT, 'Md', MD, 'Vb', Vb', 'hist', hist, 'tempo_s', toc, 'passos', passos, 'iteracoes', its, 'cortes', cortes, 'N', N, ...
                 'dtMaxPVI', dtMaxPVI, 'Q', Q, 'T1', T1, 'k0', k0, 'dp0', dp0, 'P', P, 'co2', co2, 'sal_ini', sal0, ...
                 'sal_dissolvido_fim', sum(S.Md), 'sal_solido_fim', sum(S.Ms), 'dividas', S.dividas, 'divida_vol', S.divida_vol, 'dbg2', dbg2, 'bal', bal, 'sal_saida', salSai);
    if nargin > 4 && ~isempty(nome)
        save(fullfile(fileparts(mfilename('fullpath')), 'resultados', [nome '.mat']), '-struct', 'out', '-v7');
    end

    function v = kc(phi)
        ph = max(phi, P.phi_min_ratio*phi0);
        v = (ph/phi0).^P.n_kc.*((1 - phi0)./(1 - ph)).^2;
    end

    function [state, model, S] = passo_sal(state, model, S, dt)
        pv = model.operators.pv;
        sO = state.s(:, io);  sG = state.s(:, ig);  rs = state.rs;  rv = state.rv;
        Vl = sO.*pv;
        tem = Vl > 1e-14*pv;
        inv = zeros(N, 1);  inv(tem) = 1./Vl(tem);
        % 1. transporte com o fluxo da salmoura
        qf = state.flux(interna, io);
        qp = max(qf, 0);  qm = max(-qf, 0);
        qs = max(state.flux(bc.face, io)*bcSinal, 0);
        sai = accumarray(ia, qp, [N, 1]) + accumarray(ib, qm, [N, 1]);
        sai(N) = sai(N) + qs;
        A = speye(N) + dt*spdiags(sai.*inv, 0, N, N) - dt*sparse(ib, ia, qp.*inv(ia), N, N) - dt*sparse(ia, ib, qm.*inv(ib), N, N);
        Md = A\S.Md;
        S.sal_saida = dt*qs*Md(N)*inv(N);                 % halita que deixou o dominio com a salmoura
        % 2. precipitacao
        dV = zeros(N, 1);
        aliq = Vl./(1 + rs);
        ex = tem & (Md > P.c_s*Vl);
        dV(ex) = min((Md(ex) - P.c_s*Vl(ex))./(1 - P.c_s*(1 + rs(ex))), min(Md(ex), aliq(ex)));
        seco = ~tem & (Md > 0);
        dV(seco) = Md(seco);
        Md = Md - dV;
        S.Ms = S.Ms + dV;  S.Md = Md;
        if P.theta ~= 1 || ~any(dV > 0), return; end
        % 3. o cristal conserva o seu volume
        bO = 1./(1 + rs);  bG = 1./(1 + rv);
        O  = pv.*(bO.*sO + rv.*bG.*sG);
        Gc = pv.*(bG.*sG + rs.*bO.*sO);
        mex = false(N, 1);
        i = find(ex);  O(i) = O(i) - dV(i);  pv(i) = pv(i) - dV(i);  mex(i) = true;
        for i = find(seco)'
            d = dV(i);  gi = d*bG(i);  oi = d*rv(i)*bG(i);
            O(i) = O(i) - oi;  Gc(i) = Gc(i) - gi;  pv(i) = pv(i) - d;  mex(i) = true;
            j = min(i + 1, N);
            O(j) = O(j) - d + oi;  Gc(j) = Gc(j) + gi;  mex(j) = true;
            S.dividas = S.dividas + 1;  S.divida_vol = S.divida_vol + d;
            while O(j) < 0 && j < N                         % a celula seguinte tambem nao tem agua para devolver
                d = -O(j);  O(j) = 0;  Gc(j) = Gc(j) - d;
                j = j + 1;  O(j) = O(j) - d;  Gc(j) = Gc(j) + d;  mex(j) = true;
            end
        end
        i = find(mex);
        den = 1 - rvMax*rsMax;
        a = (O(i) - rvMax*Gc(i))/den;  g = (Gc(i) - rsMax*O(i))/den;
        vt = O(i) + Gc(i);                                  % = pv(i), a menos de arredondamento
        so = a*(1 + rsMax)./vt;  sg = g*(1 + rvMax)./vt;  rsn = repmat(rsMax, numel(i), 1);  rvn = repmat(rvMax, numel(i), 1);
        sg_ = a <= 0;                                       % so gas
        so(sg_) = 0;  sg(sg_) = 1;  rvn(sg_) = max(O(i(sg_))./Gc(i(sg_)), 1e-12);
        sl_ = g <= 0;                                       % so salmoura
        so(sl_) = 1;  sg(sl_) = 0;  rsn(sl_) = max(Gc(i(sl_)), 0)./O(i(sl_));
        state.s(i, io) = so;  state.s(i, ig) = sg;  state.rs(i) = rsn;  state.rv(i) = rvn;
        pv(i) = vt;
        model.operators.pv = pv;
        % O estado convergido guarda ComponentTotalMass (GenericBlackOilModel.OutputStateFunctions), que o MRST reusa como a
        % massa do passo anterior. Depois de mexer em s, rs, rv e no volume poroso esse valor esta vencido: sem remove-lo o
        % MRST devolve a celula o volume que a precipitacao retirou.
        state = model.reduceState(state, true);
    end
end

function xf = x_frente(x, Sl)
% Cruzamento de S_l = 0,30 a partir da entrada (criterio do artigo, comum_an.x_frente); 0 sem zona seca.
    abaixo = Sl < 0.30;
    if ~abaixo(1), xf = 0; return; end
    k = find(~abaixo, 1);
    if isempty(k), xf = x(end); return; end
    xf = x(k - 1) + (0.30 - Sl(k - 1))*(x(k) - x(k - 1))/(Sl(k) - Sl(k - 1));
end
