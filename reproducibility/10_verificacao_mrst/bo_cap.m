function out = bo_cap(P, N, dtMaxPVI, pviFim, nome)
%BO_CAP  Injecao de CO2 seco num anel radial saturado de salmoura, com pressao capilar, no black-oil do MRST, e sal por
% separacao de operadores. Mesma fisica de bo_radial.m, com tres diferencas:
%
%   1. O papel das fases esta trocado: "oleo" (O) = fase rica em CO2 e "gas" (G) = salmoura. A pressao de referencia do
%      black-oil passa a ser a do CO2, e a da salmoura e p + pcOG, com pcOG = -Pc(S_l). Com a salmoura como referencia a
%      pressao primaria caia a -1e9 Pa nas celulas secas e o Newton deixava de convergir.
%          rs (componente gas na fase oleo) = agua vaporizada no CO2,     rsSat = c_w/(1 - c_w)
%          rv (componente oleo na fase gas) = CO2 dissolvido na salmoura,  rvSat = c_g/(1 - c_g)
%   2. Pressao capilar de van Genuchten com a extensao de Webb (pc_webb.m), como em Kelly e Mathias (2018); P.Pc0 = 0 a
%      desliga. O sal retido redissolve quando a salmoura que o toca fica abaixo da solubilidade.
%   3. A fronteira externa pode ficar alem do anel de referencia (P.r_ext >= P.r_ref): com pressao capilar, uma fronteira
%      de pressao dentro da regiao bifasica age como reservatorio de salmoura. Volumes porosos injetados, coordenada de
%      volume, skin e skin aparente referem-se ao anel r_w..r_ref.
%
% P: caso_base() mais r_w, r_ref, r_ext, H, Q (m3/s), k0 (m2), omega_0, c_s, beta_s, n_kc, phi_min_ratio, theta, Pc0 (Pa),
%    m_vg; opcionais: sem_dano, nsub, Pcd (padrao 1e9 Pa).
    mrstModule add ad-core ad-blackoil ad-props
    ic = 1;  il = 2;                                       % fases: CO2 (O) e salmoura (G)
    rw = P.r_w;  rref = P.r_ref;  rext = P.r_ext;  H = P.H;  phi0 = P.porosidade;  k0 = P.k0;  Q = P.Q;
    Lx = P.domain_length;
    re = rw*(rext/rw).^((0:N)'/N);
    rc = sqrt(re(1:N).*re(2:N+1));
    Vb = pi*(re(2:N+1).^2 - re(1:N).^2)*H;
    pv0 = phi0*Vb;
    PV = phi0*pi*(rref^2 - rw^2)*H;                        % volume poroso do anel de referencia
    xe = Lx*(re.^2 - rw^2)/(rref^2 - rw^2);
    xc = 0.5*(xe(1:N) + xe(2:N+1));
    dlnr = log(re(2:N+1)./re(1:N));
    dentro = rc < rref;                                    % celulas do anel de referencia
    kref = find(dentro, 1, 'last');
    assert(kref == N || abs(re(kref + 1) - rref) < 1e-9*rref, 'r_ref tem de cair numa borda de celula');
    G = computeGeometry(cartGrid([N, 1, 1], [N, 1, 1]));
    rock = makeRock(G, k0, phi0);
    % fluido com as fases trocadas
    mug = P.visc_gas*1e-3;  muw = P.visc_water*1e-3;
    rCmax = P.c_w/(1 - P.c_w);  rLmax = P.c_g/(1 - P.c_g);
    fluid = initSimpleADIFluid('phases', 'OG', 'mu', [mug, muw], 'rho', [1000, 1000], 'n', [1, 1]);
    fluid.rsSat = @(p) rCmax + 0*p;  fluid.rvSat = @(p) rLmax + 0*p;
    fluid.bO  = @(p, rs, flag) 1./(1 + rs) + 0*p;  fluid.bG  = @(p, rv, flag) 1./(1 + rv) + 0*p;
    fluid.muO = @(p, rs, flag) mug + 0*p;          fluid.muG = @(p, rv, flag) muw + 0*p;
    fluid.rhoOS = 1000;  fluid.rhoGS = 1000;
    den = 1 - P.s_gr - P.s_wr;
    Se = @(sg) min(max((sg - P.s_gr)/den, 0), 1);
    if isfield(P, 'krg_seco') && strcmp(P.krg_seco, 'linear')
        extra = @(sg) (1 - P.krg_max)*min(max((sg - (1 - P.s_wr))/P.s_wr, 0), 1);
    else
        extra = @(sg) 0*sg;
    end
    krg = @(sg) P.krg_max*Se(sg).^P.n_g + extra(sg);       % funcao da saturacao da fase rica em CO2
    krl = @(sl) P.krw_max*(1 - Se(1 - sl)).^P.n_w;         % funcao da saturacao de salmoura
    fluid.krO = krg;  fluid.krOG = krg;  fluid.krG = krl;
    if ~isfield(P, 'Pcd'), P.Pcd = 1e9; end
    if P.Pc0 > 0
        [~, parPc, pcSl] = pc_webb(P.Pc0, P.m_vg, P.s_wr, P.Pcd);
    else
        pcSl = @(sl) 0*sl;  parPc = struct();
    end
    fluid.pcOG = @(sg) -pcSl(sg);                          % p_salmoura - p_CO2
    model = ModeloOG(G, rock, fluid, 'disgas', true, 'vapoil', true, 'water', false);
    model.gravity = [0, 0, 0];
    model.toleranceCNV = 1e-7;  model.toleranceMB = 1e-10;
    model.minimumPressure = -inf;
    Nn = G.faces.neighbors;  interna = all(Nn ~= 0, 2);
    Nint = Nn(interna, :);
    assert(all(Nint(:, 2) == Nint(:, 1) + 1) && size(Nint, 1) == N - 1);
    ia = Nint(:, 1);  ib = Nint(:, 2);
    la = log(re(ia + 1)./rc(ia));  lb = log(rc(ib)./re(ia + 1));
    p0 = 150*atm;
    bc = pside([], G, 'xmax', p0, 'sat', [0, 1]);
    assert(numel(bc.face) == 1 && sum(Nn(bc.face, :)) == N);
    bcSinal = 1 - 2*(Nn(bc.face, 2) ~= 0);
    lN = log(rext/rc(N));  lw = log(rc(1)/rw);
    function [T, Tall] = trans(km)
        T = 2*pi*H*k0./(la./km(ia) + lb./km(ib));
        Tall = ones(G.faces.num, 1)*min(T);
        Tall(interna) = T;
        Tall(bc.face) = 2*pi*H*k0*km(N)/lN;
    end
    [~, Tall] = trans(ones(N, 1));
    model.operators = setupOperatorsTPFA(G, rock, 'trans', Tall, 'porv', pv0);
    T1 = PV/Q;
    W = addWell([], G, rock, 1, 'Type', 'rate', 'Val', Q, 'compi', [1, 0], 'WI', 2*pi*H*k0/lw, 'Dir', 'x', 'sign', 1, 'Name', 'I');
    ctrl = struct('W', W, 'bc', bc, 'src', []);
    [forcas, fstruct] = model.getDrivingForces(ctrl);
    w = warning('off', 'all');  model = model.validateModel(fstruct);  warning(w);
    state = initResSol(G, p0, [0, 1]);
    state.rs = repmat(rCmax, N, 1);  state.rv = repmat(1e-12, N, 1);
    state = model.validateState(state);
    [model, state] = model.updateForChangedControls(state, fstruct);
    nls = NonLinearSolver('maxIterations', 25, 'maxTimestepCuts', 0, 'errorOnFailure', false, 'useRelaxation', true, 'verbose', false);
    S = struct('Md', P.omega_0*pv0, 'Ms', zeros(N, 1), 'dividas', 0, 'divida_vol', 0, 'sal_saida', 0);
    sal0 = sum(S.Md);
    if ~isfield(P, 'nsub'), P.nsub = 10; end
    vD = P.c_w/(P.s_wr*(1 - P.c_g - P.omega_0));          % estimativa da velocidade da frente (fracao do anel por VP)
    dtCel = (pv0/PV)/vD/P.nsub;
    alvos = [(1:100)*0.005, 0.5 + (1:30)*0.05, 2.0 + (1:80)*0.1];
    alvos = alvos(alvos <= pviFim + 1e-12);
    na = numel(alvos);
    Sl = zeros(na, N);  RS = Sl;  RV = Sl;  PR = Sl;  SG = Sl;  PVc = Sl;  LT = Sl;  MD = Sl;
    hist = zeros(0, 12);        % pvi, p_w, p(1), s, s_ap (pressao), s_ap (formula), s_ap sem dano (formula), x_D, iteracoes, sal solido, volume poroso seco, celulas secas
    lam0 = P.krw_max/muw;
    dp0 = Q*log(rref/rw)/(2*pi*H*k0*lam0);
    km = ones(N, 1);
    pvi = 0;  passos = 0;  its = 0;  cortes = 0;  ka = 1;  dtAnt = 1e-4*dtCel(1);  salSai = 0;  bal = zeros(0, 5);  tic;
    co2 = struct('inj', 0, 'prod', 0);
    warning('off', 'all');
    while ka <= na
        frente = find(state.s(:, il) > 0.30, 1);
        if isempty(frente), frente = N; end
        dtp = min([dtMaxPVI, dtCel(frente), 2*dtAnt, alvos(ka) - pvi]);
        if alvos(ka) - pvi - dtp < 1e-3*dtp, dtp = alvos(ka) - pvi; end
        state0 = state;
        while true
            dt = dtp*T1;
            [state, rep] = nls.solveTimestep(state0, dt, model, forcas{:}, 'controlId', 1);
            its = its + sum(cellfun(@(r) r.Iterations, rep.StepReports));
            if rep.Converged, break; end
            cortes = cortes + 1;  dtp = dtp/2;
            assert(dtp > 1e-13, 'passo nao convergiu em PVI %.6f', pvi);
        end
        dtAnt = dtp;
        qu = state.flux(interna, :);  qu = qu(end, :);     % CO2 que deixa as celulas 1..N-1
        co2.inj = co2.inj + Q*dt;
        co2.prod = co2.prod + dt*(max(qu(ic), 0)/(1 + state.rs(N - 1)) + max(qu(il), 0)*state.rv(N - 1)/(1 + state.rv(N - 1)) ...
                                  + min(qu(ic), 0)/(1 + state.rs(N)) + min(qu(il), 0)*state.rv(N)/(1 + state.rv(N)));
        [state, model, S] = passo_sal(state, model, S, dt);
        salSai = salSai + S.sal_saida;
        sig = S.Ms./Vb;
        if isfield(P, 'sem_dano') && P.sem_dano
            km = ones(N, 1);
        else
            km = kc(phi0 - sig)./(1 + P.beta_s*sig);
        end
        [T, Tall] = trans(km);
        model.operators.T = T;  model.operators.T_all = Tall;
        pvi = pvi + dtp;  passos = passos + 1;
        sL = state.s(:, il);  sC = state.s(:, ic);
        lt = krl(sL)/muw + krg(sC)/mug;
        pw = state.pressure(1) + Q/(2*pi*H*k0*km(1)/lw*lt(1));
        if kref == N, pref = p0; else, pref = 0.5*(state.pressure(kref) + state.pressure(kref + 1)); end
        seco = sL < 1e-9;
        hist(end + 1, :) = [pvi, pw, state.pressure(1), sum((1./km(dentro) - 1).*dlnr(dentro)), log(rref/rw)*((pw - pref)/dp0 - 1), ...
                            sum((lam0./(km(dentro).*lt(dentro)) - 1).*dlnr(dentro)), sum((lam0./lt(dentro) - 1).*dlnr(dentro)), x_frente(xc, sL), ...
                            sum(cellfun(@(r) r.Iterations, rep.StepReports)), sum(S.Ms), sum(pv0(seco)), sum(seco)]; %#ok<AGROW>
        if abs(pvi - alvos(ka)) < 1e-9
            pvC = model.operators.pv;  bC_ = 1./(1 + state.rs);  bL_ = 1./(1 + state.rv);
            invC = pvC.*(bC_.*sC + state.rv.*bL_.*sL);  invC = sum(invC(1:N - 1));
            bal(end + 1, :) = [pvi, co2.inj, co2.prod, invC, (sum(S.Md) + sum(S.Ms) + salSai)/sal0 - 1]; %#ok<AGROW>
            Sl(ka, :) = sL';  SG(ka, :) = sig';  RS(ka, :) = state.rs';  RV(ka, :) = state.rv';  PR(ka, :) = state.pressure';
            PVc(ka, :) = pvC';  LT(ka, :) = lt';  MD(ka, :) = S.Md';
            if mod(ka, 10) == 0
                fprintf('%s pvi %6.3f passos %d its %d cortes %d t %5.0f s  x_D %.4f s %.4f s_ap %.4f (formula %.4f; sem dano %.4f) C30 %.5f secas %d dividas %d\n', ...
                        nome, pvi, passos, its, cortes, toc, hist(end, 8), hist(end, 4), hist(end, 5), hist(end, 6), hist(end, 7), ...
                        hist(end, 10)/max(hist(end, 11), realmin), hist(end, 12), S.dividas);
            end
            ka = ka + 1;
        end
    end
    co2.erro_rel = (bal(end, 4) - (bal(end, 2) - bal(end, 3)))/bal(end, 2);
    out = struct('x', xc', 'r', rc', 'r_bordas', re', 'pvi', alvos, 'S_l', Sl, 'sigma_s', SG, 'rs', RS, 'rv', RV, 'p', PR, 'pv', PVc, ...
                 'lam_t', LT, 'Md', MD, 'Vb', Vb', 'hist', hist, 'tempo_s', toc, 'passos', passos, 'iteracoes', its, 'cortes', cortes, 'N', N, ...
                 'dtMaxPVI', dtMaxPVI, 'Q', Q, 'T1', T1, 'k0', k0, 'dp0', dp0, 'P', P, 'co2', co2, 'sal_ini', sal0, 'parPc', parPc, ...
                 'sal_dissolvido_fim', sum(S.Md), 'sal_solido_fim', sum(S.Ms), 'dividas', S.dividas, 'divida_vol', S.divida_vol, ...
                 'bal', bal, 'sal_saida', salSai, 'kref', kref);
    if nargin > 4 && ~isempty(nome)
        save(fullfile(fileparts(mfilename('fullpath')), 'resultados', [nome '.mat']), '-struct', 'out', '-v7');
    end

    function v = kc(phi)
        ph = max(phi, P.phi_min_ratio*phi0);
        v = (ph/phi0).^P.n_kc.*((1 - phi0)./(1 - ph)).^2;
    end

    function [state, model, S] = passo_sal(state, model, S, dt)
        pv = model.operators.pv;
        sL = state.s(:, il);  sC = state.s(:, ic);  rL = state.rv;  rC = state.rs;   % rL: CO2 na salmoura; rC: agua no CO2
        Vl = sL.*pv;
        tem = Vl > 1e-14*pv;
        inv = zeros(N, 1);  inv(tem) = 1./Vl(tem);
        % 1. transporte da halita dissolvida com o fluxo da salmoura (montante, implicito; os dois sentidos)
        qf = state.flux(interna, il);
        qp = max(qf, 0);  qm = max(-qf, 0);
        qs = max(state.flux(bc.face, il)*bcSinal, 0);
        sai = accumarray(ia, qp, [N, 1]) + accumarray(ib, qm, [N, 1]);
        sai(N) = sai(N) + qs;
        A = speye(N) + dt*spdiags(sai.*inv, 0, N, N) - dt*sparse(ib, ia, qp.*inv(ia), N, N) - dt*sparse(ia, ib, qm.*inv(ib), N, N);
        Md = A\S.Md;
        S.sal_saida = dt*qs*Md(N)*inv(N);
        % 2. precipitacao e redissolucao (equilibrio com a solubilidade c_s)
        dV = zeros(N, 1);
        aliq = Vl./(1 + rL);
        alvo = (Md - P.c_s*Vl)./(1 - P.c_s*(1 + rL));
        ex = tem & ((alvo > 0) | (alvo < 0 & S.Ms > 0));
        dV(ex) = max(min(alvo(ex), min(Md(ex), aliq(ex))), -S.Ms(ex));
        seco = ~tem & (Md > 0);
        dV(seco) = Md(seco);
        Md = Md - dV;
        S.Ms = S.Ms + dV;  S.Md = Md;
        if P.theta ~= 1 || ~any(dV ~= 0), return; end
        % 3. o cristal conserva o seu volume: sai do componente salmoura (agua + sal dissolvido) e do volume poroso
        bL = 1./(1 + rL);  bC = 1./(1 + rC);
        O  = pv.*(bL.*sL + rC.*bC.*sC);                    % componente salmoura
        Gc = pv.*(bC.*sC + rL.*bL.*sL);                    % componente CO2
        mex = false(N, 1);
        i = find(ex);  O(i) = O(i) - dV(i);  pv(i) = pv(i) - dV(i);  mex(i) = true;
        for i = find(seco)'
            d = dV(i);  gi = d*bC(i);  oi = d*rC(i)*bC(i);
            O(i) = O(i) - oi;  Gc(i) = Gc(i) - gi;  pv(i) = pv(i) - d;  mex(i) = true;
            j = min(i + 1, N);
            O(j) = O(j) - d + oi;  Gc(j) = Gc(j) + gi;  mex(j) = true;
            S.dividas = S.dividas + 1;  S.divida_vol = S.divida_vol + d;
            while O(j) < 0 && j < N
                d = -O(j);  O(j) = 0;  Gc(j) = Gc(j) - d;
                j = j + 1;  O(j) = O(j) - d;  Gc(j) = Gc(j) + d;  mex(j) = true;
            end
        end
        i = find(mex);
        dd = 1 - rCmax*rLmax;
        a = (O(i) - rCmax*Gc(i))/dd;  g = (Gc(i) - rLmax*O(i))/dd;
        vt = O(i) + Gc(i);
        sl = a*(1 + rLmax)./vt;  sc = g*(1 + rCmax)./vt;  rLn = repmat(rLmax, numel(i), 1);  rCn = repmat(rCmax, numel(i), 1);
        soC = a <= 0;                                       % so a fase rica em CO2
        sl(soC) = 0;  sc(soC) = 1;  rCn(soC) = max(O(i(soC))./Gc(i(soC)), 0);
        soL = g <= 0;                                       % so salmoura
        sl(soL) = 1;  sc(soL) = 0;  rLn(soL) = max(Gc(i(soL))./O(i(soL)), 1e-12);
        state.s(i, il) = sl;  state.s(i, ic) = sc;  state.rv(i) = rLn;  state.rs(i) = rCn;
        pv(i) = vt;
        model.operators.pv = pv;
        state = model.reduceState(state, true);            % a massa guardada do passo anterior esta vencida (ver bo_radial.m)
    end
end

function xf = x_frente(x, Sl)
    abaixo = Sl < 0.30;
    if ~abaixo(1), xf = 0; return; end
    k = find(~abaixo, 1);
    if isempty(k), xf = x(end); return; end
    xf = x(k - 1) + (0.30 - Sl(k - 1))*(x(k) - x(k - 1))/(Sl(k) - Sl(k - 1));
end
