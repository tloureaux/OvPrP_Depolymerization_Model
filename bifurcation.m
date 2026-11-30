clc; clear; close all;

%% Settings
regenerate = true;          % true: rebuild the .mat files (slow, overwrites)
do_equilibria = true;
do_sweep      = true;

fileEq = 'bifurcation_data.mat';
fileSw = 'sweep_results.mat';

C0_vals_default   = linspace(0.01, 5, 991);
C0_values_default = linspace(0.01, 5, 491);

% model parameters
P.alpha = 1e-2;  P.rho = 0.7;   P.omega  = 0.1;  P.sigma = 1e-4;
P.beta  = 150;   P.mu  = 0.01;  P.lambda = 230;
P.gamma = 8;     P.tau = 0.8;   P.delta  = 0.8;  P.k1    = 250;     % phase 2
ph1 = struct('gamma', 5, 'tau', 0.1, 'delta', 0.1, 'k1', 10);       % phase 1
P.nT = 2;  P.n1 = 6;  P.n2 = 12;  P.N = 100;

M0    = 100;
T1    = 300;     % oligomerization phase
T2    = 500;     % depolymerization phase
tail  = 0.20;    % fraction of the depolymerization phase used for the averages
nScan = 30000;   % grid points for the root search in W*
tolLC = 1e-3;    % relative peak-to-peak above which isLC is set

colEq = [0 0.78 0];  colTr = [0 0 0];  colLC = [1 0 0];
xr    = [0 5];       yr    = [0 8];
out   = 'bifurcation00';

sizes_red = [P.nT, P.n1, P.n2 + P.nT*(0:P.N-1)];
Mw_of = @(Z, C) (C - sizes_red*Z + (sizes_red.^2)*Z) / C;
f = make_formulas(P);

%% PART 1
if regenerate
    if do_equilibria
        if isfile(fileEq)
            t = load(fileEq, 'C0_vals');   C0_vals = t.C0_vals;
            fprintf('reusing the grid of %s (%d concentrations)\n', fileEq, numel(C0_vals));
        else
            C0_vals = C0_vals_default;
        end

        nE = numel(C0_vals);
        Wstar_all = cell(nE,1);  Mwstar_all = cell(nE,1);  mr_all = cell(nE,1);

        tic;
        for ic = 1:nE
            C  = C0_vals(ic);
            Wr = find_equilibria(C, f, nScan);
            nr = numel(Wr);
            Mw = nan(nr,1);  mr = nan(nr,1);
            for ib = 1:nr
                Z = build_eq(Wr(ib), f, P.N);
                Mw(ib) = Mw_of(Z, C);
                mr(ib) = max(real(stability(Z, C, P)));
            end
            Wstar_all{ic} = Wr(:);  Mwstar_all{ic} = Mw;  mr_all{ic} = mr;
            if mod(ic, 50) == 0
                fprintf('equilibria %4d / %d  (C0 = %.4f, %d root(s), %.0f s)\n', ...
                        ic, nE, C, nr, toc);
            end
        end
        save(fileEq, 'C0_vals', 'Wstar_all', 'Mwstar_all', 'mr_all');
        fprintf('Saved %s (%d concentrations)\n', fileEq, nE);
    end

    if do_sweep
        if isfile(fileSw)
            t = load(fileSw, 'C0_values');  C0_values = t.C0_values;
            fprintf('reusing the grid of %s (%d concentrations)\n', fileSw, numel(C0_values));
        else
            C0_values = C0_values_default;
        end

        % oligomerization phase, run once
        F1 = @(t, Z) F_ode(Z, M0, P.n1, P.n2, P.N, P.alpha, P.sigma, P.rho, ...
                           P.omega, P.beta, P.mu, P.lambda, ...
                           ph1.gamma, ph1.tau, ph1.delta, ph1.k1);
        [~, Y1] = ode23s(F1, [0 T1], zeros(P.N+2, 1));
        z0 = Y1(end,:).' / M0;
        z0(1:2) = 0;                     % keep only S and the aggregates E_i
        z0 = z0 / (sizes_red * z0);      % rescale to unit mass

        nS = numel(C0_values);
        Mw_vals = nan(1,nS);  Mw_min = nan(1,nS);  Mw_max = nan(1,nS);
        isLC = false(1,nS);
        odeopts = odeset('RelTol', 1e-8, 'AbsTol', 1e-11);

        tic;
        for ic = 1:nS
            C  = C0_values(ic);
            F2 = @(t, Z) F_ode(Z, C, P.n1, P.n2, P.N, P.alpha, P.sigma, P.rho, ...
                               P.omega, P.beta, P.mu, P.lambda, ...
                               P.gamma, P.tau, P.delta, P.k1);
            try
                sol = ode15s(F2, [0 T2], z0*C, odeopts);
                tf  = linspace((1-tail)*T2, T2, 2000);
                Mw  = Mw_of(deval(sol, tf), C);
                Mw_vals(ic) = mean(Mw);
                Mw_min(ic)  = min(Mw);
                Mw_max(ic)  = max(Mw);
                isLC(ic) = (Mw_max(ic) - Mw_min(ic)) > tolLC*max(1, abs(Mw_vals(ic)));
            catch
                fprintf('  integration failed at C0 = %.4f\n', C);
            end
            if mod(ic, 25) == 0
                fprintf('sweep %4d / %d  (C0 = %.4f, %.0f s)\n', ic, nS, C, toc);
            end
        end
        save(fileSw, 'C0_values', 'Mw_vals', 'Mw_min', 'Mw_max', 'isLC');
        fprintf('Saved %s (%d concentrations, %d flagged)\n', fileSw, nS, sum(isLC));
    end
end

%% PART 2
if ~isfile(fileEq) || ~isfile(fileSw)
    error(['%s or %s not found. Set regenerate = true to build them, ' ...
           'or run from the folder that holds them.'], fileEq, fileSw);
end
E = load(fileEq);
S = load(fileSw);

% principal branch solid
nE   = numel(E.C0_vals);
nMax = max(cellfun(@numel, E.Mwstar_all));
Mmain  = nan(nE, 1);
Mextra = nan(nE, max(nMax-1, 1));
for ic = 1:nE
    m = E.Mwstar_all{ic}(:);
    if isempty(m), continue; end
    [~, imax] = max(m);
    Mmain(ic) = m(imax);
    o = m;  o(imax) = [];
    if ~isempty(o), Mextra(ic, 1:numel(o)) = o.'; end
end

% Hopf point, from the leading eigenvalue on the branch
lead = nan(1, nE);
for ic = 1:nE
    r = E.mr_all{ic};
    if ~isempty(r), lead(ic) = r(end); end
end
j = find(lead(1:end-1) < 0 & lead(2:end) >= 0, 1, 'last');
if isempty(j)
    C0H = NaN;
    warning('no stability change found: the Hopf point could not be located.');
else
    C0H = 0.5*(E.C0_vals(j) + E.C0_vals(j+1));
end

% limit-cycle extrema, kept only above the Hopf point
if isfinite(C0H)
    lc = S.isLC & S.C0_values > C0H;
else
    lc = S.isLC;
end
dropped = S.isLC & ~lc;
fprintf('C0^H = %.4f uM | %d limit-cycle points kept', C0H, sum(lc));
if any(dropped)
    fprintf(', %d dropped below it (up to C0 = %.3f)', ...
            sum(dropped), max(S.C0_values(dropped)));
end
fprintf('\n');

%% Figure
fig = figure('Color', 'w', 'Position', [60 60 700 520]);
ax  = axes(fig);  hold(ax, 'on');

hC = plot(ax, nan, nan, '-',  'Color', colEq, 'LineWidth', 2.0);
hH = plot(ax, nan, nan, '--', 'Color', colEq, 'LineWidth', 1.6);
hT = plot(ax, nan, nan, '-',  'Color', colTr, 'LineWidth', 2.4);
hB = plot(ax, nan, nan, '--', 'Color', colTr, 'LineWidth', 1.6);
hL = plot(ax, nan, nan, '.',  'Color', colLC, 'MarkerSize', 8);

plot(ax, E.C0_vals, Mmain,  '-',  'Color', colEq, 'LineWidth', 2.0);
plot(ax, E.C0_vals, Mextra, '--', 'Color', colEq, 'LineWidth', 1.6);

plot(ax, S.C0_values, S.Mw_vals, '-', 'Color', colTr, 'LineWidth', 2.4);

plot(ax, S.C0_values(lc), S.Mw_min(lc), '.', 'Color', colLC, 'MarkerSize', 8);
plot(ax, S.C0_values(lc), S.Mw_max(lc), '.', 'Color', colLC, 'MarkerSize', 8);

if isfinite(C0H)
    xline(ax, C0H, '--', 'Color', colTr, 'LineWidth', 1.6);
end

xlim(ax, xr);  ylim(ax, yr);  grid(ax, 'on');  box(ax, 'on');
xlabel(ax, 'C_0');  ylabel(ax, 'M_w');
title(ax, 'BIFURCATION DIAGRAM');
legend(ax, [hC hH hT hB hL], ...
       {'M_W^{CONS}', 'HYSTERESIS', 'M_W^{TRAJ}', 'BIFURCATION SWITCH', 'LC AMPLITUDE'}, ...
       'Location', 'northwest');
set(ax, 'FontSize', 11);

if isfinite(C0H)
    text(ax, C0H + 0.15, 0.22*yr(2), 'SUPERCRITICAL HOPF', ...
         'EdgeColor', 'k', 'BackgroundColor', 'w', 'Margin', 3, 'FontSize', 10);
    quiver(ax, C0H + 0.15, 0.30*yr(2), 0.8, 0, 0, 'Color', 'k', ...
           'LineWidth', 1.2, 'MaxHeadSize', 0.6, 'HandleVisibility', 'off');
end

%% Export
if ~isempty(out)
    try
        exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
        exportgraphics(fig, [out '.png'], 'Resolution', 300);
    catch
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, out, '-dpdf', '-painters');  print(fig, out, '-dpng', '-r300');
    end
    fprintf('Saved %s.pdf and %s.png\n', out, out);
end

%% Functions

function f = make_formulas(P)
    a=P.alpha; r=P.rho; om=P.omega; sg=P.sigma; be=P.beta; mu=P.mu;
    la=P.lambda; ga=P.gamma; ta=P.tau; de=P.delta; k1=P.k1;

    f.S  = @(W) (ga*W + la*W.^2) ./ (2*(mu + k1*W));
    X    = @(W) (4*be^3*f.S(W).^4) ./ (27*sg*(mu + k1*W).^2);
    up   = @(W) ((mu+k1*W)./(2*sg)) .* (1 + sqrt(1+X(W))) .* f.S(W);
    um   = @(W) ((mu+k1*W)./(2*sg)) .* (1 - sqrt(1+X(W))) .* f.S(W);
    f.T  = @(W) nthroot(up(W),3) + nthroot(um(W),3);

    A    = @(W) de*(a + ta*f.S(W) + r*f.T(W)) + ta*(om*f.T(W) + 3*la*W.^2);
    B    = @(W) 4*de*ta*(a + r*f.T(W)) .* (om*f.T(W) + 3*la*W.^2);
    V2   = @(W) (A(W)./(2*ta*(a + r*f.T(W)))) .* (1 - sqrt(1 - B(W)./A(W).^2));
    f.V  = @(W) sqrt(max(0, real(V2(W))));
    f.q  = @(W) ta*f.V(W).^2/de;

    f.mass = @(W) f.V(W) + P.nT*f.T(W) + P.n1*W + P.n2*f.S(W) ...
             + ((14*f.q(W) - 12*f.q(W).^2) ./ (1 - f.q(W)).^2) .* f.S(W);
end

function Wr = find_equilibria(C, f, nScan)
    fW = @(W) f.mass(W) - C;
    Wg = linspace(1e-10, C/6, nScan);
    Fg = fW(Wg);
    ok = isfinite(Fg) & imag(Fg) == 0;
    Fg = real(Fg);
    idx = find(ok(1:end-1) & ok(2:end) & Fg(1:end-1).*Fg(2:end) < 0);
    Wr = [];
    for r = 1:numel(idx)
        try
            w = fzero(@(x) real(fW(x)), [Wg(idx(r)), Wg(idx(r)+1)]);
            if isfinite(w) && w >= 0 && w <= C/6 && ...
               (isempty(Wr) || all(abs(Wr - w) > 1e-9*max(1,w)))
                Wr(end+1,1) = w;
            end
        catch
        end
    end
    Wr = sort(Wr);
end

function Z = build_eq(W, f, N)
    S = f.S(W);  q = f.q(W);
    Z = [f.T(W); W; S; S*q.^(1:N-1).'];
end

function [ev, resAbs, resRel] = stability(Zeq, C, P)
    rhs = @(Z) F_ode(Z, C, P.n1, P.n2, P.N, P.alpha, P.sigma, P.rho, P.omega, ...
                     P.beta, P.mu, P.lambda, P.gamma, P.tau, P.delta, P.k1);
    r0 = rhs(Zeq);
    resAbs = norm(r0, inf);
    resRel = resAbs / norm(Zeq, inf);

    nz = numel(Zeq);
    J  = zeros(nz);
    for j = 1:nz
        h  = eps^(1/3) * max(abs(Zeq(j)), 1e-10);
        Zp = Zeq;  Zp(j) = Zp(j) + h;
        Zm = Zeq;  Zm(j) = Zm(j) - h;
        J(:,j) = (rhs(Zp) - rhs(Zm)) / (2*h);
    end
    ev = eig(J);
end

function Y = F_ode(Z, M, n1, n2, N, alpha, sigma, rho, omega, ...
                   beta, mu, lambda, gamma, tau, delta, k1)
    sizes_red = [2, n1, n2, n2 + 2*(1:N-1)];
    V = M - sizes_red*Z;
    Y = zeros(N+2,1);

    Y(1) = alpha*V^2 + rho*V^2*Z(1) - omega*Z(1) ...
         - n1*(beta*Z(3)^2*Z(1) + sigma*Z(1)^3) ...
         + delta*sum(Z(4:end)) + 3*gamma*Z(2);

    Y(2) = 2*mu*Z(3) + 2*k1*Z(2)*Z(3) - gamma*Z(2) - lambda*Z(2)^2;

    Y(3) = sigma*Z(1)^3 + beta*Z(3)^2*Z(1) - mu*Z(3) - k1*Z(2)*Z(3) ...
         - tau*V^2*Z(3) + delta*Z(4);

    for i = 4:N+1
        Y(i) = tau*V^2*Z(i-1) - delta*Z(i) - (tau*V^2*Z(i) - delta*Z(i+1));
    end

    Y(N+2) = tau*V^2*Z(N+1) - delta*Z(N+2);
end
