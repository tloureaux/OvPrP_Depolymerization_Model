clear; clc;
warning('off', 'MATLAB:ode15s:IntegrationTolNotMet');

%% Settings
dataFile   = 'SLS Data O1.xlsx';
C0_list    = [8 6 4 2 1 0.5 0.41];
fit_curves = [5 6 7];                % 1, 0.5, 0.41 uM

T_fit       = 200;       % fit window end
t_skip      = 2;         % drop the temperature-jump transient
bin_w       = 2;         % median bins (robust to spikes)
os_window   = [2 80];    % dip-then-bump window at low C0
w_os        = 5;         % weight multiplier inside os_window
plateau_win = [150 200]; % plateau for the shape features
smooth_win  = 3;         % moving average on the model before measuring shape

% Starting point: UNSCALED values, i.e. before multiplying by s
P0 = struct('alpha',1e-2, 'rho',0.7, 'omega',0.1, 'sigma',1e-4, 'beta',150, ...
            'mu',0.01, 'lambda',230, ...
            'gamma1',5, 'tau1',0.1, 'delta1',0.1, 'k1',10, ...       % stage 1
            'gamma2',0.8, 'tau2',0.08, 'delta2',1.44, 'k2',25, ...   % stage 2
            's',2.22);

fit_names = {'omega', 'mu', 'beta', 'gamma2', 'k2'};
rate_fac  = 10;          % bounds [P0/rate_fac, P0*rate_fac]
s_bounds  = [1 20];
enforce_heating = false; % true: gamma2 >= gamma1, tau2 >= tau1, delta2 >= delta1, k2 >= k1
n_starts  = 3;
spread    = log(3);      % multistart perturbation, up to x3 or /3 per parameter

N = 100;  M0 = 100;  T1 = 300;  dt_fine = 0.05;
odeopts = odeset('RelTol', 1e-7, 'AbsTol', 1e-10);

%% Data
raw = readmatrix(dataFile);
nC  = numel(C0_list);
data = struct('C0', {}, 't', {}, 'y', {});
for j = 1:nC
    t = raw(:, 2*j-1);  y = raw(:, 2*j);
    ok = ~isnan(t) & ~isnan(y);
    data(j).C0 = C0_list(j);  data(j).t = t(ok);  data(j).y = y(ok);
end

% Bin all curves once
binmed = @(t, v, edges) accumarray(discretize(t, edges), v, ...
                                   [numel(edges)-1, 1], @median, NaN);
allc = struct('j', {}, 'C0', {}, 'edges', {}, 'keep', {}, 'tb', {}, 'yb', {}, ...
              'w', {}, 'y0', {});
for j = 1:nC
    tmax  = min(max(data(j).t), T_fit);
    edges = t_skip:bin_w:tmax;
    in = data(j).t >= edges(1) & data(j).t < edges(end);
    yb = binmed(data(j).t(in), data(j).y(in), edges);
    keep = ~isnan(yb);
    tb = edges(1:end-1).' + bin_w/2;
    w  = ones(numel(tb), 1);
    w(tb >= os_window(1) & tb <= os_window(2)) = w_os;
    w  = w(keep);  w = w / sqrt(sum(w.^2));       % each curve total weight 1
    allc(j).j = j;  allc(j).C0 = data(j).C0;  allc(j).edges = edges;
    allc(j).keep = keep;  allc(j).tb = tb(keep);  allc(j).yb = yb(keep);
    allc(j).w = w;
    allc(j).y0 = median(data(j).y(data(j).t <= 1));  % initial level for shape features
end
fitc = allc(fit_curves);

%% Context
nT = 2;
ctx.N = N;  ctx.T1 = T1;  ctx.M0 = M0;  ctx.dt_fine = dt_fine;
ctx.odeopts = odeopts;
ctx.sizes = [nT, 6, 12 + nT*(0:N-1)];        % [T; W; S; E_1..E_{N-1}]
ctx.P0 = P0;  ctx.fit_names = fit_names;
ctx.fitc = fitc;
ctx.yall = vertcat(fitc.yb);
ctx.wall = vertcat(fitc.w);

stage1_names = {'alpha','rho','omega','sigma','beta','mu','lambda', ...
                'gamma1','tau1','delta1','k1'};
ctx.recompute_stage1 = any(ismember(fit_names, stage1_names));
ctx.z = [];
if ~ctx.recompute_stage1
    ctx.z = stage1(scaled_rates(P0), M0/P0.s, ctx);
end
if ctx.recompute_stage1
    fprintf('Stage-1 parameters are fitted: stage 1 is recomputed at every evaluation.\n');
end

%% Bounds and Starts
np = numel(fit_names);
x0 = zeros(np, 1);  lb = zeros(np, 1);  ub = zeros(np, 1);
for i = 1:np
    nm = fit_names{i};  v = P0.(nm);
    x0(i) = log(v);
    if strcmp(nm, 's')
        lb(i) = log(s_bounds(1));  ub(i) = log(s_bounds(2));
    else
        lb(i) = log(v/rate_fac);   ub(i) = log(v*rate_fac);
    end
end

if enforce_heating
    pairs = {'gamma2','gamma1'; 'tau2','tau1'; 'delta2','delta1'; 'k2','k1'};
    for r = 1:size(pairs, 1)
        i2 = find(strcmp(fit_names, pairs{r,1}));
        i1 = find(strcmp(fit_names, pairs{r,2}), 1);
        if ~isempty(i2) && isempty(i1)            % phase-1 value fixed
            lb(i2) = max(lb(i2), log(P0.(pairs{r,2})));
            x0(i2) = max(x0(i2), lb(i2));
            if lb(i2) > ub(i2)
                error('Heating constraint on %s is incompatible with its upper bound.', pairs{r,1});
            end
        elseif isempty(i2) && P0.(pairs{r,1}) < P0.(pairs{r,2})
            warning('%s = %.3g (fixed) < %s = %.3g: heating assumption violated.', ...
                    pairs{r,1}, P0.(pairs{r,1}), pairs{r,2}, P0.(pairs{r,2}));
        end
    end
end

rng(1);
starts = x0;
for k = 2:n_starts
    starts(:, k) = min(max(x0 + spread*(2*rand(np,1) - 1), lb), ub);
end

opts = optimoptions('lsqnonlin', 'Display', 'iter', ...
    'MaxFunctionEvaluations', 600, 'MaxIterations', 60, ...
    'FiniteDifferenceStepSize', 1e-3, ...
    'FunctionTolerance', 1e-8, 'StepTolerance', 1e-6);

resfun = @(x) residuals(x, ctx);

%% Fit
fprintf('Initial weighted RSS = %.5g\n', sum(resfun(x0).^2));
best.resnorm = Inf;
allfits = struct('x', {}, 'resnorm', {}, 'flag', {});
for k = 1:n_starts
    fprintf('\n===== Start %d / %d =====\n', k, n_starts);
    tic;
    [x, resnorm, ~, flag, ~, ~, J] = lsqnonlin(resfun, starts(:,k), lb, ub, opts);
    fprintf('Start %d: resnorm = %.5g, exitflag = %d, %.0f s\n', k, resnorm, flag, toc);
    allfits(k) = struct('x', x, 'resnorm', resnorm, 'flag', flag);
    if resnorm < best.resnorm
        best = struct('x', x, 'resnorm', resnorm, 'J', full(J));
    end
end

%% Report
Pbest = unpack(best.x, ctx);
[~, c] = residuals(best.x, ctx);
q = scaled_rates(Pbest);

fprintf('\n================ Best fit ================\n');
fprintf('weighted RMS = %.4g   (c1 = %.4g, c2 = %.4g)\n', ...
        sqrt(best.resnorm / numel(fitc)), c(1), c(2));
fprintf('\n%8s | %10s %10s %8s | %s\n', 'param', 'start', 'fitted', 'ratio', 'bound?');
for i = 1:np
    nm = fit_names{i};
    atb = '';
    if abs(best.x(i) - lb(i)) < 1e-3, atb = 'LOWER'; end
    if abs(best.x(i) - ub(i)) < 1e-3, atb = 'UPPER'; end
    fprintf('%8s | %10.4g %10.4g %8.3g | %s\n', nm, P0.(nm), Pbest.(nm), ...
            Pbest.(nm)/P0.(nm), atb);
end
fprintf('\n1/omega = %.3g min (data dip timescale ~15-20 min)\n', 1/q.omega);
fprintf('1/mu    = %.3g min (data slow tail tau1 ~25-60 min at low C0)\n', 1/q.mu);

fprintf('\nEffective rates after s-scaling:\n');
fn = {'alpha','rho','omega','sigma','beta','mu','lambda', ...
      'gamma1','tau1','delta1','k1','gamma2','tau2','delta2','k2'};
for i = 1:numel(fn), fprintf('  %-7s = %.4g\n', fn{i}, q.(fn{i})); end
heat = {'gamma','tau','delta','k'};
for i = 1:4
    a1 = q.([heat{i} '1']);  a2 = q.([heat{i} '2']);
    if a2 < a1
        fprintf('  NOTE: %s2 = %.3g < %s1 = %.3g (heating assumption violated)\n', ...
                heat{i}, a2, heat{i}, a1);
    end
end

fprintf('\nMultistart (resnorm, exitflag): ');
for k = 1:numel(allfits), fprintf('[%.4g, %d]  ', allfits(k).resnorm, allfits(k).flag); end
fprintf('\n');

JtJ = best.J.' * best.J;
fprintf('\ncond(J''J) = %.3g\n', cond(JtJ));
if rcond(JtJ) > 1e-14
    Cv = inv(JtJ);
    Rr = Cv ./ sqrt(diag(Cv) * diag(Cv).');
    fprintf('Correlations (|r| > 0.95: not separately identifiable):\n%8s', '');
    fprintf('%8s', fit_names{:}); fprintf('\n');
    for i = 1:np
        fprintf('%8s', fit_names{i}); fprintf('%8.2f', Rr(i,:)); fprintf('\n');
    end
else
    fprintf('J''J is singular: some parameters have no effect or are redundant.\n');
end

%% All curves: fit + prediction
z = ctx.z;  if ctx.recompute_stage1, z = stage1(q, M0/Pbest.s, ctx); end

fprintf('\n%6s | %10s | %8s | %21s | %21s | %21s\n', 'C0', 'role', 'RMSE', ...
        'rel_depth  data/model', 't_min      data/model', 'rel_rebnd  data/model');
sim = struct('tf', {}, 'Mwf', {});
for j = 1:nC
    tmax = max(data(j).t);
    [tf, Mwf] = stage2_fine(q, z, data(j).C0, tmax, ctx);
    sim(j).tf = tf;  sim(j).Mwf = Mwf;

    % RMSE on the binned window, unweighted, SLS units
    a = allc(j);
    in = tf >= a.edges(1) & tf < a.edges(end);
    mb = accumarray(discretize(tf(in), a.edges), Mwf(in), ...
                    [numel(a.edges)-1, 1], @mean, NaN);
    mb = mb(a.keep);
    rmse = sqrt(mean((c(1)*mb + c(2) - a.yb).^2, 'omitnan'));

    % shape features: data (binned medians) and model (smoothed), same definitions
    fd = shape_features([0; a.tb], [a.y0; a.yb], a.y0, t_skip, plateau_win);
    w0 = tf <= T_fit;
    Ms = movmean(Mwf(w0), round(smooth_win/dt_fine));
    fm = shape_features(tf(w0), Ms, Mwf(1), t_skip, plateau_win);

    if ismember(j, fit_curves), role = 'fitted'; else, role = 'prediction'; end
    fprintf('%6.2f | %10s | %8.3g | %9.3f / %-9.3f | %9.1f / %-9.1f | %9.3f / %-9.3f\n', ...
            data(j).C0, role, rmse, fd.rel_depth, fm.rel_depth, fd.t_min, fm.t_min, ...
            fd.rel_rebound, fm.rel_rebound);
end
fprintf(['A dip-then-bump needs rel_depth > 0 AND rel_rebound > 0 with t_min in ' ...
         'the 15-25 min range.\n']);

save('refit_low_C0_result.mat', 'Pbest', 'q', 'c', 'best', 'allfits', ...
     'fit_names', 'fit_curves', 'P0');
fprintf('\nSaved to refit_low_C0_result.mat\n');

%% Plots
cols = lines(nC);
figure('Name', 'low-C0 refit', 'Position', [50 50 1400 650]);
for j = 1:nC
    subplot(2, 4, j); hold on;
    patch([os_window fliplr(os_window)], [3000 3000 9000 9000], [0.9 0.9 0.9], ...
          'EdgeColor', 'none', 'FaceAlpha', 0.5);
    plot(data(j).t, data(j).y, '-', 'Color', [cols(j,:) 0.3]);
    plot(allc(j).tb, allc(j).yb, 'k.', 'MarkerSize', 6);
    plot(sim(j).tf, c(1)*sim(j).Mwf + c(2), '-', 'Color', cols(j,:)*0.7, 'LineWidth', 1.8);
    xline(T_fit, ':');
    xlim([0 300]);  ylim([3000 9000]);  grid on;
    if ismember(j, fit_curves), tag = 'fitted'; else, tag = 'prediction'; end
    title(sprintf('%.2g \\muM (%s)', data(j).C0, tag));
    xlabel('Time (min)');
end
subplot(2, 4, 8); axis off;
text(0, 0.85, sprintf('s = %.3g (fixed)', Pbest.s), 'FontSize', 12);
text(0, 0.68, sprintf('SLS = %.3g M_w + %.3g', c(1), c(2)), 'FontSize', 12);
text(0, 0.51, sprintf('fitted: %s', strjoin(fit_names, ', ')), 'FontSize', 10);
text(0, 0.36, sprintf('overshoot weight %g on [%g, %g] min', w_os, os_window), 'FontSize', 10);
text(0, 0.21, 'grey: overshoot window, dots: binned data', 'FontSize', 10);

%% Functions

function P = unpack(x, ctx)
    P = ctx.P0;
    for i = 1:numel(ctx.fit_names), P.(ctx.fit_names{i}) = exp(x(i)); end
end

function q = scaled_rates(P)
    % concentration scaling by s: 2nd-order rates x s, 3rd-order x s^2
    s = P.s;  q = P;
    q.alpha = P.alpha*s;   q.lambda = P.lambda*s;
    q.k1    = P.k1*s;      q.k2     = P.k2*s;
    q.rho   = P.rho*s^2;   q.sigma  = P.sigma*s^2;  q.beta = P.beta*s^2;
    q.tau1  = P.tau1*s^2;  q.tau2   = P.tau2*s^2;
end

function z = stage1(q, M0, ctx)
    F1 = @(t, Z) F_ode(Z, M0, 6, 12, ctx.N, q.alpha, q.sigma, q.rho, q.omega, ...
                       q.beta, q.mu, q.lambda, q.gamma1, q.tau1, q.delta1, q.k1);
    [~, Y1] = ode15s(F1, [0 ctx.T1], zeros(ctx.N+2, 1), ctx.odeopts);
    z = Y1(end, :).';  z(1:2) = 0;  z = z / (ctx.sizes * z);
end

function [tf, Mwf, ok] = stage2_fine(q, z, C0, tmax, ctx)
    F2 = @(t, Z) F_ode(Z, C0, 6, 12, ctx.N, q.alpha, q.sigma, q.rho, q.omega, ...
                       q.beta, q.mu, q.lambda, q.gamma2, q.tau2, q.delta2, q.k2);
    sol = ode15s(F2, [0 tmax], z*C0, ctx.odeopts);
    ok = sol.x(end) >= tmax*(1 - 1e-9);
    tf = (0:ctx.dt_fine:min(tmax, sol.x(end))).';
    Y  = deval(sol, tf.');
    Mwf = ((C0 - ctx.sizes*Y + (ctx.sizes.^2)*Y) / C0).';
end

function [r, c] = residuals(x, ctx)
    nres = numel(ctx.yall);
    c = [NaN; NaN];
    try
        P = unpack(x, ctx);
        q = scaled_rates(P);
        if ctx.recompute_stage1, z = stage1(q, ctx.M0/P.s, ctx); else, z = ctx.z; end

        Mwb = cell(numel(ctx.fitc), 1);
        for m = 1:numel(ctx.fitc)
            f = ctx.fitc(m);
            [tf, Mwf, ok] = stage2_fine(q, z, f.C0, f.edges(end), ctx);
            if ~ok || any(~isfinite(Mwf)), r = 1e5*ones(nres,1); return; end
            in = tf >= f.edges(1) & tf < f.edges(end);
            mb = accumarray(discretize(tf(in), f.edges), Mwf(in), ...
                            [numel(f.edges)-1, 1], @mean, NaN);
            Mwb{m} = mb(f.keep);
        end
        Mall = vertcat(Mwb{:});
        if any(isnan(Mall)), r = 1e5*ones(nres,1); return; end

        A = [Mall, ones(nres, 1)];
        c = (A .* ctx.wall) \ (ctx.yall .* ctx.wall);
        r = (A*c - ctx.yall) .* ctx.wall;
    catch
        r = 1e5*ones(nres, 1);
    end
end

% same definitions as global_sampling_low_C0.m
function f = shape_features(t, y, y0, t_skip, pw)
    % same definitions as overshoot_map_and_spectrum.m
    f = struct('plateau', NaN, 'rel_depth', NaN, 't_min', NaN, ...
               'rel_rebound', NaN, 't_max', NaN);
    if all(isnan(y)), return; end
    pl = mean(y(t >= pw(1) & t <= pw(2)), 'omitnan');
    drop = y0 - pl;
    if ~isfinite(drop) || abs(drop) < eps, return; end
    idx = find(t >= t_skip & t < pw(1));
    [ymin, im] = min(y(idx));
    tmin = t(idx(im));
    after = idx(t(idx) > tmin);
    if isempty(after), ymax = ymin; tmax = tmin;
    else, [ymax, ia] = max(y(after)); tmax = t(after(ia));
    end
    f.plateau = pl;
    f.rel_depth   = (pl - ymin) / drop;
    f.t_min       = tmin;
    f.rel_rebound = (ymax - pl) / drop;
    f.t_max       = tmax;
end
