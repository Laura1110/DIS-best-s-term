%% fig_legendre.m  --  Figures 2 and 3: error of the best s-term approximation, Legendre basis
% Test functions on [-1,1]^d (see TEST_FUNCTIONS):
%   f_1 (holomorphic, Figure 2) and f_2 (finite smoothness, Figure 3).
% For every d, the best s-term approximation f_s is computed with the DIS algorithm and
% its relative error
%   err(s) = ||f - f_s||_{L^2} / ||f||_{L^2}
% is estimated by Monte Carlo with K uniform random points. The decay is compared with
%   - an algebraic least-squares fit  log err = -r log s + b,
%   - the algebraic reference rate s^(-3/2) (Theorem 3.4 for f_1, Stechkin's lemma for f_2),
%   - for f_2 also s^(-5.5), the asymptotic rate for fixed d,
%   - for f_1 the exponential bound of Theorem 3.3, plotted against s^(1/d).
% Output (in figures/):
%   error_alg_<f>.pdf  error curves for d = 4, 16, 64 with algebraic fits
%   error_exp_<f>.pdf  (f_1 only) error against s^(1/d) with the bound of Theorem 3.3
%   rate_vs_d_<f>.pdf  fitted algebraic rate as a function of d
% Computed error curves are stored in results/ and reused (set recompute = true to redo).
clear; close all;
root = setup_paths();

d_curves  = [4 16 64];       % dimensions of the error curves
d_scan    = [2 3 4 6 8 12 16 24 32 48 64 128];   % dimensions of the rate plot
s         = 10000;           % largest sparsity
K         = 10000;           % number of Monte Carlo points
N         = 1000;            % number of one-dimensional coefficients
p_al      = 1/2;             % Stechkin's lemma with p = 1/2 gives the reference rate s^(-3/2)
blk       = 500;             % block size for the error evaluation (memory K x blk)
err_floor = 1e-14;           % error curves end at the round-off plateau
s_fit_min = 100;             % the rates are fitted on [s_fit_min, start of the plateau]
fit_shift = 0.1;             % fitted lines are shifted down by this factor for readability
recompute = false;
fig_w = 8;  fig_h = 7.5;  fs = 9;                % figure size [cm], font size [pt]
col  = [0 114 178; 213 94 0; 0 158 115] / 255;
gray = [0.35 0.35 0.35];

for fun = {'f1', 'f2'}
    S = setting_info(fun{1});

    %% error curves for a few d
    datafile = fullfile(root, 'results', sprintf('error_%s.mat', S.name));
    if recompute || ~isfile(datafile)
        rng(1);
        res = struct('d', num2cell(d_curves));
        for k = 1:numel(d_curves)
            fprintf('%s: error curve, d = %d\n', S.name, d_curves(k));
            [res(k).n, res(k).err, res(k).logc2] = error_curve(S, d_curves(k), s, K, N, blk);
        end
        save(datafile, 'res');
    else
        load(datafile, 'res');
    end
    for k = 1:numel(res)
        F = fit_rates(res(k).n, res(k).err, res(k).d, s_fit_min, err_floor);
        res(k).n_end = F.n_end;  res(k).p_alg = F.p_alg;  res(k).p_exp = F.p_exp;
        if S.holo                                   % bound of Theorem 3.3 on s = 1..n_end
            res(k).s_th = unique(round(logspace(0, log10(F.n_end), 60)));
            [logB, r_th] = thm33_bound(S.name, res(k).d, res(k).s_th);
            res(k).logthm = logB - res(k).logc2;    % relative error: divide by ||f|| = ||c||_2
            res(k).r_th   = r_th(end);
        end
    end

    % algebraic plot: all d in one plot
    fig = figure('Units', 'centimeters', 'Position', [2 2 fig_w fig_h], 'Color', 'w');
    ax = nexttile(tiledlayout(fig, 1, 1, 'Padding', 'compact'));  hold(ax, 'on');
    hd = gobjects(1, numel(res));
    for k = 1:numel(res)
        J  = 1:res(k).n_end;
        nf = res(k).n(res(k).n >= s_fit_min & res(k).n <= res(k).n_end);
        hd(k) = plot(ax, res(k).n(J), res(k).err(J), '-', 'Color', col(k, :), 'LineWidth', 1.4, ...
                     'DisplayName', sprintf('$d=%d$: fit $s^{%.2f}$', res(k).d, res(k).p_alg(1)));
        plot(ax, nf, fit_shift * exp(polyval(res(k).p_alg, log(nf))), ':', 'Color', col(k, :), ...
             'LineWidth', 1.8, 'HandleVisibility', 'off');
    end
    rate_th = 1/2 - 1/p_al;
    s_ref   = 10;
    c_ref   = 2 * max(arrayfun(@(r) r.err(min(s_ref, r.n_end)), res)) / s_ref^rate_th;
    s_line  = [s_ref, max([res.n_end])];
    hf = plot(ax, NaN, NaN, ':', 'Color', gray, 'LineWidth', 1.8, 'DisplayName', 'fit');
    ht = plot(ax, s_line, c_ref * s_line.^rate_th, '--', 'Color', 'k', 'LineWidth', 1.6, ...
              'DisplayName', sprintf('$s^{%g}$', rate_th));
    if isfinite(S.r_fast)                           % rate for fixed d, below the smallest d
        sf  = [s_ref, res(1).n_end];
        c_f = 0.3 * res(1).err(s_ref) / s_ref^(-S.r_fast);
        ht(2) = plot(ax, sf, c_f * sf.^(-S.r_fast), '-.', 'Color', 'k', 'LineWidth', 1.4, ...
                     'DisplayName', sprintf('$s^{-%g}$', S.r_fast));
    end
    hold(ax, 'off');
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', fs, 'Box', 'on', ...
            'XGrid', 'on', 'YGrid', 'on', 'XTick', 10.^(0:5));
    xlim(ax, [1, max([res.n_end])]);
    ylim(ax, [0.3 * min(arrayfun(@(r) r.err(r.n_end), res)), 2]);
    xlabel(ax, 'sparsity $s$');  ylabel(ax, 'relative $L^2$ error');
    legend(ax, [hd hf ht], 'Location', 'northoutside', 'NumColumns', 2, 'Box', 'off');
    exportgraphics(fig, fullfile(root, 'figures', sprintf('error_alg_%s.pdf', S.name)), 'ContentType', 'vector');

    % exponential plot: one panel per d, error against s^(1/d)
    if S.holo
        fig = figure('Units', 'centimeters', 'Position', [2 10 17 7.5], 'Color', 'w');
        tl = tiledlayout(fig, 1, numel(res), 'TileSpacing', 'compact', 'Padding', 'compact');
        for k = 1:numel(res)
            d  = res(k).d;
            J  = 1:res(k).n_end;
            nf = res(k).n(res(k).n >= s_fit_min & res(k).n <= res(k).n_end);
            thm = exp(max(res(k).logthm, log(realmin)));            % avoid underflow
            ax = nexttile(tl);  hold(ax, 'on');
            plot(ax, res(k).n(J).^(1/d), res(k).err(J), '-', 'Color', col(k, :), 'LineWidth', 1.4, ...
                 'DisplayName', 'DIS');
            plot(ax, nf.^(1/d), fit_shift * exp(polyval(res(k).p_exp, nf.^(1/d))), ':', ...
                 'Color', col(k, :), 'LineWidth', 1.8, ...
                 'DisplayName', sprintf('fit: $r_{\\exp}=%.2f$', -res(k).p_exp(1)));
            plot(ax, res(k).s_th.^(1/d), thm, '--', 'Color', gray, 'LineWidth', 1.6, ...
                 'DisplayName', sprintf('Thm.~3.3: $r_{\\mathrm{th},\\exp}=%.2f$', res(k).r_th));
            hold(ax, 'off');
            set(ax, 'YScale', 'log', 'FontSize', fs, 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on');
            xlim(ax, [1, res(k).n_end^(1/d)]);
            ylim(ax, [0.3 * min(res(k).err(J(end)), min(thm)), 2 * max(1, max(thm))]);
            xlabel(ax, '$s^{1/d}$');
            if k == 1, ylabel(ax, 'relative $L^2$ error'); end
            legend(ax, 'Location', 'northoutside', 'NumColumns', 1, 'Box', 'off');
        end
        exportgraphics(fig, fullfile(root, 'figures', sprintf('error_exp_%s.pdf', S.name)), 'ContentType', 'vector');
    end

    %% fitted algebraic rate as a function of d
    scanfile = fullfile(root, 'results', sprintf('rate_vs_d_%s.mat', S.name));
    if recompute || ~isfile(scanfile)
        rng(1);
        r_fit = NaN(1, numel(d_scan));
        for k = 1:numel(d_scan)
            fprintf('%s: rate, d = %d\n', S.name, d_scan(k));
            [n, err] = error_curve(S, d_scan(k), s, K, N, blk);
            F = fit_rates(n, err, d_scan(k), s_fit_min, err_floor);
            r_fit(k) = -F.p_alg(1);
        end
        save(scanfile, 'r_fit', 'd_scan');
    else
        load(scanfile, 'r_fit');
    end
    fig = figure('Units', 'centimeters', 'Position', [2 2 fig_w fig_h], 'Color', 'w');
    ax = nexttile(tiledlayout(fig, 1, 1, 'Padding', 'compact'));  hold(ax, 'on');
    plot(ax, d_scan, r_fit, '-o', 'Color', col(1, :), 'MarkerFaceColor', col(1, :), ...
         'MarkerSize', 4, 'LineWidth', 1.4, 'DisplayName', 'least-squares fit');
    yline(ax, 1/p_al - 1/2, '--', 'Color', gray, 'LineWidth', 1.6, 'DisplayName', 'theory: $r=1.5$');
    hold(ax, 'off');
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', fs, 'Box', 'on', ...
            'XGrid', 'on', 'YGrid', 'on', 'XTick', [1 2 4 8 16 32 64 128]);
    xlim(ax, [min(d_scan), max(d_scan)]);
    xlabel(ax, 'dimension $d$');  ylabel(ax, 'algebraic rate $r$ in $s^{-r}$');
    legend(ax, 'Location', 'northoutside', 'NumColumns', 2, 'Box', 'off');
    exportgraphics(fig, fullfile(root, 'figures', sprintf('rate_vs_d_%s.pdf', S.name)), 'ContentType', 'vector');
end


%% ------------------------------------------------------------------------
function S = setting_info(name)
% decay: model for the threshold search in OPTIMIZE_EPSILON, q: its reduction factor,
% holo: holomorphic (bound of Theorem 3.3 available), r_fast: rate for fixed d (or NaN).
    switch name
        case 'f1', S = struct('name', name, 'decay', 'exp',  'q', 0.5, 'holo', true,  'r_fast', NaN);
        case 'f2', S = struct('name', name, 'decay', 'poly', 'q', 0.7, 'holo', false, 'r_fast', 5.5);
    end
end

function [n, err, logc2] = error_curve(S, d, s, K, N, blk)
% Best s-term approximation by DIS and Monte Carlo estimate of the relative L^2 error
% of the best n-term approximation for n = 1, ..., min(s, #coefficients).
% logc2 = log ||f||_{L^2} = log ||c||_2 (exact, from the product structure).
    [C, C_abs, Ci_max, csec, order] = get_1d_coeff('legendre', S.name, d, N);
    [~, Lambda, f_coeffs] = optimize_epsilon(C_abs, C, Ci_max, csec, s, S.decay, S.q);
    Lambda(order, :) = Lambda;                     % back to the original order of the variables
    n_max = min(numel(f_coeffs), s);
    Lambda = Lambda(:, 1:n_max);
    f_coeffs = f_coeffs(1:n_max);
    logc2 = sum(log(sum(C.^2, 2))) / 2;

    X = 2 * rand(K, d) - 1;                        % uniform random points in [-1,1]^d
    G = zeros(K, d);
    for j = 1:d
        G(:, j) = test_functions(S.name, j, X(:, j));
    end
    b = prod(G, 2) / sqrt(K);
    r = -b;                                        % residual of the n-term approximation
    err = zeros(1, n_max);
    for j0 = 1:blk:n_max                           % add blk terms at a time
        J = j0:min(j0 + blk - 1, n_max);
        A = legendre_matrix(Lambda(:, J), X);
        Rk = r + cumsum(A .* reshape(f_coeffs(J), 1, []), 2);
        err(J) = sqrt(sum(Rk.^2, 1)) / norm(b);
        r = Rk(:, end);
    end
    n = 1:n_max;
end

function F = fit_rates(n, err, d, s_fit_min, err_floor)
% Least-squares fits of log(err) on [s_lo, n_end]:
%   algebraic:   log err = p_alg(1) log n + p_alg(2)
%   exponential: log err = p_exp(1) n^(1/d) + p_exp(2)
% n_end is the last point above the round-off plateau: if err decreases by less than
% a factor 2 on [n_max/2, n_max], the plateau is reached and the threshold is
% 3*err(n_max), otherwise err_floor.
    thr = err_floor;
    if err(end) > 0.5 * err(ceil(end/2))
        thr = max(thr, 3 * err(end));
    end
    F.n_end = n(find(err >= thr, 1, 'last'));
    s_lo = min(s_fit_min, max(1, floor(F.n_end / 10)));
    m = n >= s_lo & n <= F.n_end;
    F.p_alg = [NaN NaN];  F.p_exp = [NaN NaN];
    if nnz(m) < 10, return, end
    F.p_alg = polyfit(log(n(m)), log(err(m)), 1);
    F.p_exp = polyfit(n(m).^(1/d), log(err(m)), 1);
end

function [logB, r_th] = thm33_bound(name, d, s_vals)
% Logarithm of the bound of Theorem 3.3 (with p = 2),
%   ||f||_{L^inf(E_rho)} C(eps)^(1/2) s^(1/2) exp(-r_th s^(1/d)),
%   r_th = (d! prod_i log(rho_i) / (1 + eps))^(1/d),
% minimised for every s over the ellipse parameters rho (exactly) and eps (numerically).
% With l_i = log(rho_i) and a = (s d! / (1 + eps))^(1/d) the problem is convex in l, and the
% minimiser satisfies l_i g_i'(l_i) = lambda = a geomean(l) / d for all i.
% r_th(m) is the rate at the optimum for s = s_vals(m).
    i = (1:d).';
    switch name
        case 'f1'   % max over the ellipse of |1/(z + 1 + delta)| = 1/(1 + delta - cosh(l))
            delta = i.^2;
            g    = @(l) sum(0.5*log(2*delta + delta.^2) - log(1 + delta - cosh(l)));
            h    = @(l) l .* sinh(l) ./ (1 + delta - cosh(l));
            lmax = acosh(1 + delta);               % rho_i < 1 + delta + sqrt(2 delta + delta^2)
        otherwise
            error('thm33_bound: no holomorphy data for %s.', name);
    end
    logdf = gammaln(d + 1);
    logB  = zeros(size(s_vals));
    r_th  = zeros(size(s_vals));
    for m = 1:numel(s_vals)
        obj = @(t) thm33_objective(exp(t), s_vals(m), d, logdf, g, h, lmax);
        [t_opt, logB(m)] = fminbnd(obj, log(1e-4), log(1e4));
        [~, r_th(m)] = thm33_objective(exp(t_opt), s_vals(m), d, logdf, g, h, lmax);
    end
end

function [val, r_th] = thm33_objective(e, s, d, logdf, g, h, lmax)
% log of the bound for fixed eps = e and the optimal rho.
    logC = log(exp(2) * (2*exp(1) + 2*exp(1)/e) / ((exp(1) - 1) * (1 + e)));   % C(eps) of Theorem 3.3
    a = exp((log(s) + logdf - log(1 + e)) / d);
    l = optimal_l(h, lmax, a, d);
    r_th = exp((logdf - log(1 + e)) / d + mean(log(l)));
    val = g(l) + 0.5*logC + 0.5*log(s) - a * exp(mean(log(l)));
end

function l = optimal_l(h, lmax, a, d)
% Optimal l = log(rho): bisection for the Lagrange multiplier lambda (in log scale).
    lo = -60;  hi = 60;
    for it = 1:60
        mid = (lo + hi) / 2;
        l = l_of_lambda(h, lmax, exp(mid));
        if mid < log(a * exp(mean(log(l))) / d), lo = mid; else, hi = mid; end
    end
    l = l_of_lambda(h, lmax, exp((lo + hi) / 2));
end

function l = l_of_lambda(h, lmax, lambda)
% Solves h_i(l_i) = lambda for every i by bisection (h_i is increasing on (0, lmax_i)).
    lo = zeros(size(lmax));  hi = lmax;
    for it = 1:60
        mid = (lo + hi) / 2;
        up = h(mid) < lambda;
        lo(up) = mid(up);  hi(~up) = mid(~up);
    end
    l = (lo + hi) / 2;
end
