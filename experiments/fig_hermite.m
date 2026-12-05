%% fig_hermite.m  --  Figures 4 and 5: ridge functions in the Hermite basis
% Test functions f(x) = g(a'x) on R^d with the standard Gaussian measure (see TEST_FUNCTIONS):
%   f_3: g(t) = exp(-0.05 t^2)  (Figure 4),   f_4: g(t) = |t|^3  (Figure 5),
% each for the two directions a_i ~ 2^(-i) and a_i ~ i^(-2), normalized to ||a||_2 = 1.
% For several d and for d = infinity, the plots show the relative error of the best
% s-term approximation and its local rate
%   r(s) = -d log(err) / d log(s),
% computed by least-squares fits of log(err) against log(s) on windows of w decades.
% Dashed lines: f_3: rate 1/2 guaranteed by Theorem 4.6 for a_i ~ i^(-2);
%               f_4: plateaus (2 alpha - 1)/(d + 1) of Theorem 4.5(b), alpha = 9/4.
%
% Error: since the Hermite polynomials are orthonormal, the error is computed exactly
% by Parseval's identity,
%   err(s)^2 = (||g||^2 - sum_{k <= s} c_(k)^2) / ||g||^2,  ||f||^2 = ||g||^2 = sum_n c~_n^2,
% where c_(k) is the k-th largest coefficient. In double precision this is reliable
% down to about 1e-6 (f_3) and 1e-5 (f_4, limited by the accuracy of the 1D transform).
%
% d = infinity: a is normalized as an infinite sequence and truncated to D variables,
% tau = ||(a_1, ..., a_D)||_2 < 1. The coefficients of f that only involve x_1, ..., x_D
% are the coefficients of the ridge function g_tau((a/tau)'x) with the 1D coefficients
% tau^n c~_n (Mehler's formula), so the ridge DIS algorithm is applied to them. D is
% doubled until K_g |a_{D+1}| < c_(s), K_g = sup_n sqrt(n) |c~_n|. Then no coefficient
% involving a variable beyond D belongs to the best s-term approximation.
%   -> figures/local_rates_<f>.pdf
clear; close all;
root = setup_paths();

d_comp    = [1 2 3 4 6 8 16];   % computed dimensions (besides d = infinity)
d_show    = [2 3 4 8 16 Inf];   % plotted dimensions
s         = 5e4;                % largest sparsity (memory: D x s indices)
D_max     = 2^13;               % d = infinity: largest truncation dimension
w         = 0.5;                % window width of the local rate in decades
recompute = false;
fig_w = 16;  fig_h = 15;  fs = 9;                % figure size [cm], font size [pt]
pal = [230 159 0; 86 180 233; 0 158 115; 204 121 167; 213 94 0; 0 0 0] / 255;   % colours of d_show

for fun = {'f3', 'f4'}
    G = function_info(fun{1});
    directions = {direction_info('2^(-i)', G), direction_info('i^(-2)', G)};

    %% error curves (Parseval)
    datafile = fullfile(root, 'results', sprintf('local_rates_%s.mat', G.name));
    if recompute || ~isfile(datafile)
        c1d = get_1d_coeff('hermite', G.name, 1, G.N);
        nrm2 = sum(c1d.^2);                                     % ||g||^2 = ||f||^2
        Kg = max(sqrt(1:numel(c1d)-1) .* abs(c1d(2:end)));
        res = struct('err', {}, 'D_inf', {});
        for v = 1:2
            A = directions{v};
            for k = 1:numel(d_comp)
                fprintf('%s, a_i ~ %s, d = %d\n', G.name, A.name, d_comp(k));
                res(v).err{k} = parseval_error(c1d, nrm2, A.unit(d_comp(k)), s, G);
            end
            D = 16;                                             % d = infinity
            while true
                fprintf('%s, a_i ~ %s, d = inf, D = %d\n', G.name, A.name, D);
                a   = A.seq(1:D).' / A.norm_inf;                % normalized as infinite sequence
                tau = norm(a);
                [err, c_s] = parseval_error(c1d .* tau.^(0:numel(c1d)-1), nrm2, a / tau, s, G);
                if Kg * A.seq(D + 1) / A.norm_inf < c_s, break, end
                if 2 * D > D_max
                    warning('%s, a_i ~ %s: D_max reached, the result for d = inf is not exact.', G.name, A.name);
                    break
                end
                D = 2 * D;
            end
            res(v).err{numel(d_comp) + 1} = err;
            res(v).D_inf = D;
            fprintf('   d = inf: D = %d variables\n', D);
        end
        save(datafile, 'res', 'd_comp', 's');
    else
        load(datafile, 'res');
    end

    %% plot: error (left) and local rate (right), one row per direction
    fig = figure('Units', 'centimeters', 'Position', [2 2 fig_w fig_h], 'Color', 'w');
    tl  = tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
    d_all = [d_comp Inf];
    for v = 1:2
        A = directions{v};
        ax1 = nexttile(tl);  hold(ax1, 'on');
        ax2 = nexttile(tl);  hold(ax2, 'on');
        for k = find(ismember(d_all, d_show))
            dk    = d_all(k);
            err   = res(v).err{k};
            n_end = find(err >= G.err_min, 1, 'last');
            if isempty(n_end) || n_end < 30, continue, end      % too few points for a local rate
            c = pal(d_show == dk, :);
            if isinf(dk), lw = 2.0;  lab = '$d=\infty$'; else, lw = 1.3;  lab = sprintf('$d=%d$', dk); end
            idx = unique(round(logspace(0, log10(n_end), 300)));
            plot(ax1, idx, err(idx), '-', 'Color', c, 'LineWidth', lw, 'DisplayName', lab);
            [sc, r] = local_rate(err, n_end, w);
            plot(ax2, sc, r, '-', 'Color', c, 'LineWidth', lw, 'DisplayName', lab);
            if strcmp(G.decay, 'poly') && ~isinf(dk)            % plateau of Theorem 4.5(b)
                plot(ax2, [10 s], (2*G.alpha - 1) / (dk + 1) * [1 1], '--', 'Color', c, ...
                     'LineWidth', 0.9, 'HandleVisibility', 'off');
            end
        end
        if strcmp(G.decay, 'poly')
            plot(ax2, NaN, NaN, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.9, ...
                 'DisplayName', 'Thm.~4.5(b): $(2\alpha-1)/(d+1)$');
        elseif isfinite(A.r_thm46)
            plot(ax2, [10 s], A.r_thm46 * [1 1], '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2, ...
                 'DisplayName', sprintf('Thm.~4.6: $r=%g$', A.r_thm46));
        end
        hold(ax1, 'off');  hold(ax2, 'off');
        set(ax1, 'XScale', 'log', 'YScale', 'log', 'FontSize', fs, 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on');
        set(ax2, 'XScale', 'log', 'FontSize', fs, 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', 'YMinorGrid', 'on');
        xlim(ax1, [1 s]);  xlim(ax2, [10 s]);
        yl = ylim(ax2);
        if isfinite(A.r_thm46) && strcmp(G.decay, 'exp'), yl(1) = min(yl(1), A.r_thm46 - 0.2); end
        ylim(ax2, [floor(10*yl(1))/10, ceil(10*yl(2))/10]);
        title(ax1, ['error, ' A.label]);  title(ax2, ['local rate, ' A.label]);
        xlabel(ax1, 'sparsity $s$');  ylabel(ax1, 'relative $L^2$ error');
        xlabel(ax2, 'sparsity $s$');  ylabel(ax2, '$r(s) = -\mathrm{d}\log\sigma_s/\mathrm{d}\log s$');
        e_lo = floor(log10(G.err_min));
        set(ax1, 'XTick', 10.^(0:floor(log10(s))), 'XMinorTick', 'on', 'YTick', 10.^(e_lo:max(1, ceil(-e_lo/6)):0));
        set(ax2, 'XTick', 10.^(1:floor(log10(s))), 'XMinorTick', 'on');
    end
    lgd = legend(ax2, 'NumColumns', 4, 'Box', 'off');
    lgd.Layout.Tile = 'south';
    exportgraphics(fig, fullfile(root, 'figures', sprintf('local_rates_%s.pdf', G.name)), 'ContentType', 'vector');
end


%% ------------------------------------------------------------------------
function G = function_info(name)
% N: number of Gauss-Hermite nodes of the 1D transform, decay and q: model and reduction
% factor of the threshold search, err_min: curves end at this error, alpha: |c~_n| ~ n^(-alpha) (f_4 only).
    switch name
        case 'f3', G = struct('name', name, 'N', 200,  'decay', 'exp',  'q', 0.5, 'err_min', 1e-6, 'alpha', NaN);
        case 'f4', G = struct('name', name, 'N', 2000, 'decay', 'poly', 'q', 0.7, 'err_min', 1e-5, 'alpha', 9/4);
    end
end

function A = direction_info(name, G)
% Ridge direction: seq(i) unnormalized entries, norm_inf the l^2 norm of the infinite
% sequence, unit(d) the first d entries normalized to ||a||_2 = 1, r_thm46 the rate
% guaranteed by Theorem 4.6 for f_3 (Inf: faster than any algebraic rate).
    switch name
        case '2^(-i)', A.seq = @(i) 2.^-i;  A.norm_inf = sqrt(1/3);     A.r_thm46 = Inf;
        case 'i^(-2)', A.seq = @(i) i.^-2;  A.norm_inf = sqrt(pi^4/90); A.r_thm46 = 1/2;
    end
    if ~strcmp(G.decay, 'exp'), A.r_thm46 = Inf; end
    A.name  = name;
    A.label = sprintf('$a_i \\sim %s$', regexprep(name, '\^\((.*)\)', '^{$1}'));
    A.unit  = @(d) A.seq(1:d).' / norm(A.seq(1:d));
end

function [err, c_s] = parseval_error(c1d, nrm2, a, s, G)
% Relative L^2 error of the best n-term approximation of g(a'x), n = 1, ..., min(s, #coefficients),
% by Parseval's identity. c_s is the smallest of the computed coefficients (in modulus).
    [~, ~, f_coeffs] = optimize_epsilon_ridge(c1d, a, s, G.decay, G.q);
    c2   = sort(abs(f_coeffs(:)), 'descend').^2;
    c_s  = sqrt(c2(end));
    rest = max(nrm2 - sum(c2), 0);                 % mass of all coefficients not computed
    tail = flipud(cumsum(flipud(c2)));             % sum_{k >= n} c_(k)^2, small terms first
    err  = sqrt(([tail(2:end); 0] + rest) / nrm2).';
end

function [sc, r] = local_rate(err, n_end, w)
% Local rate: least-squares slope of log(err) against log(n) on the windows
% [c 10^(-w/2), c 10^(w/2)] with log-equidistant centres c inside [10, n_end].
    n  = 1:n_end;
    le = log(err(1:n_end));
    lo = 10 * 10^(w/2);  hi = n_end / 10^(w/2);
    if hi <= lo, sc = NaN;  r = NaN;  return, end
    sc = logspace(log10(lo), log10(hi), 40);
    r  = NaN(size(sc));
    for k = 1:numel(sc)
        m = n >= sc(k) / 10^(w/2) & n <= sc(k) * 10^(w/2);
        if nnz(m) >= 5
            p = polyfit(log(n(m)), le(m), 1);
            r(k) = -p(1);
        end
    end
end
