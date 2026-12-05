%% fig_runtime.m  --  Figure 1: computation time of the DIS algorithm (Legendre basis)
% Time of OPTIMIZE_EPSILON (threshold search and DIS, without the precomputation of the
% one-dimensional coefficients) for the test functions f_1 and f_2
%   - as a function of the sparsity s for fixed d   -> figures/time_vs_s_<f>.pdf
%   - as a function of the dimension d for fixed s  -> figures/time_vs_d_<f>.pdf
clear; close all;
root = setup_paths();
set(groot, 'defaultAxesFontSize', 14, 'defaultTextFontSize', 14, 'defaultLegendFontSize', 14);

s_range_1 = 2.^(4:16);       % time vs s: sparsities ...
d_range_1 = [20 50 100];     % ... for these dimensions
d_range_2 = 10:10:200;       % time vs d: dimensions ...
s_range_2 = [1000 3000 10000];   % ... for these sparsities
d_fit     = 16;              % the O(d) reference line starts here
N         = 1000;            % number of one-dimensional coefficients
col = [0 114 178; 213 94 0; 0 158 115] / 255;
mk  = {'o', 's', '^'};

for fun = {'f1', 'f2'}
    switch fun{1}
        case 'f1', decay = 'exp';  q = 0.5;
        case 'f2', decay = 'poly'; q = 0.7;
    end

    %% time as a function of s
    T1 = NaN(numel(s_range_1), numel(d_range_1));
    for k = 1:numel(d_range_1)
        [C, C_abs, Ci_max, csec] = get_1d_coeff('legendre', fun{1}, d_range_1(k), N);
        for i = 1:numel(s_range_1)
            fprintf('%s: time, d = %d, s = %d\n', fun{1}, d_range_1(k), s_range_1(i));
            tic;
            optimize_epsilon(C_abs, C, Ci_max, csec, s_range_1(i), decay, q);
            T1(i, k) = toc;
        end
    end
    fig = figure('Color', 'w');  hold on;
    for k = 1:numel(d_range_1)
        plot(s_range_1, T1(:, k), ['-' mk{k}], 'Color', col(k, :), 'MarkerFaceColor', col(k, :), ...
             'LineWidth', 2, 'MarkerSize', 5, 'DisplayName', sprintf('$d = %d$', d_range_1(k)));
    end
    s_line = [500, s_range_1(end)];                % O(s), anchored at the largest d
    plot(s_line, 0.5 * T1(end, end) * s_line / s_range_1(end), '--', 'Color', [0.3 0.3 0.3], ...
         'LineWidth', 3, 'DisplayName', '$O(s)$');
    hold off;
    set(gca, 'XScale', 'log', 'YScale', 'log', 'Box', 'on', 'XTick', 10.^(0:5));
    xlim([s_range_1(1), s_range_1(end)]);  grid on;
    xlabel('sparsity $s$');  ylabel('time [s]');
    legend('Location', 'northwest');
    exportgraphics(fig, fullfile(root, 'figures', sprintf('time_vs_s_%s.pdf', fun{1})), 'ContentType', 'vector');

    %% time as a function of d
    T2 = NaN(numel(d_range_2), numel(s_range_2));
    for k = 1:numel(d_range_2)
        [C, C_abs, Ci_max, csec] = get_1d_coeff('legendre', fun{1}, d_range_2(k), N);
        for i = 1:numel(s_range_2)
            fprintf('%s: time, d = %d, s = %d\n', fun{1}, d_range_2(k), s_range_2(i));
            tic;
            [~, ~, f_coeffs] = optimize_epsilon(C_abs, C, Ci_max, csec, s_range_2(i), decay, q);
            t = toc;
            if numel(f_coeffs) >= s_range_2(i), T2(k, i) = t; end   % skip if fewer than s coefficients were found
        end
    end
    fig = figure('Color', 'w');  hold on;
    for i = 1:numel(s_range_2)
        plot(d_range_2, T2(:, i), ['-' mk{i}], 'Color', col(i, :), 'MarkerFaceColor', col(i, :), ...
             'LineWidth', 2, 'MarkerSize', 5, 'DisplayName', sprintf('$s = %d$', s_range_2(i)));
    end
    j_ref  = find(isfinite(T2(:, end)), 1, 'last');  % O(d), anchored at the largest s
    d_line = [d_fit, d_range_2(j_ref)];
    plot(d_line, 0.5 * T2(j_ref, end) * d_line / d_range_2(j_ref), '--', 'Color', [0.3 0.3 0.3], ...
         'LineWidth', 3, 'DisplayName', '$O(d)$');
    hold off;
    set(gca, 'XScale', 'log', 'YScale', 'log', 'Box', 'on', 'XTick', [10 100 1000]);
    xlim([d_range_2(1), d_range_2(end)]);  grid on;
    xlabel('dimension $d$');  ylabel('time [s]');
    legend('Location', 'northwest');
    exportgraphics(fig, fullfile(root, 'figures', sprintf('time_vs_d_%s.pdf', fun{1})), 'ContentType', 'vector');
end
