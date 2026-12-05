%% table_naive_vs_dis.m  --  Table 1: index sets needed by the naive strategy (f_1, Legendre)
% The naive strategy fixes an isotropic index set, computes all coefficients in it and
% keeps the s largest. To be exact, the set has to contain the best s-term index set.
% For every d and s, this script computes the best s-term index set of f_1 with DIS and
% the smallest sets of the two standard types that contain it,
%   total degree     TD(n) = {n in N_0^d : |n|_1 <= n},
%   hyperbolic cross HC(n) = {n in N_0^d : prod_j (1 + n_j) <= n},
% together with their cardinalities (counted, not enumerated).
%   -> figures/table_naive_vs_dis.tex
clear; close all;
root = setup_paths();

d_s = [8 1e3; 32 1e3; 64 1e4; 128 1e4; 256 1e4];   % rows [d, s] of the table
N   = 1000;                                          % number of one-dimensional coefficients

T = zeros(size(d_s, 1), 6);
for r = 1:size(d_s, 1)
    d = d_s(r, 1);  s = d_s(r, 2);
    [C, C_abs, Ci_max, csec] = get_1d_coeff('legendre', 'f1', d, N);
    [~, Lambda] = optimize_epsilon(C_abs, C, Ci_max, csec, s, 'exp', 0.5);
    L = Lambda(:, 1:s);                              % best s-term index set
    n_td = max(sum(L, 1));                           % smallest TD level containing it
    n_hc = max(prod(1 + L, 1));                      % smallest HC level containing it
    size_td = exp(gammaln(d + n_td + 1) - gammaln(d + 1) - gammaln(n_td + 1));   % binom(d + n, d)
    T(r, :) = [d, s, n_td, size_td, n_hc, hc_size(d, n_hc)];
    fprintf('d = %3d, s = %5d:  TD(%d) has %.2e indices,  HC(%d) has %.2e indices\n', T(r, :));
end

fid = fopen(fullfile(root, 'figures', 'table_naive_vs_dis.tex'), 'w');
fprintf(fid, '\\begin{tabular}{rr|rr|rr}\n');
fprintf(fid, '$d$ & $s$ & $n_{\\mathrm{TD}}$ & $|\\mathrm{TD}(n)|$ & $n_{\\mathrm{HC}}$ & $|\\mathrm{HC}(n)|$  \\\\ \\hline\n');
for r = 1:size(T, 1)
    fprintf(fid, '%d & %d & %d & %s & %d & %s \\\\\n', T(r, 1), T(r, 2), T(r, 3), sci(T(r, 4)), T(r, 5), sci(T(r, 6)));
end
fprintf(fid, '\\end{tabular}\n');
fclose(fid);


%% ------------------------------------------------------------------------
function M = hc_size(d, m)
% |HC(m)| = sum_j binom(d, j) N_j(m), where N_j(m) is the number of tuples
% (n_1, ..., n_j) with n_i >= 1 and prod_i (1 + n_i) <= m (j nonzero entries).
    memo = containers.Map('KeyType', 'char', 'ValueType', 'double');
    M = 0;
    for j = 0:min(floor(log2(m)), d)
        M = M + exp(gammaln(d + 1) - gammaln(j + 1) - gammaln(d - j + 1)) * count_products(j, m, memo);
    end
end

function v = count_products(j, m, memo)
% N_j(m): number of ordered products of j factors >= 2 that are <= m (memoised).
    if j == 0, v = double(m >= 1); return, end
    if m < 2^j, v = 0; return, end
    key = sprintf('%d_%d', j, m);
    if isKey(memo, key), v = memo(key); return, end
    v = 0;  f = 2;
    while f <= m                                   % all factors f in [f, f2] give the same floor(m/f)
        qv = floor(m / f);
        f2 = floor(m / qv);
        v  = v + (f2 - f + 1) * count_products(j - 1, qv, memo);
        f  = f2 + 1;
    end
    memo(key) = v;
end

function str = sci(x)
% Number in LaTeX notation: 75582 or $3.5 \cdot 10^{8}$.
    if x < 1e5, str = sprintf('%d', round(x)); return, end
    e = floor(log10(x));  m = round(10 * x / 10^e) / 10;
    if m >= 10, m = m / 10;  e = e + 1; end
    str = sprintf('$%.1f \\cdot 10^{%d}$', m, e);
end
