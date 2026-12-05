%% table_threshold_search.m  --  Table 2: naive threshold search eps_t = q^t
% The naive search decreases the threshold eps_t = q^t, t = 1, 2, ..., until S(eps_t) >= s.
% For two model cases of the number of coefficients S(eps) above eps,
%   algebraic decay:   S(eps) = eps^(-1/alpha),             alpha = 0.7,
%   exponential decay: S(eps) = log(1/eps)^dstar / dstar!,  dstar = 10,
% the table lists the number of calls T and the growth factor g_T = S(q^T) / S(q^(T-1))
% of the last step, which bounds the possible overshoot S(eps_T) / s.
%   -> figures/table_threshold_search.tex
clear; close all;
root = setup_paths();

s     = 1e4;
q_all = [0.9 0.8 0.7 0.5 0.1 0.01];
alpha = 0.7;
dstar = 10;
S_alg = @(eps) eps.^(-1/alpha);
S_exp = @(eps) log(1 ./ eps).^dstar / factorial(dstar);

fid = fopen(fullfile(root, 'figures', 'table_threshold_search.tex'), 'w');
fprintf(fid, '\\begin{tabular}{r rr rr}\n\\toprule\n');
fprintf(fid, '& \\multicolumn{2}{c}{algebraic decay} & \\multicolumn{2}{c}{exponential decay} \\\\\n');
fprintf(fid, '\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\n$q$ & $T$ & $g_T$ & $T$ & $g_T$ \\\\\n\\midrule\n');
for q = q_all
    [T_a, g_a] = naive_search(S_alg, q, s);
    [T_e, g_e] = naive_search(S_exp, q, s);
    fprintf('q = %5.2f:  algebraic T = %3d, g_T = %7.2f   exponential T = %3d, g_T = %6.2f\n', ...
            q, T_a, g_a, T_e, g_e);
    fprintf(fid, '%g & %d & %.2f & %d & %.2f \\\\\n', q, T_a, g_a, T_e, g_e);
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);

function [T, g] = naive_search(S, q, s)
% Number of steps T until S(q^T) >= s and growth factor of the last step.
    T = 1;
    while S(q^T) < s, T = T + 1; end
    g = S(q^T) / S(q^(T-1));
end
