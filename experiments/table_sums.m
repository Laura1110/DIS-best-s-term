%% table_sums.m  --  Table 5.1: DIS for sums of ridge functions (Algorithm 5)
% f(x) = sum_r w_r g(a_r'x) on R^d (Hermite basis) with g(t) = exp(-0.05 t^2), the function of f_3.
% Algorithm 5: compute Lambda(eps_r, f^(r)) for every term with the ridge DIS algorithm,
% eps_r = eps |w_r| / sum_j |w_j| (Lemma 5.1), evaluate the exact coefficients of f on the
% union U of these sets and keep those above eps.
%   (A) R random unit directions a_r and w_r = 1/R          (no cancellation)
%   (B) g(a_1'x) - g(a_2'x) with a_1'a_2 = cos(phi)            (cancellation)
% The result is checked against brute force: all n with |n|_1 <= N_bf, where N_bf is the
% largest total degree with sum_r |w_r| |c~_n| >= eps (since |c_n(f^(r))| <= |w_r| |c~_|n||).
%   -> figures/table_sums.tex
clear; close all;
root = setup_paths();

d     = 8;
eps   = 1e-8;
R_A   = [1 2 4 8];
phi_B = [1 0.1 0.01];

c1d = get_1d_coeff('hermite', 'f3', 1, 200);

rng(1);
rows = {};
for R = R_A
    A = randn(d, R);  A = A ./ vecnorm(A);
    rows{end+1} = run_example('A', sprintf('$R=%d$', R), A, ones(1, R) / R, c1d, eps); %#ok<SAGROW>
end
a1 = randn(d, 1);  a1 = a1 / norm(a1);
b  = randn(d, 1);  b = b - (a1' * b) * a1;  b = b / norm(b);   % unit vector orthogonal to a1
for phi = phi_B
    a2 = cos(phi) * a1 + sin(phi) * b;
    rows{end+1} = run_example('B', sprintf('$\\varphi=%g$', phi), [a1 a2], [1 -1], c1d, eps); %#ok<SAGROW>
end
T = vertcat(rows{:});

fprintf('\n%-16s %8s %8s %8s %6s\n', 'example', '|U|', 'S', '|U|/S', 'exact');
for k = 1:numel(T)
    fprintf('(%s) %-12s %8d %8d %8.2f %6d\n', T(k).group, T(k).name, T(k).U, T(k).S, T(k).U / T(k).S, T(k).exact);
end

groups = struct('A', '(A) random directions', 'B', '(B) cancellation');
fid = fopen(fullfile(root, 'figures', 'table_sums.tex'), 'w');
fprintf(fid, '\\begin{tabular}{llrrr}\n\\toprule\n');
fprintf(fid, ' & & $|U|$ & $S(\\varepsilon,f)$ & $|U|/S(\\varepsilon,f)$ \\\\\n');
for k = 1:numel(T)
    label = '';
    if k == 1 || ~strcmp(T(k).group, T(k-1).group)     % group label only in its first row
        fprintf(fid, '\\midrule\n');
        label = groups.(T(k).group);
    end
    fprintf(fid, '%s & %s & %d & %d & %.2f \\\\\n', label, T(k).name, T(k).U, T(k).S, T(k).U / T(k).S);
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);


%% ------------------------------------------------------------------------
function T = run_example(group, name, A, w, c1d, eps)
% Algorithm 5 for f = sum_r w_r g(A(:, r)'x) and comparison with brute force.
    [d, R] = size(A);
    U = zeros(d, 0);
    for r = 1:R
        P  = dis_ridge_precompute(c1d, A(:, r));
        Rr = dis_ridge(P, eps / sum(abs(w)));          % |w_r c_n(g(a_r'x))| >= eps_r
        Lr = zeros(d, Rr.S);
        Lr(P.perm(1:Rr.dstar), :) = Rr.L;              % back to the original variables
        U  = [U Lr];                                     %#ok<AGROW>
    end
    U   = unique(U.', 'rows').';
    Lam = U(:, abs(coeff_sum(U, A, w, c1d)) >= eps);

    N_bf = find(sum(abs(w)) * abs(c1d) >= eps, 1, 'last') - 1;
    B    = all_indices(d, N_bf);
    L_bf = B(:, abs(coeff_sum(B, A, w, c1d)) >= eps);

    T.group = group;
    T.name  = name;
    T.U     = size(U, 2);
    T.S     = size(Lam, 2);
    T.exact = isequal(sortrows(Lam.'), sortrows(L_bf.'));
end

function c = coeff_sum(Nidx, A, w, c1d)
% c_n(f) = sum_r w_r c~_|n| sqrt(|n|!) prod_i a_ri^(n_i) / sqrt(n_i!)   (Lemma 4.1)
    n = sum(Nidx, 1);
    t = c1d(n + 1) .* exp(0.5 * gammaln(n + 1) - 0.5 * sum(gammaln(Nidx + 1), 1));
    c = zeros(1, size(Nidx, 2));
    for r = 1:size(A, 2)
        c = c + w(r) * t .* prod(A(:, r) .^ Nidx, 1);
    end
end

function I = all_indices(d, N)
% All n in N_0^d with |n|_1 <= N, as columns.
    if d == 1, I = 0:N; return, end
    I = zeros(d, 0);
    for k = 0:N
        J = all_indices(d - 1, N - k);
        I = [I [k * ones(1, size(J, 2)); J]];          %#ok<AGROW>
    end
end
