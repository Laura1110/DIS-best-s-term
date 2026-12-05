function [eps, Lambda, f_coeffs] = optimize_epsilon(C_abs, C, Ci_max, csec, s, decay, q)
%OPTIMIZE_EPSILON  Best s-term index set of a separable function (Algorithms 2 and 3).
%   [eps, Lambda, f_coeffs] = OPTIMIZE_EPSILON(C_abs, C, Ci_max, csec, s, decay, q)
%   searches a threshold eps such that the set
%       Lambda(eps) = {n : |c_n(f)| >= eps * prod_j Ci_max(j)}
%   contains at least s indices, and returns Lambda(eps) sorted by decreasing |c_n(f)|.
%   Its first s columns form a best s-term index set.
%
%   Input
%     C, C_abs, Ci_max, csec   output of GET_1D_COEFF
%     s       sparsity
%     decay   'exp' or 'poly': model of the decay of the coefficients, used to
%             extrapolate eps from the first calls,
%               'exp':  log(1/eps) ~ a |Lambda(eps)|^(1/d) + b
%               'poly': log(1/eps) ~ a log|Lambda(eps)| + b
%     q       reduction factor in (0,1) of eps between two calls
%
%   Output
%     eps       final (rescaled) threshold
%     Lambda    d x S(eps) multi-indices (0-based), in the sorted order of the
%               variables of GET_1D_COEFF, sorted by decreasing |c_n(f)|
%     f_coeffs  S(eps) x 1 coefficients c_n(f)
    if nargin < 6, decay = 'exp'; end
    if nargin < 7, q = 0.9; end
    d = size(C_abs, 1);

    % calibration: eps = q^(t-1) until four distinct sizes |Lambda(eps)| are known
    calib = zeros(0, 2);                   % rows [|Lambda(eps)|, eps]
    n_max = 0;  t = 1;
    while t < 17 && n_max < s
        eps = q^(t-1);
        [Lambda, f_coeffs] = compute_Lambda(C_abs, C, Ci_max, csec, eps);
        n_max = numel(f_coeffs);
        if n_max > 1 && (isempty(calib) || n_max > calib(end, 1))
            calib(end+1, :) = [n_max, eps];                                   %#ok<AGROW>
        end
        if size(calib, 1) == 4, break, end
        t = t + 1;
    end

    % extrapolation of eps for |Lambda(eps)| = s from the calibration data
    if n_max < s
        switch decay
            case 'exp'
                p = polyfit(calib(:, 1).^(1/d), log(calib(:, 2)), 1);
                eps = exp(p(1) * s^(1/d) + p(2));
            case 'poly'
                p = polyfit(log(calib(:, 1)), log(calib(:, 2)), 1);
                eps = exp(p(1) * log(s) + p(2));
            otherwise
                error('optimize_epsilon: decay must be ''exp'' or ''poly''.');
        end
        if eps <= 1e-15, eps = 1e-10; end
        [Lambda, f_coeffs] = compute_Lambda(C_abs, C, Ci_max, csec, eps);
        n_max = numel(f_coeffs);
    end

    % if the extrapolated eps is too large, reduce it further
    while t < 25 && n_max < s
        eps = q * eps;
        [Lambda, f_coeffs] = compute_Lambda(C_abs, C, Ci_max, csec, eps);
        n_max = numel(f_coeffs);
        t = t + 1;
    end
end


function [Lambda, f_coeffs] = compute_Lambda(C_abs, C, Ci_max, csec, eps)
%COMPUTE_LAMBDA  DIS algorithm (Algorithm 2): all n with prod_j C_abs(j, n_j+1) >= eps.
%   Only the d* = #{j : csec(j) >= eps} active variables can have n_j > 0. Starting
%   from the last active variable, the partial indices (n_k, ..., n_d*) are extended
%   by one variable at a time, keeping only those whose partial product theta can
%   still reach eps. The coefficients are then evaluated and sorted.
    d = size(C, 1);
    dstar = sum(csec >= eps);
    if dstar == 0
        Lambda = zeros(d, 1);
    else
        Lambda = find(C_abs(dstar, :) >= eps) - 1;
        theta  = C_abs(dstar, Lambda + 1);                 % partial products
        for k = dstar-1:-1:1
            K = find(C_abs(k, :) >= eps);                  % candidates for n_k
            M = numel(theta);
            nk = cell(1, M);  parent = cell(1, M);
            for m = 1:M
                S = K(C_abs(k, K) >= eps / theta(m));      % admissible n_k for this partial index
                nk{m}     = S - 1;
                parent{m} = m * ones(1, numel(S));
            end
            nk = [nk{:}];  parent = [parent{:}];
            Lambda = [nk; Lambda(:, parent)];
            theta  = theta(parent) .* C_abs(k, nk + 1);
        end
        Lambda = [Lambda; zeros(d - dstar, size(Lambda, 2))];   % inactive variables: n_j = 0
    end

    % coefficients c_n(f) = prod_j c_{n_j}(f_j)
    idx = sub2ind(size(C), repmat((1:d).', 1, size(Lambda, 2)), Lambda + 1);
    f_coeffs = prod(C(idx), 1).';

    % keep the coefficients above the threshold, sorted by decreasing modulus
    [c, p] = sort(abs(f_coeffs), 'descend');
    n_max = find(c >= eps * prod(Ci_max), 1, 'last');
    p = p(1:n_max);
    f_coeffs = f_coeffs(p);
    Lambda = Lambda(:, p);
end
