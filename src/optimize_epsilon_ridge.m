function [eps, Lambda, f_coeffs, info] = optimize_epsilon_ridge(c1d, a, s, decay, q, T, beta)
%OPTIMIZE_EPSILON_RIDGE  Best s-term approximation of a ridge function (Algorithms 3 and 4).
%   [eps, Lambda, f_coeffs] = OPTIMIZE_EPSILON_RIDGE(c1d, a, s, decay, q)
%   returns the s largest Hermite coefficients of f(x) = g(a'x) and their indices.
%   It searches a threshold eps with s <= |Lambda(eps, f)| and calls DIS_RIDGE.
%
%   Input
%     c1d    one-dimensional Hermite coefficients of g, c1d(n+1) = c~_n(g)
%            (e.g. from HERMITE_COEFF_1D)
%     a      ridge direction, ||a||_2 = 1
%     s      sparsity
%     decay  'exp' or 'poly': decay model used to extrapolate eps from the first calls
%     q      reduction factor of eps in (0,1)
%     T      number of calibration calls (default 6)
%     beta   budget factor (default 4): a call of DIS_RIDGE is stopped as soon as more
%            than beta*s indices are found, so a too small eps is cheap to detect
%   If fewer than s coefficients are nonzero, s is reduced accordingly (with a warning).
%
%   Output
%     eps       final threshold (absolute, not rescaled)
%     Lambda    d x s multi-indices (0-based, original order of the variables),
%               sorted by decreasing |c_n(f)|
%     f_coeffs  s x 1 coefficients c_n(f)
%     info      |Lambda(eps, f)|, d*, number of calls of DIS_RIDGE, calibration data
    if nargin < 6 || isempty(T), T = 6; end
    if nargin < 7 || isempty(beta), beta = 4; end
    P = dis_ridge_precompute(c1d, a);
    % number of coefficients ~= 0: all n with |n|_1 = n and c~_n ~= 0
    nz  = find(P.c1d ~= 0) - 1;
    tot = sum(exp(gammaln(nz + P.dd) - gammaln(nz + 1) - gammaln(P.dd)));
    if tot < s
        warning('optimize_epsilon_ridge:size', ...
                'Only %d coefficients are nonzero; s = %d is reduced to %d.', round(tot), s, round(tot));
        s = round(tot);
    end
    B = beta * s;
    scale = P.cmax;                      % |c_n| <= max_n |c~_n| for all n
    calib = zeros(0, 3);  ncalls = 0;  naborted = 0;  eps_pred = NaN;

    % --- calibration: eps_t = scale*q^t ------------------------------------
    eps_hi = scale;  eps_lo = 0;         % S(eps_hi) < s,  S(eps_lo) > beta*s
    for t = 1:T
        e = scale * q^t;
        R = dis_ridge(P, e, B);  ncalls = ncalls + 1;
        if R.aborted, naborted = naborted + 1;  eps_lo = e;  break, end
        calib(end+1, :) = [e, R.S, R.dstar];                                
        if R.S >= s, [eps, Lambda, f_coeffs, info] = finish(P, R, s); info.ncalls = ncalls; return, end
        eps_hi = e;
    end

    % --- extrapolation (points with |Lambda| >= 2) --------------------------
    if eps_lo == 0
        e = q * eps_hi;
        use = calib(:, 2) >= 2;
        if nnz(use) >= 2 && numel(unique(calib(use, 2))) >= 2
            y = log(scale ./ calib(use, 1));
            switch decay
                case 'exp'
                    dhat = max(calib(end, 3), 1);
                    c = [calib(use, 2).^(1/dhat), ones(nnz(use), 1)] \ y;
                    eps_pred = scale * exp(-c(1) * s^(1/dhat) - c(2));
                case 'poly'
                    c = [log(calib(use, 2)), ones(nnz(use), 1)] \ y;
                    eps_pred = scale * exp(-c(1) * log(s) - c(2));
                otherwise
                    error('optimize_epsilon_ridge: decay must be ''exp'' or ''poly''.');
            end
            if isfinite(eps_pred) && eps_pred > 0, e = min(eps_pred, q * eps_hi); end
        end
    else
        e = sqrt(eps_lo * eps_hi);
    end

    % --- search for eps with s <= S(eps) <= beta*s ---------------------------
    gal = 1;
    while true
        if eps_lo > 0 && eps_hi / eps_lo <= 1 + 1e-12
            R = dis_ridge(P, eps_lo);  ncalls = ncalls + 1;   % ties: no budget
            break
        end
        if e < realmin
            error('optimize_epsilon_ridge: fewer than s = %d coefficients above realmin.', s);
        end
        R = dis_ridge(P, e, B);  ncalls = ncalls + 1;
        if R.aborted
            naborted = naborted + 1;  eps_lo = e;  e = sqrt(eps_lo * eps_hi);
        elseif R.S < s
            eps_hi = e;
            if eps_lo > 0, e = sqrt(eps_lo * eps_hi); else, gal = 2 * gal;  e = e * q^gal; end
        else
            break
        end
    end
    [eps, Lambda, f_coeffs, info] = finish(P, R, s);
    info.ncalls = ncalls;  info.naborted = naborted;  info.calib = calib;  info.eps_pred = eps_pred;
end

function [eps, Lambda, f_coeffs, info] = finish(P, R, s)
% Select the s largest coefficients and expand to all d variables (O(ds)).
    [~, p] = sort(R.lth, 'descend');
    p = p(1:s);
    Lambda = zeros(P.d, s);
    Lambda(P.perm(1:R.dstar), :) = R.L(:, p);
    f_coeffs = (R.sgn(p) .* exp(R.lth(p))).';
    eps = R.eps;
    info.S = R.S;  info.dstar = R.dstar;  info.work = R.work;
    info.ncalls = 1;  info.naborted = 0;  info.calib = [];  info.eps_pred = NaN;
end