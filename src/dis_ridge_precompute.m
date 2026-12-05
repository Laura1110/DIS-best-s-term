function P = dis_ridge_precompute(c1d, a)
%DIS_RIDGE_PRECOMPUTE  Precomputation for the ridge DIS algorithm DIS_RIDGE.
%   P = DIS_RIDGE_PRECOMPUTE(c1d, a) prepares all data of the ridge function
%   f(x) = g(a'x) that do not depend on the threshold eps.
%     c1d  one-dimensional Hermite coefficients of g, c1d(n+1) = c~_n(g), n = 0, ..., N
%     a    ridge direction with ||a||_2 = 1
%   Steps:
%   - variables with a_j = 0 are removed, since they only admit n_j = 0,
%   - the remaining variables are sorted by decreasing |a_j| (Remark 4.4),
%   - the pruning bounds log M_i(R), i = 0, ..., d', R = 0, ..., N, are computed
%     (Lemma 4.2): log M_i(R) is the sum of the R largest numbers among
%     log|a_j| - log(k)/2, j > i, k >= 1.
    c1d = c1d(:).';
    a = a(:);
    if abs(norm(a) - 1) > 1e-12
        error('dis_ridge_precompute: a must satisfy ||a||_2 = 1.');
    end
    N = numel(c1d) - 1;
    nz = find(a ~= 0);
    [~, o] = sort(abs(a(nz)), 'descend');
    perm = nz(o);                         % processing order (original indices)
    dd = numel(perm);
    la = log(abs(a(perm)));               % log|a_j|, decreasing
    lgf = gammaln((0:N) + 1);             % log n!
 
    logM = -Inf(dd + 1, N + 1);           % row i+1 <-> M_i (dimensions > i)
    logM(dd + 1, 1) = 0;                  % M_d(0) = 1, M_d(R) = 0 for R > 0
    list = zeros(0, 1);                   % R largest deltas for dims > i, decreasing
    kk = (1:N).';
    for i = dd-1:-1:0
        list = sort([list; la(i + 1) - 0.5 * log(kk)], 'descend');
        list = list(1:min(N, numel(list)));
        logM(i + 1, :) = [0, cumsum(list).'];
    end
 
    P.N = N;  P.d = numel(a);  P.dd = dd;
    P.perm = perm;  P.la = la;  P.neg = a(perm) < 0;
    P.c1d = c1d;  P.lgf = lgf;  P.logM = logM;
    P.lt0 = log(abs(c1d)) + 0.5 * lgf;    % log(|c~_n| sqrt(n!))
    P.cmax = max(abs(c1d));               % |c_n| <= |c~_|n|_1| <= cmax for all n
end
