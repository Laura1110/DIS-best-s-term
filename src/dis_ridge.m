function R = dis_ridge(P, eps, budget)
%DIS_RIDGE  DIS algorithm for ridge functions (Algorithm 4 of the paper).
%   R = DIS_RIDGE(P, eps) computes the index set
%       Lambda(eps, f) = {n : |c_n(f)| >= eps}
%   of the ridge function f(x) = g(a'x) in the orthonormal Hermite basis, where P is
%   the output of DIS_RIDGE_PRECOMPUTE(c1d, a). 
%
%   How it works: the variables are processed one after another (in the order P.perm).
%   A partial index (n_1, ..., n_i) with value theta and remaining total degree r is
%   kept only if theta * M_i(r) >= eps, where M_i(r) is the largest value the
%   remaining factors can attain (exact pruning bound, Lemma 4.2). For fixed i and r,
%   the admissible values of the next entry n_{i+1} form an interval, which is found
%   by bisection. All total degrees are processed at once (vectorised).
%
%   R = DIS_RIDGE(P, eps, budget) stops as soon as the number of found and partial
%   indices exceeds budget and sets R.aborted = true. Then |Lambda(eps, f)| > budget.
%   This is used by OPTIMIZE_EPSILON_RIDGE to avoid expensive calls with a too small eps.
%
%   Output (variables in the processing order P.perm):
%     R.L        d* x S matrix of multi-indices (0-based) for the first d* variables of
%                P.perm; all other variables have n_j = 0
%     R.lth      1 x S, log|c_n(f)|
%     R.sgn      1 x S, sign of c_n(f)
%     R.ntot     1 x S, total degree |n|
%     R.dstar    number of variables d* that occur in Lambda(eps, f)
%     R.S        |Lambda(eps, f)|
%     R.work     number of copied index entries (cost measure of Theorem 4.3)
%     R.aborted  true if the budget was exceeded
    if nargin < 3, budget = Inf; end
    leps = log(eps);
    R = struct('L', zeros(0, 0), 'lth', zeros(1, 0), 'sgn', zeros(1, 0), 'ntot', zeros(1, 0), ...
               'dstar', 0, 'S', 0, 'work', 0, 'aborted', false, 'eps', eps);

    % line 3: total degrees n with |c~_n| sqrt(n!) M_0(n) >= eps
    nn = find(P.lt0 + P.logM(1, :) >= leps) - 1;
    lth  = P.lt0(nn + 1);
    Rem  = nn;
    ntot = nn;
    pref = zeros(0, numel(nn));

    blkL = {};  blkT = {};  blkN = {};  nout = 0;  work = 0;
    done = Rem == 0;                                  % n = 0: index 0
    if any(done)
        blkL{end+1} = zeros(0, nnz(done));  blkT{end+1} = lth(done);  blkN{end+1} = ntot(done);
        nout = nout + nnz(done);
    end
    lth = lth(~done);  Rem = Rem(~done);  ntot = ntot(~done);  pref = pref(:, ~done);

    for i = 1:P.dd
        if isempty(lth), break, end
        if nout + numel(lth) > budget
            R.aborted = true;  return
        end
        Rmax = max(Rem);
        % Phi(r+1,k+1) = k log|a_i| - log(k!)/2 + log M_i(r-k), 0 <= k <= r <= Rmax
        k  = 0:Rmax;
        r  = (0:Rmax).';
        Phi = k * P.la(i) - 0.5 * P.lgf(k + 1) + ...
              reshape(P.logM(i + 1, max(r - k, 0) + 1), Rmax + 1, Rmax + 1);
        Phi(k > r) = -Inf;
        [pmax, kstar] = max(Phi, [], 2);              % kstar(r+1) - 1 = argmax
        kstar = kstar.' - 1;
        thr = leps - lth;
        ok  = pmax(Rem + 1).' >= thr;                 % always true up to rounding
        lth = lth(ok);  Rem = Rem(ok);  ntot = ntot(ok);  pref = pref(:, ok);  thr = thr(ok);
        if isempty(lth), break, end
        ks = kstar(Rem + 1);
        Nr = Rmax + 1;
        % smallest k in [0, ks] with Phi >= thr (Phi non-decreasing there)
        lo = zeros(size(Rem));  hi = ks;
        a_ = lo < hi;
        while any(a_)
            m  = floor((lo(a_) + hi(a_)) / 2);
            g  = Phi(Rem(a_) + 1 + Nr * m) >= thr(a_);
            la_ = lo(a_);  ha_ = hi(a_);
            ha_(g) = m(g);  la_(~g) = m(~g) + 1;
            lo(a_) = la_;  hi(a_) = ha_;
            a_ = lo < hi;
        end
        klo = lo;
        % largest k in [ks, r] with Phi >= thr (Phi non-increasing there)
        lo = ks;  hi = Rem;
        a_ = lo < hi;
        while any(a_)
            m  = ceil((lo(a_) + hi(a_)) / 2);
            g  = Phi(Rem(a_) + 1 + Nr * m) >= thr(a_);
            la_ = lo(a_);  ha_ = hi(a_);
            la_(g) = m(g);  ha_(~g) = m(~g) - 1;
            lo(a_) = la_;  hi(a_) = ha_;
            a_ = lo < hi;
        end
        khi = lo;

        cnt = khi - klo + 1;
        rep = repelem(1:numel(cnt), cnt);
        off = (1:sum(cnt)) - repelem([0, cumsum(cnt(1:end-1))], cnt);
        kn  = klo(rep) + off - 1;
        lth  = lth(rep) + kn * P.la(i) - 0.5 * P.lgf(kn + 1);
        Rem  = Rem(rep) - kn;
        ntot = ntot(rep);
        pref = [pref(:, rep); kn];
        work = work + i * numel(rep);

        done = Rem == 0;                              % line 10: (n, k, 0, ..., 0) in Lambda
        if any(done)
            blkL{end+1} = pref(:, done);  blkT{end+1} = lth(done);  blkN{end+1} = ntot(done);
            nout = nout + nnz(done);
        end
        lth = lth(~done);  Rem = Rem(~done);  ntot = ntot(~done);  pref = pref(:, ~done);
    end
    if nout > budget
        R.aborted = true;  return
    end

    dstar = max([0, cellfun(@(B) size(B, 1), blkL)]);
    L = zeros(dstar, nout);
    c = 0;
    for b = 1:numel(blkL)
        m = size(blkL{b}, 2);
        L(1:size(blkL{b}, 1), c+1:c+m) = blkL{b};
        c = c + m;
    end
    R.L = L;
    R.lth  = [blkT{:}];
    R.ntot = [blkN{:}];
    par = mod(sum(L(P.neg(1:dstar), :), 1), 2);       % sign of prod_i a_i^{n_i}
    R.sgn = sign(P.c1d(R.ntot + 1)) .* (1 - 2 * par);
    R.dstar = dstar;
    R.S = nout;
    R.work = work;
end