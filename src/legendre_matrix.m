function A = legendre_matrix(Lambda, X)
%LEGENDRE_MATRIX  Tensor Legendre polynomials evaluated at sample points.
%   A = LEGENDRE_MATRIX(Lambda, X) returns the K x S matrix
%       A(k, l) = P_{Lambda(:, l)}(X(k, :)) / sqrt(K),
%   where P_n(x) = prod_j P_{n_j}(x_j) are the tensor products of the Legendre
%   polynomials P_m, orthonormal with respect to the uniform probability measure
%   on [-1, 1], i.e. P_0 = 1, P_1(x) = sqrt(3) x, ...
%     Lambda  d x S multi-indices (0-based)
%     X       K x d sample points in [-1, 1]^d
%   For K random uniform points, ||A c - b||_2 with b = f(X)/sqrt(K) is a Monte Carlo
%   estimate of the L^2 error of the expansion with coefficients c.
    [K, d] = size(X);
    n_max = max(Lambda(:));
    A = ones(K, size(Lambda, 2));
    for j = 1:d
        if ~any(Lambda(j, :)), continue, end
        V = legendre_1d(X(:, j), n_max);
        A = A .* V(:, Lambda(j, :) + 1);
    end
    A = A / sqrt(K);
end

function V = legendre_1d(x, n_max)
% V(:, m+1) = P_m(x), m = 0, ..., n_max, by the three-term recurrence of the
% orthonormal Legendre polynomials.
    V = zeros(numel(x), n_max + 1);
    V(:, 1) = 1;
    if n_max >= 1, V(:, 2) = sqrt(3) * x; end
    for m = 1:n_max-1
        V(:, m+2) = sqrt((2*m+3)*(2*m+1)) / (m+1) * x .* V(:, m+1) ...
                  - m / (m+1) * sqrt((2*m+3)/(2*m-1)) * V(:, m);
    end
end
