function [C, C_abs, Ci_max, csec, order] = get_1d_coeff(poly_type, fun_name, d, N)
%GET_1D_COEFF  Precomputation of the DIS algorithm (Algorithm 1 of the paper).
%   [C, C_abs, Ci_max, csec, order] = GET_1D_COEFF(poly_type, fun_name, d, N)
%   computes the one-dimensional coefficients of the separable function
%   f(x) = prod_{j=1}^d f_j(x_j), f_j = TEST_FUNCTIONS(fun_name, j, .).
%
%   Input
%     poly_type  'legendre': orthonormal Legendre polynomials on [-1,1] (uniform measure),
%                            coefficients via Chebfun and the Chebyshev-Legendre transform
%                'hermite':  orthonormal Hermite polynomials (standard Gaussian measure),
%                            coefficients via HERMITE_COEFF_1D with N nodes
%     fun_name   name of the test function, see TEST_FUNCTIONS
%     d          dimension
%     N          number of stored coefficients per variable (degrees 0, ..., N-1)
%
%   Output (variables sorted by decreasing csec, see below)
%     C       d x N, C(j, n+1) = c_n(f_j)
%     C_abs   d x N, |C(j, :)| / Ci_max(j), i.e. the rescaled coefficients in [0, 1]
%     Ci_max  d x 1, Ci_max(j) = max_n |c_n(f_j)|
%     csec    d x 1, second largest rescaled coefficient of every variable
%     order   permutation with C = C_unsorted(order, :). Variables with large csec
%             come first, which reduces the cost of the DIS algorithm.
    C = zeros(d, N);
    for j = 1:d
        fj = @(x) test_functions(fun_name, j, x);
        switch poly_type
            case 'legendre'
                cheb = chebcoeffs(chebfun(fj));
                c = cheb2leg(cheb) ./ sqrt(2*(0:numel(cheb)-1) + 1).';   % orthonormal Legendre
                m = min(numel(c), N);
                C(j, 1:m) = c(1:m).';
            case 'hermite'
                c = hermite_coeff_1d(fj, N);
                c(abs(c) < 1e-15 * max(abs(c))) = 0;                        % round-off of the transform
                C(j, :) = c;
            otherwise
                error('get_1d_coeff: poly_type must be ''legendre'' or ''hermite''.');
        end
    end
    Ci_max = max(abs(C), [], 2);
    C_abs  = abs(C) ./ Ci_max;
    csec   = max(C_abs(:, 2:end), [], 2);
    [csec, order] = sort(csec, 'descend');
    C      = C(order, :);
    C_abs  = C_abs(order, :);
    Ci_max = Ci_max(order);
end
