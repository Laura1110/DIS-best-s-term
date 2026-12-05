function c = hermite_coeff_1d(g, N)
%HERMITE_COEFF_1D  One-dimensional Hermite coefficients via a stable Hermite transform.
%   c = HERMITE_COEFF_1D(g, N) returns the row vector c with
%       c(n+1) ~ c_n(g) = E[g(X) h_n(X)],  X ~ N(0,1),  n = 0, ..., N-1,
%   where h_n are the orthonormal probabilists' Hermite polynomials.
%   The function g must accept vector input.
%
%   The coefficients are obtained from the Hermite function coefficients a_n of
%   exp(-x^2/2) g(sqrt(2) x),
%       c_n(g) ~ pi^(-1/4) a_n,
%   and a_n is computed from the values at the N Gauss-Hermite nodes by the stable
%   Golub-Welsch transform of Webb and Maierhofer (function
%   INITIALISE_HERMITE_TRANSFORM_GOLUB_WELSCH, see README.md). This is an
%   interpolation, not a projection, so c is accurate if g is well resolved by N nodes.
%   The transform is cached and reused for further calls with the same N.
    persistent N_cached d_scale Q x
    if isempty(N_cached) || N_cached ~= N
        [d_scale, Q, x] = initialise_Hermite_transform_Golub_Welsch(N);
        N_cached = N;
    end
    vals = exp(-x.^2 / 2) .* g(sqrt(2) * x);
    c = pi^(-1/4) * (Q * (vals ./ d_scale));
    c = c(:).';
end
