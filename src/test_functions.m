function y = test_functions(fun_name, j, x)
%TEST_FUNCTIONS  One-dimensional building blocks of the test functions f_1, ..., f_4.
%   y = TEST_FUNCTIONS(fun_name, j, x) evaluates at the points x (vector input).
%
%   Separable functions f(x) = prod_{j=1}^d f_j(x_j) on [-1,1]^d (Legendre basis):
%     'f1'  f_j(x) = sqrt(2 delta_j + delta_j^2) / (x + 1 + delta_j),  delta_j = j^2,
%           holomorphic, with a singularity at x = -1 - delta_j
%     'f2'  f_j(x) = 1 + j^(-2) |x|^5,  finite smoothness at x = 0
%   Here the output is f_j(x) for the variable j.
%
%   Ridge functions f(x) = g(a'x) on R^d (Hermite basis):
%     'f3'  g(t) = exp(-0.05 t^2),  exponentially decaying Hermite coefficients
%     'f4'  g(t) = |t|^3,           algebraically decaying Hermite coefficients
%   Here the output is g(x), and j is ignored.
    switch fun_name
        case 'f1'
            delta = j^2;
            y = sqrt(2*delta + delta^2) ./ (x + 1 + delta);
        case 'f2'
            y = 1 + j^(-2) * abs(x).^5;
        case 'f3'
            y = exp(-0.05 * x.^2);
        case 'f4'
            y = abs(x).^3;
        otherwise
            error('test_functions: unknown function ''%s''.', fun_name);
    end
end
