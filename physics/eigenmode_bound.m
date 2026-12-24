function B = eigenmode_bound(eps_val)
%EIGENMODE_BOUND  Uniform perfect-CSI eigenmode-representation bound, Theorem 3, Eq. (36).
%
%   B = eigenmode_bound(eps_val) evaluates B(eps) for 0 <= eps < 1.

    validateattributes(eps_val, {'numeric'}, {'nonnegative', '<', 1});
    % ||R - I|| for eigenvalues of R^2 in [1-eps, 1+eps] is attained at the lower end.
    delta_p = 1 - sqrt(1 - eps_val);
    delta_m = (1 - eps_val).^(-0.5) - 1;
    B = ((1 + eps_val) .* eps_val) ./ (1 - eps_val) ...
        + delta_m .* (1 + eps_val) .* (1 + (1 - eps_val).^(-0.5)) ...
        + delta_p .* (sqrt(1 + eps_val) + 1);
end
