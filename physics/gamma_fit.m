function [kappa, theta, v, fv_trunc, fv_raw, tail_mass_gt1] = gamma_fit(m, sd)
%GAMMA_FIT  Two-moment Gamma fit of alpha^eff and induced density of v = ln(1/alpha).
%
%   [kappa, theta, v, fv_trunc, fv_raw, tail_mass_gt1] = gamma_fit(m, sd)
%   matches a Gamma(kappa, theta) distribution to mean m and std sd:
%       kappa = m^2 / sd^2,   theta = sd^2 / m.
%   Because alpha^eff in (0, 1] maps to v = ln(1/alpha) >= 0, this function:
%     - constructs a hybrid dense-near-zero + log-spaced-tail grid v >= 0
%     - evaluates the exact out-of-support tail mass P(alpha > 1) via gammainc
%     - returns both fv_raw (unnormalised on v >= 0) and fv_trunc (truncated to
%       (0, 1] and renormalised by P(alpha <= 1), per Section V-C).

    kappa = (m^2) / (sd^2);
    theta = (sd^2) / m;

    p_le1         = gammainc(1 / theta, kappa, 'lower');
    tail_mass_gt1 = gammainc(1 / theta, kappa, 'upper');

    v_max = max(80 / kappa, 80);
    v1 = linspace(0, 2, 10000)';
    v2 = logspace(log10(2), log10(v_max), 30000)';
    v  = [v1; v2(2:end)];

    log_fv = -kappa * v - exp(-v) / theta - kappa * log(theta) - gammaln(kappa);
    fv_raw = exp(log_fv);

    if p_le1 > realmin
        fv_trunc = fv_raw / p_le1;
    else
        fv_trunc = fv_raw;
    end
end
