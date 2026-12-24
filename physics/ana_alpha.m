function [alpha, T, C1, Sigma] = ana_alpha(hhat, P, st2, sv2, reg)
%ANA_ALPHA  Semi-analytical alpha^eff of the coherent SINR (near-unitary A).
%
%   [alpha, T, C1, Sigma] = ana_alpha(hhat, P, st2, sv2) evaluates the mismatched
%   MMSE expression alpha = (T(1-T) + C1)/(T + C1). hhat is L x R (one estimate
%   per column) and every output is N x R.
%
%   ana_alpha(hhat, P, st2, sv2, reg) uses diagonal loading reg in the filter.
%   reg = sv2 + 2*sum(st2) is the error-aware filter, for which alpha = 1 - T.
    if nargin < 5 || isempty(reg), reg = sv2; end
    N   = size(P, 1);
    a2  = abs(fft(hhat, N, 1)).^2;
    den = a2 + reg;
    t   = a2 ./ den;
    T     = P.' * t;
    C1    = P.' * ((2 * sum(st2)) * a2 ./ den.^2);
    Sigma = P.' * (t.^2);
    noise = P.' * (sv2 * a2 ./ den.^2);
    alpha = (Sigma - T.^2 + C1 + noise) ./ (Sigma + C1 + noise);
end
