function [s2, Vr] = rician_pdp(L, decay, V, normalise, K_factor)
%RICIAN_PDP  Exponential power delay profile with a common-phase LOS term, Eq. (4).
%
%   [s2, Vr] = rician_pdp(L, decay, V, normalise, K_factor)
%     - s2 : L x 1 per-component scattered variance (E[|z_r|^2] = 2*s2(r))
%     - Vr : L x 1 deterministic LOS modulus per tap
%   If K_factor >= 0 is provided, Vr is overridden by sqrt(2 * K_factor * s2)
%   so every tap shares the specified Rician K-factor.
%   If normalise is true, s2 and Vr are rescaled so sum(2*s2 + Vr.^2) = 1.

    if nargin < 2 || isempty(decay),     decay = -0.48;    end
    if nargin < 3 || isempty(V),         V = 0.1;          end
    if nargin < 4 || isempty(normalise), normalise = false; end
    if nargin < 5 || isempty(K_factor),  K_factor = -1;    end

    s2 = exp(decay * (1:L)');
    if K_factor >= 0
        Vr = sqrt(2 * K_factor * s2);
    else
        Vr = V * ones(L, 1);
    end

    if normalise
        p_tot = sum(2 * s2 + Vr.^2);
        s2 = s2 / p_tot;
        Vr = Vr / sqrt(p_tot);
    end
end
