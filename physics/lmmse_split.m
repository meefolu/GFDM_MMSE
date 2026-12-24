function [sh2, st2] = lmmse_split(s2, sp2)
%LMMSE_SPLIT  LMMSE tap variance decomposition, Lemma 2, Eq. (13).
%
%   [sh2, st2] = lmmse_split(s2, sp2) returns:
%     sh2 = s2.^2 ./ (s2 + sp2)    (per-component variance of estimate hhat)
%     st2 = s2 .* sp2 ./ (s2 + sp2)(per-component variance of residual error)
%   satisfying sh2 + st2 = s2. sp2 = 0 yields perfect CSI (sh2 = s2, st2 = 0).

    validateattributes(sp2, {'numeric'}, {'scalar', 'nonnegative'});
    if sp2 == 0
        sh2 = s2;
        st2 = zeros(size(s2));
    else
        sh2 = (s2.^2) ./ (s2 + sp2);
        st2 = (s2 * sp2) ./ (s2 + sp2);
    end
end
