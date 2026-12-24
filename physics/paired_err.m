function [e, ci] = paired_err(aA, aS)
%PAIRED_ERR  Relative error (%) of E[aA] against E[aS] on common channel draws,
%   with the delta-method 95% half-width of that ratio.
    x = mean(aA, 1);  y = mean(aS, 1);
    rho = mean(x) / mean(y);
    e   = (rho - 1) * 100;
    ci  = 196 * std(x - rho * y) / (mean(y) * sqrt(numel(x)));
end
