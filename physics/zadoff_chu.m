function c = zadoff_chu(Np, u, Ep)
%ZADOFF_CHU  Zadoff-Chu constant-amplitude zero-autocorrelation preamble.
%
%   c = zadoff_chu(Np, u, Ep) returns a length-Np Zadoff-Chu sequence of root u
%   with sample energy Ep (default u = 1, Ep = 1).

    if nargin < 2 || isempty(u),  u  = 1;   end
    if nargin < 3 || isempty(Ep), Ep = 1.0; end

    validateattributes(Np, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(u,  {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(Ep, {'numeric'}, {'scalar', 'positive'});

    n = (0:Np-1)';
    if mod(Np, 2) == 0
        c = sqrt(Ep) * exp(-1i * pi * u * (n.^2) / Np);
    else
        c = sqrt(Ep) * exp(-1i * pi * u * (n .* (n + 1)) / Np);
    end
end
