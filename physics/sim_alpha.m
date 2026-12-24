function alpha = sim_alpha(hhat, A, Qerr, sv2, reg)
%SIM_ALPHA  Matrix-level coherent alpha^eff (no near-unitarity approximation).
%
%   alpha = sim_alpha(hhat, A, Qerr, sv2) uses the mismatched filter
%   G = (Bh'*Bh + sv2*I) \ Bh', Bh = Hhat*A, for each column of hhat (L x R).
%   sim_alpha(..., reg) replaces the loading sv2 in G by reg (error-aware filter).
%   sim_alpha(..., 'clmmse') uses the exact conditional LMMSE filter
%   G = Bh' / (Bh*Bh' + Qerr + sv2*I).
    if nargin < 5 || isempty(reg), reg = sv2; end
    N = size(A, 1);  R = size(hhat, 2);  I = eye(N);
    idx = mod((0:N-1)' - (0:N-1), N) + 1;
    alpha = zeros(N, R);
    hp = [hhat; zeros(N - size(hhat, 1), R)];
    exact = ischar(reg);
    for q = 1:R
        c  = hp(:, q);
        Bh = c(idx) * A;
        if exact
            G = Bh' / (Bh * Bh' + Qerr + sv2 * I);
        else
            G = (Bh' * Bh + reg * I) \ Bh';
        end
        W      = G * Bh;
        signal = abs(diag(W)).^2;
        total  = sum(abs(W).^2, 2) + real(sum((G * Qerr) .* conj(G), 2));
        noise  = sv2 * sum(abs(G).^2, 2);
        alpha(:, q) = (total - signal + noise) ./ (total + noise);
    end
end
