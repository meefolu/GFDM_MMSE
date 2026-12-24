function alpha_genie = sim_alpha_genie(hhat, A, etil, sv2)
%SIM_ALPHA_GENIE  Matrix-level genie-aided alpha^eff.
%
%   Counts the realised diagonal gain as useful signal. etil is L x R x D:
%   D residual-error draws for each of the R columns of hhat, averaged over D.
    N = size(A, 1);  [L, R] = size(hhat);  D = size(etil, 3);
    idx = mod((0:N-1)' - (0:N-1), N) + 1;
    alpha_genie = zeros(N, R);
    for q = 1:R
        c  = [hhat(:, q); zeros(N - L, 1)];
        Bh = c(idx) * A;
        G  = (Bh' * Bh + sv2 * eye(N)) \ Bh';
        noise = sv2 * sum(abs(G).^2, 2);
        for m = 1:D
            c   = [hhat(:, q) + etil(:, q, m); zeros(N - L, 1)];
            W   = G * (c(idx) * A);
            sig = abs(diag(W)).^2;
            tot = sum(abs(W).^2, 2);
            alpha_genie(:, q) = alpha_genie(:, q) + (tot - sig + noise) ./ (tot + noise) / D;
        end
    end
end
