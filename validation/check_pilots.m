function res = check_pilots(cfg, ~)
%CHECK_PILOTS  Restored Review Item 3: verify preamble observation matrix Eqs. (18)-(21).
%
%   Verifies:
%     1. Zadoff-Chu preamble satisfies P'*P = Np*Ep*I_L to <= 5e-15 and cond(P) = 1
%        for Np in {12, 16, 31} and L in {8, 12} (Eq. 20).
%     2. Period-2 sequence at Np = L = 12 gives rank(P) = 2 < L (identifiability fails).
%     3. Np = 12, L = 13 gives rank(P) = 12 < L (dimensional failure).
%     4. Preamble-energy mapping Eq. (21): at SNR = 20 dB, N = 12,
%        sp2 in {1e-1, 1e-2, 1e-3} maps to Np*Ep = {0.6, 6, 60}.

    Np_grid = [12, 16, 31];
    L_grid  = [8, 12];
    Ep      = 1.0;

    max_rel_err = 0;
    max_cond    = 1;
    for Np = Np_grid
        c_zc = zadoff_chu(Np, 1, Ep);
        for L = L_grid
            P = pilot_matrix(c_zc, L);
            G = P' * P;
            rel_err = norm(G - (Np * Ep) * eye(L), 'fro') / norm((Np * Ep) * eye(L), 'fro');
            max_rel_err = max(max_rel_err, rel_err);
            max_cond    = max(max_cond, cond(P));
        end
    end

    % Period-2 sequence at Np = L = 12
    c_per2 = repmat([1; 1i], 6, 1); % non-zero-mean unit-modulus period-2 sequence (rank 2)
    rank_per2 = rank(pilot_matrix(c_per2, 12));

    % Dimensional failure: Np = 12, L = 13
    rank_short = rank(pilot_matrix(zadoff_chu(12, 1, 1.0), 13));

    % Eq. (21) preamble energy mapping at 20 dB, N = 12
    sv2_20dB = cfg.derived.N / 10^(20 / 10);
    sp2_chk  = [1e-1, 1e-2, 1e-3];
    NpEp_map = sv2_20dB ./ (2 * sp2_chk);
    map_err  = max(abs(NpEp_map - [0.6, 6.0, 60.0]));

    passed = (max_rel_err < 5e-15) && (abs(max_cond - 1) < 1e-13) && ...
             (rank_per2 == 2) && (rank_short == 12) && (map_err < 1e-12);

    fprintf('  [Pilots]  ZC rel err=%.2e, cond=%.12f, rank(per2)=%d, rank(12x13)=%d -> %s\n', ...
            max_rel_err, max_cond, rank_per2, rank_short, pass_str(passed));

    res = struct('passed', passed, 'max_zc_rel_err', max_rel_err, 'max_zc_cond', max_cond, ...
                 'rank_per2', rank_per2, 'rank_short', rank_short, 'NpEp_20dB', NpEp_map);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
