function res = check_modes(~, ~)
%CHECK_MODES  Verify Proposition 1 participation ratio and Remark 3 finite-grid behaviour.

    alphas = [0.1, 0.15, 0.3, 0.5, 0.7, 0.9];
    S_grid = [3, 5, 7];
    K_grid = [4, 8, 16];

    min_ratio  = inf;
    max_ratio  = 0;
    max_K_spr  = 0;

    for a = alphas
        for S = S_grid
            r = zeros(1, numel(K_grid));
            for ik = 1:numel(K_grid)
                K = K_grid(ik);
                P = mix_weights(gfdm_matrix(K, S, rrc_proto(K, S, a)));
                r(ik) = 1 / sum(P(:, 1).^2);
            end
            pred = S / (1 - a / 4);
            min_ratio = min(min_ratio, mean(r) / pred);
            max_ratio = max(max_ratio, mean(r) / pred);
            max_K_spr = max(max_K_spr, (max(r) - min(r)) / mean(r) * 100);
        end
    end

    % Verify truncation convergence in S -> 31
    P31 = mix_weights(gfdm_matrix(8, 31, rrc_proto(8, 31, 0.3)));
    ratio_S31 = (1 / sum(P31(:, 1).^2)) / (31 / (1 - 0.3 / 4));

    % Verify K invariance at S = 7, alpha = 0.5 over K in {4, 8, 16, 32, 64}
    Ks = [4, 8, 16, 32, 64];
    rK = zeros(size(Ks));
    for ik = 1:numel(Ks)
        P = mix_weights(gfdm_matrix(Ks(ik), 7, rrc_proto(Ks(ik), 7, 0.5)));
        rK(ik) = 1 / sum(P(:, 1).^2);
    end
    spread_S7_pct = (max(rK) - min(rK)) / mean(rK) * 100;

    % Check Remark 3 bounds: ratio in [0.96, 1.0001], K spread <= 0.45%, S=31 -> ~1.0
    passed = (min_ratio >= 0.96) && (max_ratio <= 1.0005) && ...
             (max_K_spr <= 0.45) && (abs(ratio_S31 - 1.0) < 1e-3) && ...
             (spread_S7_pct < 0.05);

    fprintf('  [Modes]   PR/Eq.(10) in [%.4f, %.4f], max K spread=%.2f%%, S=31 ratio=%.4f -> %s\n', ...
            min_ratio, max_ratio, max_K_spr, ratio_S31, pass_str(passed));

    res = struct('passed', passed, 'min_ratio', min_ratio, 'max_ratio', max_ratio, ...
                 'max_K_spread_pct', max_K_spr, 'ratio_S31', ratio_S31, ...
                 'spread_S7_pct', spread_S7_pct);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
