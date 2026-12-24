function fw_out = run_framework_exp(cfg, paths)
%RUN_FRAMEWORK_EXP  Participation-ratio and condition-number data (supplement figures).
    R = [];
    for a = cfg.sweeps.modes_alpha_grid
        for S = cfg.sweeps.modes_S_grid
            for K = cfg.sweeps.modes_K_grid
                if mod(S, 2) == 0 && mod(K, 2) == 0, continue; end
                P = mix_weights(gfdm_matrix(K, S, rrc_proto(K, S, a)));
                R(end + 1, :) = [a, S, K, 1 / sum(P(:, 1).^2), S / (1 - a / 4)]; %#ok<AGROW>
            end
        end
    end
    modes_tbl = make_tbl(R, {'rolloff', 'S', 'K', 'effmodes', 'limit'});
    write_csv(modes_tbl, fullfile(paths.data, 'modes.csv'));

    pr = cfg.sweeps.cond_pairs;  C = zeros(size(pr, 1), 5);
    for i = 1:size(pr, 1)
        S = pr(i, 1);  K = pr(i, 2);
        C(i, :) = [S, K, gcd(S, K), mod(S, 2) == 0 && mod(K, 2) == 0, ...
                   cond(gfdm_matrix(K, S, rrc_proto(K, S, cfg.sweeps.cond_alpha)))];
    end
    cond_tbl = make_tbl(C, {'S', 'K', 'gcd', 'botheven', 'cond'});
    write_csv(cond_tbl, fullfile(paths.data, 'cond.csv'));
    fw_out = struct('modes_tbl', modes_tbl, 'cond_tbl', cond_tbl);
    save(fullfile(paths.data, 'exp_framework.mat'), 'fw_out');
end
