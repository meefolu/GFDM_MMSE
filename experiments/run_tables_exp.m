function tbl_out = run_tables_exp(cfg, stream_mgr, paths)
%RUN_TABLES_EXP  Data for Tables IV (non-unitarity), V (factorial) and VI (channel).
%   Output names table2..table4 are kept from the previous version of the paper.
    nR = cfg.sim.n_realizations;
    names = {'epsilon', 'Ea_sim', 'Ea_sim_ci95', 'Ea_ana', 'err_pct', 'err_ci95'};
    nom   = 1000 + find(cfg.est.snr_db_grid == 40);   % shared (3,4), 40 dB substream

    t2 = cfg.sweeps.table2_cfg;  X = zeros(size(t2, 1), 6);
    for i = 1:size(t2, 1)
        S = t2(i, 1);  K = t2(i, 2);
        if S == 3 && K == 4, id = nom; else, id = 3000 + 100 * S + K; end
        X(i, :) = cell_point(S, K, t2(i, 3), t2(i, 4), min(cfg.channel.L, S * K), ...
            cfg.sweeps.table2_sp2, cfg, nR, false, [], stream_mgr.get(id));
    end
    table2 = make_tbl([t2, X], [{'S', 'K', 'rolloff', 'freq'}, names]);
    write_csv(table2, fullfile(paths.data, 'table2.csv'));

    X = [];
    for m = 1:3
        al = [0.15, 0.15, 0.5];
        for sp2 = cfg.sweeps.table3_sp2_grid
            X(end + 1, :) = [m == 1, al(m), sp2, cell_point(3, 4, al(m), 0, cfg.channel.L, ...
                sp2, cfg, nR, m == 1, [], stream_mgr.get(nom))]; %#ok<AGROW>
        end
    end
    table3 = make_tbl(X, [{'orth', 'rolloff', 'sigp2'}, names]);
    write_csv(table3, fullfile(paths.data, 'table3.csv'));

    S4 = cfg.sweeps.table4_S;  K4 = cfg.sweeps.table4_K;  X = [];
    for Lv = cfg.sweeps.table4_L_grid
        X(end + 1, :) = [Lv, NaN, cell_point(S4, K4, cfg.sweeps.table4_alpha, 0, Lv, ...
            cfg.sweeps.table4_sp2, cfg, nR, false, [], stream_mgr.get(3200 + Lv))]; %#ok<AGROW>
    end
    % Every tap has the same K-factor here: Vr = sqrt(2*Kf*s2); total power is one.
    for i = 1:numel(cfg.sweeps.table4_Kf_grid)
        Kf = cfg.sweeps.table4_Kf_grid(i);
        X(end + 1, :) = [S4 * K4, Kf, cell_point(S4, K4, cfg.sweeps.table4_alpha, 0, S4 * K4, ...
            cfg.sweeps.table4_sp2, cfg, nR, false, Kf, stream_mgr.get(3250 + i))]; %#ok<AGROW>
    end
    table4 = make_tbl(X, [{'L', 'K_factor'}, names]);
    write_csv(table4, fullfile(paths.data, 'table4.csv'));
    tbl_out = struct('table2', table2, 'table3', table3, 'table4', table4);
    save(fullfile(paths.data, 'exp_tables.mat'), 'tbl_out');
end

function row = cell_point(S, K, a, is_freq, L, sp2, cfg, nR, is_orth, Kf, st)
    N = S * K;  dom = {'time', 'freq'};
    A = gfdm_matrix(K, S, rrc_proto(K, S, a, dom{1 + is_freq}));
    if is_orth, [U, ~, V] = svd(A); A = U * V'; end
    if isempty(Kf)
        [s2, Vr] = rician_pdp(L, cfg.channel.decay, cfg.channel.V);
    else
        [s2, Vr] = rician_pdp(L, cfg.channel.decay, [], true, Kf);
    end
    [sh2, st2] = lmmse_split(s2, sp2);
    sv2 = N / 1e4;                                     % all tables are at 40 dB
    hh  = draw_taps(Vr, cfg.channel.theta, sh2, st, nR);
    aS  = sim_alpha(hh, A, err_cov(A, st2, N), sv2);
    aA  = ana_alpha(hh, mix_weights(A), st2, sv2);
    c   = ci95_stats(mean(aS, 1));
    [e, ce] = paired_err(aA, aS);
    row = [norm(A' * A - eye(N)), c(1), c(2), mean(aA(:)), e, ce];
end
