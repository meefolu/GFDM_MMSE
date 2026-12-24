function tbl = run_prior_rule_exp(cfg, stream_mgr, paths)
%RUN_PRIOR_RULE_EXP  Perfect-CSI check of the circulant rule of the prior GFDM-MMSE analyses.
%
%   Prior rule:  alpha = (1/N) sum_j 1/(1 + |chi_j|^2 |lambda_j|^2 / sv2), with chi_j the
%   eigenvalues of A. The assignment of chi to lambda is averaged over all N^2 pairs,
%   which is what the symmetrised eigenvalue density of those analyses implies.
    N = cfg.derived.N;  S = cfg.waveform.S;  K = cfg.waveform.K;
    [s2, Vr] = rician_pdp(cfg.channel.L, cfg.channel.decay, cfg.channel.V);
    X = [];
    for a = [0.15, 0.9]
        A = gfdm_matrix(K, S, rrc_proto(K, S, a));
        P = mix_weights(A);  chi2 = abs(eig(A)).^2;
        for snr = [10, 20, 30, 40]
            sv2 = N / 10^(snr / 10);
            hh = draw_taps(Vr, cfg.channel.theta, s2, stream_mgr.get(1000 + (snr - 5) / 5), cfg.sim.n_realizations);
            sim = sim_alpha(hh, A, zeros(N), sv2);
            lam2 = abs(fft(hh, N, 1)).^2;
            pr = 0;
            for j = 1:N, pr = pr + mean(mean(1 ./ (1 + chi2(j) * lam2 / sv2))) / N; end
            un = mean(mean(1 ./ (1 + lam2 / sv2)));
            ex = ana_alpha(hh, P, 0 * s2, sv2);
            m = mean(sim(:));
            X(end + 1, :) = [a, snr, m, 100 * ([pr, un, mean(ex(:))] / m - 1)]; %#ok<AGROW>
        end
    end
    tbl = make_tbl(X, {'rolloff', 'snr', 'Ea_sim', 'err_prior', 'err_unif', 'err_exact_wt'});
    write_csv(tbl, fullfile(paths.data, 'prior_rule.csv'));
    save(fullfile(paths.data, 'exp_prior.mat'), 'tbl');
end
