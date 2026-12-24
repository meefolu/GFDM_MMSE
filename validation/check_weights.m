function res = check_weights(cfg, stream_mgr)
%CHECK_WEIGHTS  Verify Lemma 1 closed form and Corollary 1 subsymbol invariance.

    S = cfg.waveform.S;
    K = cfg.waveform.K;
    N = cfg.derived.N;
    g = rrc_proto(K, S, cfg.waveform.alpha, cfg.waveform.proto_domain);
    A = gfdm_matrix(K, S, g);
    P = mix_weights(A);

    % Lemma 1 explicit formula: pi_{j,(s,k)} = |Ghat[(j - k*S) mod N]|^2 / N
    Gh = fft(g);
    Pc = zeros(N, N);
    col = 0;
    for s = 0:S-1
        for k = 0:K-1
            col = col + 1;
            idx = mod((0:N-1)' - k * S, N) + 1;
            Pc(:, col) = (abs(Gh(idx)).^2) / N;
        end
    end

    max_diff_lemma1 = max(abs(P(:) - Pc(:)));
    max_colsum_err  = max(abs(sum(P, 1) - 1));

    % Corollary 1: subsymbol invariance of alpha^eff over s at fixed k
    [s2, Vr] = rician_pdp(cfg.channel.L, cfg.channel.decay, cfg.channel.V);
    [sh2, st2] = lmmse_split(s2, 1e-2);
    Qerr = err_cov(A, st2, N);
    sv2  = N / 1e4;
    st   = stream_mgr.get(101);
    max_subsym_spread = 0;
    for q = 1:200
        hh = draw_taps(Vr, cfg.channel.theta, sh2, st);
        al = sim_alpha(hh, A, Qerr, sv2);
        M  = reshape(al, K, S)'; % rows = s, cols = k
        max_subsym_spread = max(max_subsym_spread, max(max(M, [], 1) - min(M, [], 1)));
    end

    passed = (max_diff_lemma1 < 1e-13) && (max_colsum_err < 1e-13) && (max_subsym_spread < 1e-13);

    fprintf('  [Weights] Lemma 1 max|diff|=%.2e, colsum err=%.2e, Cor.1 spread=%.2e -> %s\n', ...
            max_diff_lemma1, max_colsum_err, max_subsym_spread, pass_str(passed));

    res = struct('passed', passed, 'max_diff_lemma1', max_diff_lemma1, ...
                 'max_colsum_err', max_colsum_err, 'max_subsym_spread', max_subsym_spread);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
