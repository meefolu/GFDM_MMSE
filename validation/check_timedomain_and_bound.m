function res = check_timedomain_and_bound(cfg, stream_mgr)
%CHECK_TIMEDOMAIN_AND_BOUND  Verify Section VII-B CP convolution equivalence,
%   perfect-CSI MMSE identity, and Theorem 3 uniform error bound B(eps).

    N = cfg.derived.N;
    L = cfg.channel.L;
    A = gfdm_matrix(cfg.waveform.K, cfg.waveform.S, ...
                    rrc_proto(cfg.waveform.K, cfg.waveform.S, cfg.waveform.alpha));
    [s2, Vr] = rician_pdp(L, cfg.channel.decay, cfg.channel.V);
    st = stream_mgr.get(104);

    % 1. Section VII-B: Time-domain CP insertion + linear conv + CP removal == H*A*d
    Lcp = L; % >= L - 1
    max_cp_diff = 0;
    for q = 1:50
        h = draw_taps(Vr, cfg.channel.theta, s2, st);
        d = (stream_randn(st, N, 1) + 1i * stream_randn(st, N, 1)) / sqrt(2);
        x = A * d;
        x_cp = [x(end - Lcp + 1 : end); x];
        y_full = conv(h, x_cp);
        y_td = y_full(Lcp + 1 : Lcp + N);
        y_circ = circulant_matrix([h; zeros(N - L, 1)]) * x;
        max_cp_diff = max(max_cp_diff, norm(y_td - y_circ, inf));
    end

    % 2. Section VII-D: Perfect-CSI identity gamma_n = 1/[(I + B'*B/sv2)^(-1)]_nn - 1
    sv2 = N / 1e4;
    h0 = draw_taps(Vr, cfg.channel.theta, s2, st);
    al_sim = sim_alpha(h0, A, zeros(N, N), sv2);
    H0 = circulant_matrix([h0; zeros(N - L, 1)]);
    B0 = H0 * A;
    al_cov = real(diag((eye(N) + (B0' * B0) / sv2) \ eye(N)));
    max_pcsi_diff = max(abs(al_sim - al_cov));

    % 3. Theorem 3: Uniform bound B(eps) at eps = 0.01, 0.05 and numerical perturbation test
    B_001 = eigenmode_bound(0.01);
    B_005 = eigenmode_bound(0.05);

    % Perturb a unitary matrix to achieve eps ~ 0.04 and test |alpha - alpha_hat| <= B(eps)
    [U, ~, Vm] = svd(A);
    Au = U * Vm';
    E_pert = stream_randn(st, N, N) + 1i * stream_randn(st, N, N);
    E_pert = 0.02 * E_pert / norm(E_pert, 2);
    A_near = Au + E_pert;
    eps_near = norm(A_near' * A_near - eye(N), 2);
    B_near = eigenmode_bound(eps_near);
    P_near = mix_weights(A_near);
    al_exact_n = sim_alpha(h0, A_near, zeros(N, N), sv2);
    al_ana_n   = ana_alpha(h0, P_near, zeros(L, 1), sv2);
    bound_holds = all(abs(al_exact_n - al_ana_n) <= B_near + 1e-12);

    passed = (max_cp_diff < 1e-13) && (max_pcsi_diff < 1e-13) && ...
             (abs(B_001 - 0.030) < 1e-3) && (abs(B_005 - 0.162) < 2e-3) && bound_holds;

    fprintf('  [TD/Bnd]  CP diff=%.2e, pCSI id=%.2e, B(0.01)=%.3f, B(0.05)=%.3f -> %s\n', ...
            max_cp_diff, max_pcsi_diff, B_001, B_005, pass_str(passed));

    res = struct('passed', passed, 'max_cp_diff', max_cp_diff, ...
                 'max_pcsi_diff', max_pcsi_diff, 'B_001', B_001, ...
                 'B_005', B_005, 'bound_holds', bound_holds);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
