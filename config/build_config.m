function cfg = build_config(varargin)
%BUILD_CONFIG  Single authoritative configuration factory for the GFDM mismatched-MMSE study.
%
%   cfg = build_config() returns the nominal parameters of Table I and all
%   experiment/validation sweep grids defined in the manuscript.
%
%   cfg = build_config('sim.n_realizations', 200, 'waveform.alpha', 0.5)
%   overrides nested fields via dot-separated paths and refreshes derived fields.

    % -------------------------------------------------------------------------
    % 1. Nominal GFDM Waveform Parameters (Table I, Section II-A)
    % -------------------------------------------------------------------------
    cfg.waveform.S           = 3;       % Number of subsymbols [-]
    cfg.waveform.K           = 4;       % Number of subcarriers [-]
    cfg.waveform.alpha       = 0.15;    % RRC prototype roll-off factor [-]
    cfg.waveform.proto_domain = 'time'; % 'time' (default manuscript) or 'freq'
    cfg.waveform.M_qam       = 16;      % Square M-QAM modulation order [-]

    % -------------------------------------------------------------------------
    % 2. Rician Multipath Channel Parameters (Table I, Section II-B)
    % -------------------------------------------------------------------------
    cfg.channel.L       = 12;           % Number of channel taps [-]
    cfg.channel.decay   = -0.48;        % Exponential PDP decay exponent [-]
    cfg.channel.V       = 0.1;          % Common LOS modulus across all taps [-]
    cfg.channel.theta   = pi / 4;       % Common LOS phase across all taps [rad]

    % -------------------------------------------------------------------------
    % 3. Channel Estimation & Operating SNR Grids (Table I, Section VII)
    % -------------------------------------------------------------------------
    cfg.est.sp2_grid    = [0, 1e-3, 1e-2, 1e-1]; % Pilot-noise variance grid [-]
    cfg.est.snr_db_grid = 10:5:40;               % Block transmit SNR p [dB]
    cfg.est.NpEp_grid   = [6, 60];               % Fixed pilot-energy budget grid [-]
    cfg.est.budget_snr_db_grid = 10:5:60;        % Extended to show the asymptotic loss [dB]

    % -------------------------------------------------------------------------
    % 4. Monte Carlo & Sweep Grids (Sections VI & VII, Tables II-VII, Figs. 2-8)
    % -------------------------------------------------------------------------
    cfg.sim.n_realizations       = 50000; % Every figure and table
    cfg.sim.n_error_draws_genie  = 2;     % Residual-error draws per estimate (genie check)
    cfg.sim.n_mc_snr_check       = 20000;% Monte Carlo draws for Eq. (8) verification

    % Table IV (Non-unitarity sweep: [S, K, alpha, domain]; domain 0 = time, 1 = freq)
    cfg.sweeps.table2_cfg = [ ...
        3, 4, 0.10, 0; 3, 4, 0.50, 0; 3, 4, 0.90, 0; ...
        5, 8, 0.10, 0; 5, 8, 0.50, 0; 5, 8, 0.90, 0; ...
        7, 8, 0.50, 0; ...
        3, 4, 0.30, 1; 3, 4, 0.50, 1; 5, 8, 0.20, 1; 5, 8, 0.50, 1];
    cfg.sweeps.table2_sp2    = 1e-2;
    cfg.sweeps.table2_snr_db = 40;

    % Table V (Factorial control: orthonormalised vs roll-off 0.15 vs 0.5)
    cfg.sweeps.table3_sp2_grid = [0, 1e-2, 1e-1];
    cfg.sweeps.table3_snr_db   = 40;

    % Table VI (Delay spread L/N and Rician K-factor sweeps at S=3, K=8)
    cfg.sweeps.table4_S       = 3;
    cfg.sweeps.table4_K       = 8;
    cfg.sweeps.table4_alpha   = 0.15;
    cfg.sweeps.table4_sp2     = 1e-2;
    cfg.sweeps.table4_snr_db  = 40;
    cfg.sweeps.table4_L_grid  = [24, 12, 6, 4];
    cfg.sweeps.table4_Kf_grid = [0, 0.5, 2, 10, 100];

    % Fig. 7 (Participation ratio grid)
    cfg.sweeps.modes_alpha_grid = [0.1, 0.5, 0.9];
    cfg.sweeps.modes_S_grid     = 2:9;
    cfg.sweeps.modes_K_grid     = [4, 8, 16];

    % Fig. 8 (Condition number pairs [S, K] at roll-off 0.5)
    cfg.sweeps.cond_alpha = 0.5;
    cfg.sweeps.cond_pairs = [ ...
        2, 4; 4, 4; 4, 6; 6, 6; ...
        3, 4; 5, 8; 3, 6; 5, 10; ...
        6, 9; 9, 6; 7, 8; 3, 16; ...
        5, 4; 9, 4; 7, 4];

    % -------------------------------------------------------------------------
    % 5. Central Random Number Generator Specification
    % -------------------------------------------------------------------------
    cfg.rng.generator   = 'mrg32k3a';
    cfg.rng.master_seed = 20260415;

    % Apply optional dot-path overrides
    if mod(numel(varargin), 2) ~= 0
        error('build_config:InvalidArgs', 'Overrides must be name-value pairs.');
    end
    for k = 1:2:numel(varargin)
        cfg = set_nested_field(cfg, varargin{k}, varargin{k + 1});
    end

    % Compute and validate derived parameters
    cfg = refresh_derived(cfg);
end

function cfg = set_nested_field(cfg, path_str, val)
    parts = strsplit(path_str, '.');
    if numel(parts) < 2
        error('build_config:InvalidPath', ...
              'Use section.field override syntax (e.g. ''sim.n_realizations''), got ''%s''.', path_str);
    end
    s = struct('type', repmat({'.'}, 1, numel(parts)), 'subs', parts);
    try
        builtin('subsref', cfg, s);
    catch
        error('build_config:UnknownField', 'Unknown configuration field ''%s''.', path_str);
    end
    cfg = builtin('subsasgn', cfg, s, val);
end

function cfg = refresh_derived(cfg)
    validateattributes(cfg.waveform.S, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(cfg.waveform.K, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(cfg.waveform.alpha, {'numeric'}, {'scalar', '>=', 0, '<=', 1});
    validateattributes(cfg.channel.L, {'numeric'}, {'scalar', 'integer', 'positive'});
    validateattributes(cfg.sim.n_realizations, {'numeric'}, {'scalar', 'integer', 'positive'});

    N = cfg.waveform.S * cfg.waveform.K;
    if cfg.channel.L > N
        error('build_config:InvalidDelaySpread', ...
              'Channel length L (%d) must not exceed block length N = S*K (%d).', cfg.channel.L, N);
    end

    cfg.derived.N = N;
    s2 = exp(cfg.channel.decay * (1:cfg.channel.L)');
    Vr = cfg.channel.V * ones(cfg.channel.L, 1);
    cfg.derived.total_channel_power = sum(2 * s2 + Vr.^2);
    cfg.derived.K_factor_min = (Vr(1)^2) / (2 * s2(1));
    cfg.derived.K_factor_max = (Vr(end)^2) / (2 * s2(end));
end
