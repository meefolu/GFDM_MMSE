function stream_mgr = init_rng_streams(cfg)
%INIT_RNG_STREAMS  Create an isolated deterministic RandStream substream manager.
%
%   stream_mgr = init_rng_streams(cfg) creates MRG32k3a RandStream objects
%   seeded from cfg.rng.master_seed. Callers request isolated substreams via
%   stream_mgr.get(substream_id) without ever modifying MATLAB's global RNG.
%
%   Substream Allocation Map (collision-free across all checks & experiments):
%     100 - 199   : Automated validation checks (weights, snr, appendix, td, rng)
%     1000 - 1999 : (S,K) = (3,4), L = 12, one substream per SNR index. Shared by
%                   the main grid, pilot budget, Tables II-V and roll-off study,
%                   so that each operating point has one simulated value.
%     2100 - 2199 : Residual-error draws of the genie-aided check
%     3000 - 3099 : Table IV, configurations other than (3,4)
%     3200 - 3299 : Table VI (delay spread & Rician K-factor sweeps)
%     3300 - 3399 : Table VII (larger blocks)

    stream_mgr.generator   = cfg.rng.generator;
    stream_mgr.master_seed = cfg.rng.master_seed;
    stream_mgr.get         = @(substream_id) new_substream(cfg.rng, substream_id);
end

function s = new_substream(rng_cfg, substream_id)
    validateattributes(substream_id, {'numeric'}, {'scalar', 'integer', 'positive'});
    if exist('OCTAVE_VERSION', 'builtin')
        randn('state', rng_cfg.master_seed + 1e6 * double(substream_id));
        s = struct('substream', substream_id);
    else
        % A new object per request: RandStream is a handle class, so returning one
        % shared object would make two "independent" streams aliases of each other.
        s = RandStream(rng_cfg.generator, 'Seed', rng_cfg.master_seed);
        s.Substream = double(substream_id);
    end
end
