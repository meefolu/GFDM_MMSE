function res = check_rng_isolation(cfg, stream_mgr)
%CHECK_RNG_ISOLATION  Verify bit-for-bit substream reproducibility, independence,
%   order invariance, and strict invariance of MATLAB's global RNG state.

    [s2, Vr] = rician_pdp(cfg.channel.L, cfg.channel.decay, cfg.channel.V);

    is_oct = exist('OCTAVE_VERSION', 'builtin') > 0;
    if ~is_oct, g_before = rng; end

    % Same substream produces bit-for-bit identical draws
    h1a = draw_taps(Vr, cfg.channel.theta, s2, stream_mgr.get(150), 10);
    h2  = draw_taps(Vr, cfg.channel.theta, s2, stream_mgr.get(151), 10);
    h1b = draw_taps(Vr, cfg.channel.theta, s2, stream_mgr.get(150), 10);

    if ~is_oct, g_after = rng; end
    % Two substreams held at the same time must not alias one another
    if ~is_oct
        sa = stream_mgr.get(150); sb = stream_mgr.get(151); %#ok<NASGU>
        no_alias = isequal(draw_taps(Vr, cfg.channel.theta, s2, sa, 10), h1a);
    else
        no_alias = true;
    end

    same_exact   = isequal(h1a, h1b);
    diff_streams = ~isequal(h1a, h2);
    global_clean = is_oct || (isequal(g_before.State, g_after.State) && strcmp(g_before.Type, g_after.Type));

    passed = same_exact && diff_streams && global_clean && no_alias;

    fprintf('  [RNG]     repro=%d, distinct=%d, global_invariant=%d -> %s\n', ...
            same_exact, diff_streams, global_clean, pass_str(passed));

    res = struct('passed', passed, 'same_exact', same_exact, ...
                 'diff_streams', diff_streams, 'global_clean', global_clean);
end

function s = pass_str(ok)
    if ok, s = 'PASS'; else, s = 'FAIL'; end
end
