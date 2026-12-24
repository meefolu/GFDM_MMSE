function run_all_experiments(cfg, stream_mgr, paths)
%RUN_ALL_EXPERIMENTS  Orchestrate all simulation campaigns and persist metadata.

    t0 = tic;

    % Persist configuration and seed metadata before running
    save_json_file(fullfile(paths.data, 'config.json'), cfg);
    seed_meta = struct('generator', cfg.rng.generator, 'master_seed', cfg.rng.master_seed, ...
                       'n_realizations', cfg.sim.n_realizations);
    save_json_file(fullfile(paths.data, 'seeds.json'), seed_meta);

    fprintf('  [1/3] Running main validation, pilot-budget, and auxiliary checks...\n');
    run_validation_exp(cfg, stream_mgr, paths);

    run_prior_rule_exp(cfg, stream_mgr, paths);
    fprintf('  [2/3] Running framework participation-ratio and condition-number sweeps...\n');
    run_framework_exp(cfg, paths);

    fprintf('  [3/3] Running Tables IV-VI and larger blocks (Table VII, slow)...\n');
    run_tables_exp(cfg, stream_mgr, paths);
    run_blocksize_exp(cfg, stream_mgr, paths);

    if exist('OCTAVE_VERSION', 'builtin')
        env_str = ['GNU Octave ' OCTAVE_VERSION];
    else
        env_str = ['MATLAB R' version('-release')];
    end
    meta = struct('environment', env_str, ...
                  'timestamp', datestr(now, 'yyyy-mm-dd HH:MM:SS'), ...
                  'runtime_s', toc(t0), ...
                  'master_seed', cfg.rng.master_seed, ...
                  'n_realizations', cfg.sim.n_realizations);
    save_json_file(fullfile(paths.data, 'metadata.json'), meta);
    save(fullfile(paths.data, 'cfg_snapshot.mat'), 'cfg', 'meta');
end

function save_json_file(filepath, data)
    fid = fopen(filepath, 'w');
    assert(fid ~= -1, 'run_all_experiments:FileOpen', 'Cannot open %s for writing.', filepath);
    fprintf(fid, '%s', jsonencode(data));
    fclose(fid);
end
