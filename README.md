# Manuscript: Semi-analytical SINR characterisation for GFDM with mismatched MMSE detection over Rician fading channels
## Author: Kayode Popoola, PhD


Regenerates every table and data figure of the paper.

```matlab
run_all();                          % validation, simulation, tables, figures (50,000 realisations)
run_all('n_realizations', 500);     % quick check (Table VII still dominates the run time)
```

Results go to `output/run_<timestamp>/{data,tables,figures}`.

| Folder | Contents |
|---|---|
| `config` | parameters (`build_config.m`) and isolated random substreams |
| `physics` | waveform, channel, estimator, matrix simulator, closed-form expressions |
| `validation` | nine automated checks, run before any simulation |
| `experiments` | main grid, pilot budget, genie comparison, roll-off, Tables III to VII |
| `tables`, `figures` | output from saved data only |


