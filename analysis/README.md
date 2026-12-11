# Results analysis

Turns the raw campaign files into tables and figures.

## Setup and run

```sh
cd analysis
uv sync
uv run analysis
```

Everything is regenerated from:

- `results/samples.csv` (one row per measured run)
- `results/phases.csv` (one row per run and preprocessing phase)
- `results/meta.csv` (structural `STAT` lines)

Outputs go to `analysis/out/`:

| File | Contents |
| --- | --- |
| `timings.csv` | one row per configuration: n, median, mean, std, p10, p90, min, max, CV, self/sequential speed-up and efficiency |
| `structural.csv` | `|V|`, `|E|`, `T(G)`, `d(v)`, `d+(v)`, `sqrt(2m)`, `W = sum d+ d` for the three orientations |
| `schedule_p16.csv` | the full schedule/chunk grid at `p = 16` |
| `preprocessing.csv` | median preprocessing time per variant and thread count |
| `preprocessing_phases.csv` | median time of every preprocessing phase per configuration |
| `preprocessing_phase_summary.csv` | phase-group medians across graphs at `p = 1, 16` |
| `breakeven.csv` | extra degree-orientation preprocessing vs counting time saved per run |
| `fig_*.png`, `fig_*.svg` | thread scaling, speed-up, efficiency, schedules, orientation, cost model, preprocessing, break-even |

## Definitions

- `median` and `p90` are over the measured repetitions; `p90` uses linear
  interpolation (numpy default).
- `speedup_self = median(p=1, same variant)/median(p)`.
- `speedup_seq = median(seq-*, p=1)/median(p)` with the matching orientation
  (`seq-degree`, `seq-id`, `seq-degree-desc`).
- `efficiency = speedup / p`.
- `W = sum_v d+(v) d(v)` is the merge-step cost model from the report.

## Coverage gaps in the current campaign

- `wiki-Talk` has 10 repetitions (others 15); `omp-id` and
  `omp-degree-desc` on `wiki-Talk` only at `p = 1, 4, 16`.
- The schedule/chunk sweep is only at `p = 16`; `guided` was only measured
  with chunk 64.
- There is no flat-degree control graph.
