# fastkar-identifiability

Pan-cancer **local karyotype identifiability** with [fastKar](https://github.com/ieshghi/fastKar),
as in Fig. 4 of *The identifiability frontier of cancer karyotype assembly*.

For each rearrangement event in a cohort's genome graphs: draw a random truth karyotype, collect the
99 karyotypes nearest to it by edit distance among those within 1-3 local swaps at footprint nodes, simulate 100 noisy observations of the
truth per assay (Hi-C; long reads at 100 kb and 10 Mb; all at 10x), and record
**P(MLE = truth)**, the probability that each assay's maximum-likelihood karyotype is the truth
(ties broken uniformly; chance = 1 / number of candidates). Everything is simulated from the graphs:
no sequencing data are needed.

## Input

A pairs table (`.rds`, or tab-separated text) with one row per sample and columns

| column | content |
|---|---|
| `pair` | sample id |
| `complex` | path to a gGnome graph `.rds` with events annotated: `$meta$events` with `type`, `footprint`, `ev.id` (`gGnome::events()` output, as in JaBbA `complex.rds`) |

Any genome build and chromosome naming works: footprints are clipped to each graph's own
primary chromosomes (1-22, X, Y, with or without `chr`).

## Setup (once per cluster)

Needs R >= 4.3 with a C++ compiler, Slurm and [Flow](https://github.com/mskilab-org/Flow).

1. Edit the block at the top of `env.sh`: how to get R (e.g. `module load R/4.3.3`) and
   `FASTKAR_R_LIB`, the R library this pipeline installs into (default `~/R/fastkar-identifiability`,
   kept separate from your own library).
2. Install fastKar and its GitHub dependencies (gUtils, gTrack, skitools, gGnome, GxG) at the pinned
   commits in `install.R`; CRAN/Bioconductor dependencies come along:
   ```bash
   source env.sh && Rscript install.R          # add --flow to install Flow too
   ```

## Run

Edit `config.R` (pairs table, cohort name, output directory; analysis settings default to the
manuscript's CCLE run, with a newer Hi-C model; see Reproducibility), then:

```bash
source env.sh
Rscript scripts/01_events.R        # event table from the graphs -> <out_dir>/<run_tag>/events.rds
Rscript scripts/smoke_test.R       # 2 cheap events locally, a few minutes: checks install and inputs
Rscript scripts/02_submit.R --dry-run   # plan jobs, build the Flow job, submit nothing
Rscript scripts/02_submit.R        # submit
Rscript scripts/02_submit.R        # later: rerun failed jobs one memory tier up (finished events are kept)
Rscript scripts/03_analyze.R       # any time: collect finished events, tables and plots
```

All scripts take `--config=<file>` to use another config file.

### Running a chosen set of events

To run only some events, e.g. those overlapping a gene set or called by another method, list them
in an events table and point `events_file` in `config.R` at it:

```r
events_file = '/path/to/my_events.tsv'   # NULL (default) = all events
```

The table (`.rds` or tab-separated text) has one row per event:

| column | content |
|---|---|
| `pair` | sample id, as in the pairs table |
| `ev.id` | the event's id in that sample's graph (`gg$meta$events$ev.id`) |
| any others | optional annotations, e.g. `group`, carried into the results |

```
pair	ev.id	group
G32831.LU99	5	focal
G32831.HCC38	17	focal
G32831.PA-TU-8988T	31	control
```

Every listed event must be in its graph's `$meta$events`; `01_events.R` stops and lists any that
are not, saying whether the `pair` is missing from the pairs table or the `ev.id` from the graph.
The rest of the pipeline is unchanged (`smoke_test.R`, `02_submit.R`, `03_analyze.R`).

- **Same ids, seeds and results as a full run.** Event ids and seeds are assigned over all events in
  the pairs table before the list is applied, so a listed event gets exactly the result it would get
  in a full run with the same pairs table and `sample_seed` (and can be compared or merged with one).
- **`exclude_types` does not apply to listed events**: a listed `dup`, `del`, `tra` or `inv` is run
  (with id `<pair>_event_x<n>`, as it has no id in a full run).
- **`event_subset_n`** still works and samples from the listed events.
- **Annotations.** Extra columns are saved as `event_annotations.rds/.tsv` and joined onto
  `event_summary.rds/.tsv` by `03_analyze.R`, e.g. to compare groups.
- **Use a new `run_tag` for each event set.** `01_events.R` keeps an existing event table and
  `02_submit.R` reuses a saved job plan, so changing the list under an existing `run_tag` does nothing
  unless you start a new run directory.

### Several truths per event (optional)

Set `truth_indices` in `config.R` (e.g. `1:10`) to run each event once per truth index. Each index
gets its own seed (from `sample_seed`, the event id and the index), and that seed drives the whole
run of that truth: the truth draw, the candidate sampling and the observation noise. Truth 1 uses
the one-truth seed, so a one-truth run's results are truth 1 and `truth_indices = 2:10` adds nine
truths to it (run under a new `run_tag`, since a saved job plan is reused, and join the two runs' tables by
hand: the one-truth checkpoints have no `truth_index`). With `truth_graph_dir` (add it to `settings`
in `config.R`: a folder of phased graphs `<pair>.rds`), truth k is drawn on the phased graph and mapped, so it is the
same karyotype on every graph version. Checkpoints are `events/<event_id>_truth<k>.rds`; `picks`,
`meta` and `event_summary` carry `truth_index`, and `03_analyze.R` also writes
`event_summary_truth_mean.rds/.tsv` (P averaged over truths, which its plots use).
`batch_prefix` names the jobs (`<prefix>m<mem>_<n>`), so runs that share the Slurm queue keep
distinct job names.

### Outputs (`<out_dir>/<run_tag>/`)

| file | content |
|---|---|
| `events.rds/.tsv` | events analysed (one row per event; `event_id = <pair>_event_<n>`, per-event `seed`) |
| `event_annotations.rds/.tsv` | extra columns of the events table, by `event_id` (only with `events_file`) |
| `plan_*.rds`, `bundles/`, `settings.rds` | job plan, per-job event bundles, analysis settings |
| `flow/fastkar_local_identifiability/<job>/events/<event_id>.rds` | per-event result: `picks`, `meta`, `edit`, `swaps`, `hap` (haploid signatures), `nll` (NLL matrices, truth = column 1) |
| `picks.rds` | one row per event x assay x observation (truth rank, ties, `p_pick`) |
| `event_summary.rds/.tsv` | one row per event x assay (x `truth_index` with several truths): `p_pick` = P(MLE = truth), `chance` = 1 / `n_hap`, `n_cand`, `n_hap`, `unique_walk`, plus any event annotations |
| `event_summary_truth_mean.rds/.tsv` | only with several truths: per event x assay, `p_pick` mean, sd, min and max over truths (used by the plots) |
| `plots/identifiability_by_type.pdf` | P(MLE = truth) by event type and assay |
| `plots/identifiability_figure.pdf` | manuscript Fig. 4 layout |

Picks are scored on haploid solutions: after scoring, candidates that differ only in h1/h2 labels (allelic/fixed-phase graphs) are collapsed into one solution with their best NLL, so a label swap of the truth is not a miss (`n_hap` solutions out of `n_cand` candidates). Events whose footprint admits only one haploid karyotype (`unique_walk`) count as P = 1 for every assay.

## Cluster resources

Jobs run bundles of events serially at `mc_cores` (default 4) cores. Memory tier and runtime per event
are estimated from its type, using the CCLE run (`resources/ccle_event_resources.tsv`: per-type
median / 90th percentile / max minutes and parent-process RSS at 4 cores, 2233 events); see the
cluster block in `config.R`. Underestimates are handled by rerunning `02_submit.R`, which resubmits
failed jobs one memory tier up with twice the time; finished events are checkpointed and not redone.
On CCLE (2239 events) the plan is 242 jobs, ~500 estimated job-hours (the estimate is conservative).

## Layout

```
config.R                 run configuration (edit per cohort; optional events_file)
env.sh                   cluster environment (edit per cluster)
install.R                pinned package install
R/worker.R               runs one bundle of events (called by the Flow module or smoke_test.R)
R/common.R               helpers shared by the scripts
scripts/01_events.R      event table
scripts/02_submit.R      plan, submit, rerun
scripts/03_analyze.R     collect, summarise, plot
scripts/smoke_test.R     local test on a few events
flow/                    Flow module (run.sh -> R/worker.R) and no-op Flow profile
resources/               CCLE per-type runtime/memory
```

## Reproducibility

This version pins fastKar `b09967e` (same results as `a095d7f` on 8 CCLE events of different types). **Use a new `run_tag`: results from it should not be mixed with those of earlier
pins.** Changes since the previous pin, `63da9d4`:
- Candidates: the same event and seed give the same truth but different neighbours, because sampling no longer runs in
  forked walkers. For the same reason results no longer depend on `mc_cores`.
- Hi-C scores leave out the diagonal pixels, and candidate maps are no longer rescaled to the noisy map's total.
- There is one contact-conserving Hi-C model. `alpha` absent (or `NULL`) in `settings` now means GM12878's 0.325, and
  `conserve` absent means `TRUE`; `conserve = FALSE` gives a constant background proportional to copy number.
- `edit_mode` is gone (always `'fragment'`), as `graph_mode` was before (always `'full'`): drop both from older configs.
  `R/worker.R` ignores them in settings saved by earlier runs if they have those values, and stops otherwise.

`63da9d4` had already changed the Hi-C model from that of `fe6b5b5`, the version behind the manuscript's CCLE run
`ccle_v5_local_nearest`:
- the parameters are retrained on GM12878 kept bins, genome-wide (fastKar `scripts/modeltraining.R`; retrained again in
  `34406de` with the new depth estimator);
- the distance kernel is integrated over each pixel;
- the fixed background fraction model: every copy-bp has the same total contacts, a fraction `alpha` of all contacts
  is background, spread over tiles by what their cis contacts leave (GM12878's 0.325; derivation in the
  `balanced_trans_model` report).

Earlier pin `b6c951a` (2026-11-16) added the optional shared truth across graph versions (`truth_graph_dir`, off by
default) and a footprint signature that keeps closed in-footprint cycles circular (rotation-invariant, and distinct from
a linear fragment with the same nodes). The signature only merges candidates that tie; on rare events with such cycles
the deduplicated candidate set and the haploid grouping can differ slightly from earlier pins.

The manuscript's CCLE run (`ccle_v5_local_nearest`) used fastKar `fe6b5b5` (pinned here until `1a83d4d`). It keeps
the 99 candidates nearest to the truth by edit distance (ties broken at random). Earlier commits kept a random
99 of the swap neighbourhood, which rarely included the nearest (hardest) alternatives and made P(MLE = truth)
depend on the size of that neighbourhood, so results from them are not comparable.

The earlier run `ccle_v4_local_fwdfix` used fastKar `1c5197b`. Later commits also changed the following.
fastKar takes chromosome lengths from each graph when it pads the footprint. `1c5197b` took them from the
`DEFAULT_GENOME` / `DEFAULT_BSGENOME` environment variables, and on a machine with neither set the buffer
(footprint + max(20%, 10 kb)) was cut at the footprint's right end (nearly every event, a median 15% of the
target on HMF). The CCLE run had them set. JaBbA graphs round chromosome lengths up to the kb, so events whose
target reaches a chromosome end (54 of 2239 on CCLE) get a target up to 1 kb wider than in that run; every
other target is the same.
It also scores Hi-C correctly on allelic graphs, where h1/h2 copies of a node share coordinates: candidate
maps are summed over haplotypes onto the observed bins (`1c5197b` and `d6198c7` joined them on raw tile
indices, which scrambled pixels on such graphs). Graphs without overlapping nodes, like the CCLE ones, score
exactly as before.
When h1 and h2 tiles are summed into one bin, the contacts between them now count twice on that bin's
diagonal (as both orders), as contacts within one tile already did (`f3cfd9c` and earlier counted them
once), so karyotypes that differ only in haplotype labels get identical Hi-C maps and tie instead of
the truth losing or winning by chance. This also only affects graphs with overlapping nodes.
Such label-only candidates are then collapsed after scoring (`e8a5a2c`): candidates with the same haploid
footprint signature count as one solution with their best NLL, so a label swap of the truth is not a miss on
any assay (`n_hap`; `1b8e5ab` and earlier split the tie). Also a no-op on graphs without overlapping nodes.

With the default settings this pipeline gives the same 2239 events, ids and seeds as the CCLE runs. At
`1c5197b` it also gave, per event, the same candidates, edit distances, noisy observations and long-read results
as `ccle_v4_local_fwdfix` (checked on a production checkpoint; mean P(MLE = truth) there: Hi-C 0.84, 10 Mb 0.73,
100 kb 0.35). Install `ieshghi/fastKar@1c5197b` (with `DEFAULT_BSGENOME` set to an hg19 chrom.sizes file) to
reproduce that run exactly. The earlier `ccle_v3_local_swap` run (fastKar `91f1ff3`) scored Hi-C pixels unweighted and dropped the parts of nodes the
target only partly covers (fixed in `bd9941c` and `1c5197b`). Before `a095d7f`, results
also depended on `mc_cores` (each event's forked sampling walkers drew from L'Ecuyer streams split by core).
