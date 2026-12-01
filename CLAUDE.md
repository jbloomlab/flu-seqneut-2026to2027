# Instructions for Claude Code

## Bloom lab coding standards

@bloomlab-coding-standards/CLAUDE.md

The [standards](https://github.com/jbloomlab/bloomlab-coding-standards) are pinned at a
commit of that submodule; update periodically with
`git submodule update --remote bloomlab-coding-standards`.

## `seqneut-pipeline` coding standards

Also read [seqneut-pipeline/CLAUDE.md](seqneut-pipeline/CLAUDE.md), which covers the
pipeline included here as a submodule, and follow its principles as well.

## Analyses outside the main pipeline

The library design under `non-pipeline_analyses/library_design/` is two Snakemake
workflows of its own, each with its own `config.yaml` and conda environment, run
separately from the top-level pipeline: `full_design` selects the strains, and
`construct_order` turns them into the ordered inserts. Each has a README. Treat their
committed `results/` as the record of what was ordered, and do not re-run them to make
an unrelated change: regenerating the order would redraw the barcodes.

## Scripts run by hand

`data/viral_libraries/` holds two scripts that are run by hand rather than by a rule,
in the order its README gives, and whose output is committed as data. They are not
pipeline rules because the pipeline would regenerate the designed library and so discard
the `nextclade` assignment written into the same file. This is the standards' documented
exception for a script kept beside the data file it generates; keep it that way.

Their inputs are constants at the top of each script, not keys in `config.yml`, which
configures the pipeline.

## Testing rules without re-running the whole pipeline

When testing a new or changed rule, target only the output files that rule makes and
pass `--rerun-triggers mtime`. Check the job count with `-n` first.

Never use `-F` or `--forceall`: they force the entire upstream DAG, and a run killed
partway through leaves outputs deleted and Snakemake metadata marked incomplete.

Building the trees fetches no external data and takes a few minutes, so it is safe to
rebuild from scratch by deleting `results/` and `auspice/`.
