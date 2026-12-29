# Trial re-pool planned from the 2026-12-23 equal-volume pool

Plans a small trial re-pool of the library in balanced proportions: the volume of each
strain's stock to pipette so that every strain is equally represented, from the composition
the equal-volume pool measured. The trial pool is made and sequenced before any full-scale
pool, so that the proportions are checked on a pool small enough to throw away. The
full-scale volumes are planned afterwards, from the trial pool's own sequencing.

`plan_repool.py` is run by hand from this directory. It reads the pool's `ratio_to_add` per
strain from `results/library_qc/` (made by the `repool_pool` rule) and writes
`small_scale_repool.csv`. The stock on hand, and the strains whose share is
set by hand, are `repool_planning` in `config.yml`; which strains are left out is
`repool_pools` there. The pool volume, pipetting floor and dilution tiers are constants at
the top of the script.

## small_scale_repool.csv

Rows are grouped by the library a `shortname_strain` names and ordered by the number it
ends in, so they run in the order the tubes are numbered. Exactly one of `uL_from_stock`
and `uL_from_dilution` carries a number, and which one it is names the vessel to draw it
from. `dilute_stock_uL` and `dilute_IGM_uL` describe the pre-dilution to make, and are
blank for a strain pipetted neat. A strain left out of the re-pooling has every volume
blank, and nothing of it is added.

## Pre-dilutions

A strain whose share of the pool falls below the volume that can be pipetted accurately is
pre-diluted: a fixed volume of its stock into diluent, at the smallest tier that brings its
pool aliquot back above that floor. A pre-diluted strain therefore consumes the dilution's
stock volume rather than its much smaller share of the pool. The pool is sized by the neat
virus in it, so the diluted strains bring diluent into the tube on top of that and the tube
holds more, at a correspondingly lower concentration; the script prints both volumes.

## Strains whose share is set by hand

A strain's volume scales with the inverse of its measured abundance, so a strain with no
usable measurement needs an estimate, which `fold_of_even_share_overrides` in `config.yml`
gives with how it was derived. Such a volume is the least reliable of the plan; take the
strain's volume from the trial pool's own analysis once it is sequenced. A strain named in
`excluded_strains` cannot be overridden.
