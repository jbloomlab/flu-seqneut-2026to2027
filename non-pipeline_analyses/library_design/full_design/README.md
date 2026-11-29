# Full library design

This subdirectory contains a Snakemake pipeline for selecting influenza HA strains for
neutralization assays, timed for the Feb-2027 vaccine strain selection.

The main input data are TSVs of current haplotypes, and manual annotations of which haplotypes to
include. The pipeline then lets you visualize the strains of the selected haplotypes and potentially
update your selections of which haplotypes to include.

This is adapted from the `full_design` subdirectory of `flu-seqneut-2026`, which remains the
reference implementation for every step described below.

## How to use and look at results

The input and configuration are all specified in [config.yaml](./config.yaml).

The starting point are the `recent_haplotypes` in the files defined in [config.yaml](./config.yaml).
Those TSV files are used in manually selecting which haplotypes to initially consider for inclusion
in the library. To include your choices of haplotypes, add files to the [./data/](./data/)
subdirectory containing your list of haplotypes (one haplotype per line in a plain text file). Then
update [config.yaml](./config.yaml) with these new files under the `select_recent_haplotype_files`,
with separate files for H1N1 and H3N2 keyed under the respective strain. Note that a haplotype name
that is not found in the recent-haplotypes TSV is warned about and ignored rather than raising an
error, so check the validation report after editing these files.

The pipeline will then validate all the recent haplotypes to identify haplotypes with ambiguous or
missing amino acids. The results of this validation, which you should inspect to check that
everything makes sense, are in
[./results/recent_haplotype_validation/](./results/recent_haplotype_validation/). If any of the
haplotypes you selected for inclusion have ambiguous or missing amino acids, you will get an error
and this will be noted in the log file! You need to either not select those haplotypes, or specify
them for exclusion manually under `override_select_recent_haplotypes` in
[config.yaml](./config.yaml). Note that you can manually fix the haplotypes so they can be added
back; if you do not want to alter the `recent_haplotypes` files, instead create new "fixed
haplotypes" files and specify them for inclusion under `additional_haplotypes` in
[config.yaml](./config.yaml). If you have other haplotypes you definitely want to include, you can
also put them under `additional_haplotypes`.

A third route exists for haplotypes that have no representative sequence in the recent-haplotypes
TSV at all, because no isolate carrying them has been deposited. These are listed under
`provisional_haplotypes` and are described in their own section below.

The pipeline then curates the haplotypes with results placed in
[./results/curated_library/](./results/curated_library/). This subdirectory contains TSV files
listing the haplotypes selected for the library and those not selected for the library. These files
include the distances in Hamming distance and at epitope sites to strains selected in the library.
The Hamming distance is the number of amino acid differences across the HA1 and HA2 sequences, while
the epitope distances count differences only at known epitope sites (Wolf and Koel sites for H3N2;
Caton sites for H1N1). For the selected strains (which are sorted with closest distances first), you
want to make sure you do not have important non-selected haplotypes that are too distant from
selected library strains. So look carefully to assess this and potentially adjust your selections of
library strains.

The pipeline also annotates the HA sites, interconverting sequential and HA1 / HA2 numbering, with
results in [./results/site_annotations/](./results/site_annotations/).

To make the above steps easier, the pipeline also creates JSON files for interactive Nextstrain
trees in [./results/tree/](./results/tree/) that allow you to look at protein trees (branch lengths
of amino-acid mutations) that can be colored by relevant properties including if the strain is
selected, its distance to other library strains, identity at specific amino-acid sites, etc. This
can also be used to identify overly redundant included strains or distinct strains that are not
included but should be. The JSON files for these trees can be visualized simply by uploading to
[https://auspice.us/](https://auspice.us/). Note that the tree-building step is not bitwise
reproducible between runs, so these JSONs are not tracked in the repository.

Based on the above, you want to adjust the strains in the library until you are happy with the
composition. Again, you can adjust by changing which haplotypes are included in the selection text
files specified under `select_recent_haplotype_files`, or adding haplotypes to
`override_select_recent_haplotypes`, or specifying additional haplotypes to include in
`additional_haplotypes` (all of these refer to keys in [config.yaml](./config.yaml)).

After adjusting selections, re-run the pipeline as described below to visualize the updated
selections.

Finally, a final TSV with all of the selected strains is saved in
[./results/aggregated_library_strains/library_strains.tsv](./results/aggregated_library_strains/library_strains.tsv).
This file includes columns for the representative strain name, derived haplotype name, HA1+HA2
protein sequence, closest GenBank accession and nucleotide sequence, and additional metadata. Use
this as the final file for next steps; it is the input consumed by
[../construct_order/](../construct_order/).

## Provisional haplotypes

Provisional haplotypes are those with no representative sequence in the recent-haplotypes TSVs at
all. They are listed in the plain text files under `provisional_haplotypes` in
[config.yaml](./config.yaml), one `derived_haplotype` per line. The `build_provisional_haplotypes`
rule reconstructs a sequence for each one by applying its HA1 mutations to the subclade backbone
(the bare-clade row of the recent-haplotypes TSV), writing a TSV in
[./results/provisional_haplotypes/](./results/provisional_haplotypes/) that joins
`additional_haplotypes` as an input to curation. You should only ever edit the plain text lists; the
TSV is pipeline output rather than committed input, so the hand-maintained list stays the single
source of truth and a stale TSV cannot silently disagree with it.

HA2 is taken from the backbone unmodified, because `derived_haplotype` encodes HA1 mutations only
and so cannot constrain HA2. The backbone HA2 is the modal HA2 within its clade.

To check the reconstruction against every haplotype that *does* have an observed sequence, run the
builder's self test:

```
python3 scripts/build_provisional_haplotypes.py \
    --vcm-tsv data/2027-Feb-VCM-seqneut-library-strain-selection-H3N2.tsv --self-test
```

Note that adding a provisional haplotype requires re-freezing the GenBank match (see below), since
the reconstructed sequences are not themselves in GenBank. Without this,
`aggregate_library_strains` will fail on the missing strains.

## Workflow structure

### Configuration

All pipeline configuration is in [config.yaml](./config.yaml), which specifies input data and
various configurations and options. This should be largely self explanatory.

### Input data

All input data are in [./data/](./data/):

* Recent HA haplotypes with metadata, for the Feb-2027 VCM (2659 H3N2 and 1386 H1N1 haplotypes):
    * [2027-Feb-VCM-seqneut-library-strain-selection-H1N1.tsv](./data/2027-Feb-VCM-seqneut-library-strain-selection-H1N1.tsv)
    * [2027-Feb-VCM-seqneut-library-strain-selection-H3N2.tsv](./data/2027-Feb-VCM-seqneut-library-strain-selection-H3N2.tsv)
* Manually corrected haplotypes with ambiguous or missing residues fixed to the actual amino acid
identities. Each correction is annotated with its justification in
[config.yaml](./config.yaml) under `override_select_recent_haplotypes`:
    * [manually_fixed_recent_H1N1_haplotypes.tsv](./data/manually_fixed_recent_H1N1_haplotypes.tsv)
    * [manually_fixed_recent_H3N2_haplotypes.tsv](./data/manually_fixed_recent_H3N2_haplotypes.tsv)
* Outgroup sequences for phylogenetic tree visualization:
    * [H1N1_outgroup.fa](./data/H1N1_outgroup.fa)
    * [H3N2_outgroup.fa](./data/H3N2_outgroup.fa)
* Manually specified haplotype selection files, one per contributor per subtype
(`{contributor}_h3n2.txt` and `{contributor}_h1n1pdm.txt`)
* Provisional haplotype lists, [provisional_h3n2.txt](./data/provisional_h3n2.txt) and
[provisional_h1n1pdm.txt](./data/provisional_h1n1pdm.txt)
* Frozen GenBank matches in [./data/frozen_genbank_match/](./data/frozen_genbank_match/), one
`{subtype}.csv` per subtype (see below)

### Submodules

Two submodules are included; note these are included via `git submodule` in this subdirectory, so
clone the repository with `--recurse-submodules` or run `git submodule update --init --recursive`,
or they will be empty:

* [match_prot_to_genbank_nt](https://github.com/jbloom/match_prot_to_genbank_nt/):
Matches protein sequences to closest GenBank nucleotide sequences
* [nextstrain-prot-titers-tree](https://github.com/jbloomlab/nextstrain-prot-titers-tree):
Builds Nextstrain phylogenetic trees from protein alignments

### Workflow

The workflow is run by the `snakemake` pipeline in [Snakefile](./Snakefile), with helper functions
in [rules/common.smk](./rules/common.smk) and the per-rule scripts in [scripts/](./scripts/). All
results are placed in [results/](./results/).

To run the pipeline, build and activate the `conda` environment in
[environment.yml](./environment.yml), then run the pipeline with:

```
conda env create -f environment.yml
conda activate library_design
snakemake --use-conda -j <ncpus>
```

or run on the Hutch cluster with

```
sbatch run_Hutch_cluster.bash
```

Note that the step that matches protein haplotypes with GenBank nucleotide accessions can take a
little while to run, although it does not run at all while the match is frozen as described below.

### Freezing the GenBank match

The `match_genbank` rule queries NCBI for the closest GenBank nucleotide sequence encoding each
library protein. Because GenBank is updated over time, re-running this rule can change the matched
accessions and nucleotide sequences between runs. To keep results reproducible, the match is frozen
by default: committed per-subtype CSVs under the directory named by `frozen_genbank_match_dir` (in
[config.yaml](./config.yaml)) are used as the aggregation input, and `match_genbank` does not run.

The freeze is controlled by `freeze_genbank_match` in [config.yaml](./config.yaml). To deliberately
refresh the match against current GenBank:

1. Set `freeze_genbank_match` to false (or override for one run with
   `snakemake --config freeze_genbank_match=False ...`) and run the pipeline; this runs
   `match_genbank` and regenerates `results/genbank_match/{subtype}/match_prot_to_genbank_nt.csv`.
2. Copy each regenerated CSV into the `frozen_genbank_match_dir` directory as `{subtype}.csv`.
3. Commit the updated frozen CSVs, then set `freeze_genbank_match` back to true.
