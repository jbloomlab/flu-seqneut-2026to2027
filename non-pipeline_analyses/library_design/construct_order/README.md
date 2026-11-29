# Construct order

This subdirectory designs HA insert sequences that can be submitted to
[GenScript](https://www.genscript.com) for gene fragment synthesis and cloning, for the 2026-2027
library. These inserts are designed to fit between the BsmBI-v2 cut sites in the
Bloom lab vector 5764. They should begin
after the 19th codon for H3N2 strains or 20th codon for H1N1 strains of WSN upstream signal peptide,
and continue all the way through the end of the HA coding region, followed by a double stop codon
and a 16-nucleotide barcode. **Note:** these scripts are specifically hardcoded to work with the
Bloom lab vector 5764 and thus make many
assumptions that likely will not generalize to other backbones.

This is adapted from the `construct_order` subdirectory of `flu-seqneut-2026`, which remains the
reference implementation for every step described below.

The input to each order is the `library_strains.tsv` produced by the corresponding design
subdirectory, which for this season is [../full_design/](../full_design/).

The key output files are located in `results`. This directory will contain the following:

* `results/orders/{date}_{order}_order.csv` - This is a minimal CSV with just the shortname
identifier and the insert sequence that can be easily uploaded to the ordering portal. For
constructs being ordered in plate format, this will also include a platemap.
* `results/plasmid_log/{date}_{order}.csv` - This CSV contains all the information needed for
recording the newly ordered plasmids in the seqneut plasmid log.
* `results/genbank/` - This directory will contain individual genbank files for each plasmid.
* `results/excluded_from_order/{date}_{order}_excluded.csv` - This CSV contains all the entries that
were excluded from the ordering and logging CSVs because the same HA ectodomain sequence already
exists either in an already obtained plasmid or within the order set.
* `results/final_library/final_library.csv` - This CSV contains the final set of sequences along
with their associated metadata that are to be included in the final library.

Per-rule logs are written to [./logs/](./logs/).

## Configuration

The main configuration is handled through the [config.yaml](./config.yaml) file. To add new orders,
add items under the `orders` heading; the comments there list the required fields, and the
`full-design` order serves as an example. Orders are processed in the sequence they are listed, with
each one aware of the barcodes and sequences consumed by the ones before it, so keep them in
chronological order and append new orders at the end.

Other important fields:

* `past_barcodes_to_avoid` - add any files specifying existing barcodes to prevent duplication
* `past_protein_sequences_to_avoid` - add any files specifying existing HA ectodomain sequences to
prevent ordering duplicate/identical plasmids
* `annotation_file` - specify vaccine annotation info for the log. These are keyed off of
the protein_sequence_HA_ectodomain sequence. This currently points to the file
[data/vaccine_annotations.csv](./data/vaccine_annotations.csv) which can be added to if any new
vaccine strains are added to the library.
* `extra_barcode_haplotypes` - haplotypes that should get one extra barcode, specified as exact
`derived_haplotype` names copied verbatim from `library_strains.tsv` (note that mutation order is
significant). An entry matching no strain in the order is a hard error, so typos and haplotypes
dropped by sequence dedup fail loudly rather than silently doing nothing.
* `additional_vaccine_constructs` - existing vaccine-reference constructs to pull explicitly into
the final library without re-ordering them, keyed on HA ectodomain sequence. Each is carried in with
the shortname, barcode, and plasmid id it already has, and it is an error if one is not in the
construct log.
* `collection_date_reference_files` - files used to back-fill a missing `collection_date` in the
final library, keyed on HA ectodomain sequence. Matching only fills empty cells and never
overwrites, and the first match wins, so list curated dates first.

## Insert design details for H3N2 and H1N1 subtypes
In our design, our H3 HA constructs have an upstream signal peptide from WSN, an HA ectodomain
matching a currently circulating strain, an endodomain matching a recent H3 consensus sequence,
and a C-terminal domain from WSN

Our H1 HA constructs are slightly different, with an upstream signal peptide from WSN, an HA
ectodomain matching a currently circulating strain, and an endodomain and a C-terminal domain also
from WSN

## Barcode design
We specifically design our barcodes to avoid barcodes used by prior libraries and barcodes starting
with `GG` due to sequencing issues. Barcodes are random 16-mers, and in addition to rejecting exact
matches, a candidate is rejected if it falls within a minimum Hamming distance of any barcode used
by a prior library, so that a sequencing error cannot turn one library's barcode into another's.
Prior libraries are identified in the [config.yaml](./config.yaml).

## Generating the output files
To run the pipeline, build and activate the environment with:

```
conda env create -f environment.yml
conda activate constructs
```

Then this can be run using Snakemake:

```
snakemake --use-conda -j <ncpus>
```

To submit to the SLURM scheduler at the Hutch, run with

```
sbatch run_snakemake.bash
```

The workflow is defined in [workflow/Snakefile](./workflow/Snakefile), with the per-rule scripts in
[workflow/scripts/](./workflow/scripts/).
