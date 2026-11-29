# Construct order

Designs the HA insert sequences submitted to [GenScript](https://www.genscript.com) for gene
fragment synthesis and cloning, for the 2026-2027 library.

Adapted from the `construct_order` subdirectory of `flu-seqneut-2026`, which remains the reference
implementation for every step described below.

Inserts are designed to sit between the BsmBI-v2 cut sites in
Bloom lab vector 5764, beginning after
the 19th codon (H3N2) or 20th codon (H1N1) of the WSN upstream signal peptide and continuing through
the end of the HA coding region, followed by a double stop codon and a 16-nucleotide barcode.

**Note:** the scripts are hardcoded for vector 5764 and make assumptions that will not generalize to
other backbones.

## Layout

* [config.yaml](./config.yaml) — insert-design parameters and the list of orders
* [environment.yml](./environment.yml) — `conda` environment for the pipeline
* [workflow/Snakefile](./workflow/Snakefile) — workflow definition
* [workflow/scripts/](./workflow/scripts/) — the scripts each rule runs
* [data/](./data/) — vector GenBank file, construct log, vaccine annotations, prior barcodes
* [results/](./results/) — all pipeline output
* [logs/](./logs/) — per-rule logs
* [profiles/config.yaml](./profiles/config.yaml) — SLURM profile for the Hutch cluster

## Outputs

* `results/orders/{date}_{order}_order.csv` — minimal CSV of shortname and insert sequence for
  upload to the ordering portal; includes a platemap for constructs ordered in plate format
* `results/plasmid_log/{date}_{order}.csv` — everything needed to record the new plasmids in the
  seqneut plasmid log
* `results/genbank/` — one GenBank file per plasmid
* `results/excluded_from_order/{date}_{order}_excluded.csv` — entries dropped because the same HA
  ectodomain sequence already exists in a prior plasmid or elsewhere in the order set
* `results/final_library/final_library.csv` — the final sequence set and metadata for the library

## Configuration

Orders are added under the `orders` key in [config.yaml](./config.yaml), whose comments there list
the required fields. Orders are processed in sequence, each aware of the barcodes and sequences
consumed by the ones before it, so append new orders at the end.

Haplotypes given an extra barcode are listed under `extra_barcode_haplotypes`, matched on the exact
`derived_haplotype` name; an entry matching no strain in the order is a hard error. Existing
vaccine-reference constructs pulled into the final library without being re-ordered are listed in
the file referenced by `additional_vaccine_constructs`, keyed on HA ectodomain sequence.

The input to each order is the `library_strains.tsv` produced by the corresponding design
subdirectory, e.g. [../full_design/](../full_design/).

## Insert design

H3 constructs: WSN upstream signal peptide, HA ectodomain from a circulating strain, endodomain from
a recent H3 consensus sequence, and a WSN C-terminal domain.

H1 constructs: WSN upstream signal peptide, HA ectodomain from a circulating strain, with both the
endodomain and C-terminal domain from WSN.

## Barcode design

Barcodes are random 16-mers, rejected if they start with `GG` (which sequences poorly) or fall
within a minimum Hamming distance of any barcode used by a prior library, so a sequencing error
cannot turn one library's barcode into another's. Prior libraries are listed under
`past_barcodes_to_avoid` in [config.yaml](./config.yaml).

## Running

Build and activate the environment, then run:

```
conda env create -f environment.yml
conda activate constructs
snakemake -j <ncpus>
```

Or on the Hutch cluster:

```
sbatch run_snakemake.bash
```
