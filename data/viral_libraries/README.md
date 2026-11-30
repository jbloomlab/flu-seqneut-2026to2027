# Viral libraries data

The *designed* library lists one row per strain designed into the library.
It is built by [build-designed-library-csv.py](build-designed-library-csv.py) from the final library of the [library design analysis](../../non-pipeline_analyses/library_design/construct_order), which is keyed on barcoded construct rather than strain.
Provisional haplotypes are excluded: they have no deposited isolate, so no collection date exists for them, and they are not part of the library until an isolate turns up.

That analysis supplies *subclade* and *derived_haplotype* from hand-curated haplotype tables, which left some strains labelled with only a bare subclade.
[assign-haplotypes-nextclade.py](assign-haplotypes-nextclade.py) therefore re-assigns both columns in the designed library from `nt_sequence_HA_ectodomain` using `nextclade`, and prints what it changed.
It always uses the latest `nextclade` dataset, recording which one in [assign-haplotypes-nextclade_provenance.txt](assign-haplotypes-nextclade_provenance.txt).
Because it tracks whatever nomenclature that dataset carries, a label here need not match the hand-curated one for the same strain in the design analysis, and *derived_haplotype* is a display label rather than a key to join the two on.

There is no *actual* library yet.
That records the library as sequenced once the plasmids are made, and the order has not been submitted.

The scripts are run by hand from this directory when their inputs change, in the order they are listed below; the pipeline reads only the CSVs.
They are deliberately not pipeline rules: `snakemake` would regenerate the designed library and so discard the `nextclade` assignment, which is written into the same file.
`assign-haplotypes-nextclade.py` needs `nextclade`, so it is run in the environment defined by [assign-haplotypes-nextclade_environment.yml](assign-haplotypes-nextclade_environment.yml); the other needs only the pipeline environment.
Their inputs are constants at the top of each script, since they are not pipeline configuration; [config.yml](../../config.yml) supplies only the strain type and the path the designed library is written to, which is the path the trees then read.

## Files

- [build-designed-library-csv.py](build-designed-library-csv.py) — builds the designed library
- [assign-haplotypes-nextclade.py](assign-haplotypes-nextclade.py) — re-assigns *subclade* and *derived_haplotype* in the designed library
- [assign-haplotypes-nextclade_environment.yml](assign-haplotypes-nextclade_environment.yml) — conda environment for that script
- [assign-haplotypes-nextclade_provenance.txt](assign-haplotypes-nextclade_provenance.txt) — `nextclade` version and dataset tags used for the current assignment
- [flu-seqneut-2026to2027-barcode-to-strain-designed.csv](flu-seqneut-2026to2027-barcode-to-strain-designed.csv) — designed library, one row per strain
- [flu-seqneut-2026-barcode-to-strain-designed.csv](flu-seqneut-2026-barcode-to-strain-designed.csv) — the previous season's designed library, read only to fill in a collection date missing from the construct order, and to choose among a strain's synonymously different nucleotide sequences
