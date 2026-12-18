# Viral libraries data

The *designed* library lists one row per strain designed into the library.
It is built by [build-designed-library-csv.py](build-designed-library-csv.py) from the final library of the [library design analysis](../../non-pipeline_analyses/library_design/construct_order), which is keyed on barcoded construct rather than strain.
Provisional haplotypes are excluded: they have no deposited isolate, so no collection date exists for them, and they are not part of the library until an isolate turns up.
Those are reconstructed sequences, built in the design analysis by applying a haplotype's HA1 mutations to its subclade backbone, and they are in the order with barcodes and plasmids of their own.
When an isolate carrying one of those haplotypes is deposited, the construct is promoted into the library by listing its plasmid in [provisional_promotions.csv](provisional_promotions.csv), with the collection date of that isolate.
Nothing here can tell whether such an isolate exists, so the promotion is recorded by hand; a plasmid listed there that is not a provisional construct, or one listed without a collection date, is an error rather than a row quietly ignored.
A promoted construct keeps the `_provisional` strain name it carries in the plasmid log and the GenBank files, since the plasmid is the one that was ordered under that name; the isolate it was matched to is recorded in the `observed_strain` column.

Constructs built for an earlier library are added to this one without being re-ordered, by listing their plasmids in [past_library_constructs.csv](past_library_constructs.csv).
They are not part of this season's design, so everything but the collection date is read from the seqneut plasmid log, and they are appended before the strain-level checks so that a carried-in construct is validated exactly like a designed one.
The collection date is stated in the file because the plasmid log has none for most older plasmids; where the log does have one, the two must agree, so a mistyped date fails rather than overriding the log.
These strains are typed as *circulating_past* rather than as this season's circulating strains, since they were selected for an earlier season.
Listing a plasmid this season's design already contains, or one the plasmid log does not hold, is an error.

One HA protein can have been built twice, from different isolates in different earlier libraries, giving a strain two plasmid lineages with synonymously different nucleotide sequences.
Only one of those lineages is in this library, and the sequences do not say which, so the choice is recorded by hand in [plasmid_lineage_choices.csv](plasmid_lineage_choices.csv): one row per plasmid kept, naming it by `bloom_lab_plasmid_log_id`, with a `note` recording which isolates the HA was built from and which lineage was chosen.
An HA with more than one lineage and no row there is an error, as is a row naming a plasmid that is not in the construct order, so an unrecorded choice fails rather than being guessed.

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
- [flu-seqneut-2026to2027-barcode-to-strain-designed.csv](flu-seqneut-2026to2027-barcode-to-strain-designed.csv) — designed library, one row per barcoded construct
- [plasmid_lineage_choices.csv](plasmid_lineage_choices.csv) — which plasmid lineage to keep for an HA built more than once
- [provisional_promotions.csv](provisional_promotions.csv) — provisional constructs promoted into the library because an isolate carrying the haplotype has been deposited
- [past_library_constructs.csv](past_library_constructs.csv) — constructs from earlier libraries added to this one without being re-ordered
