"""
Input-path helpers shared by the rules in `Snakefile`.

Defines no rules, so that `Snakefile` holds rules alone (`snakemake --lint`).
"""


def genbank_match_csv(subtype):
    """Path to the GenBank match CSV feeding aggregation for a subtype.

    When `freeze_genbank_match` is true (see config.yaml), this returns the
    committed frozen copy under `frozen_genbank_match_dir`, so the match_genbank
    rule is not run and GenBank accessions cannot drift between runs. When false,
    it returns the live match_genbank output, causing that rule to run.
    """
    if config["freeze_genbank_match"]:
        return f"{config['frozen_genbank_match_dir']}/{subtype}.csv"
    return f"results/genbank_match/{subtype}/match_prot_to_genbank_nt.csv"


def additional_haplotype_files(subtype):
    """Files feeding `additional_haplotypes` for a subtype.

    Combines the committed files listed under `additional_haplotypes` in config.yaml with
    the generated provisional-haplotype TSV, when `provisional_haplotypes` names a list
    for this subtype. Both arrive at curate_library_sequences the same way; only their
    provenance differs.
    """
    files = list(config.get("additional_haplotypes", {}).get(subtype) or [])
    if config.get("provisional_haplotypes", {}).get(subtype):
        files.append(
            f"results/provisional_haplotypes/{subtype}_provisional_haplotypes.tsv"
        )
    return files
