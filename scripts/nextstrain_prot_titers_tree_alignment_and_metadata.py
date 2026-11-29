"""Build the alignment and metadata for `nextstrain-prot-titers-tree`.

Writes, for each subtype, a protein alignment of the library's HA ectodomains and the
metadata TSV describing them. These are the two inputs the tree needs; there is no
titers TSV and no titer colorings, because the library has not been assayed yet. See
the module docstring of `rules/trees.smk`.

Sequences are prefixed per `nextstrain-prot-titers-tree_prefix_alignment` so that every
subtype's alignment lines up with its outgroup and site-numbering map: the H1N1
constructs begin three residues into the ectodomain, so those three are added back.
"""

import sys

import pandas as pd

sys.stdout = sys.stderr = open(snakemake.log[0], "w")

subtypes = snakemake.params.subtypes
prefix_alignment = snakemake.params.prefix_alignment

viruses = pd.read_csv(snakemake.input.viral_libraries_csv)
print(f"Read {len(viruses)} strains from {snakemake.input.viral_libraries_csv}")

if len(viruses) != viruses["strain"].nunique():
    raise ValueError("the viral-library CSV has more than one row for a strain")

# Columns carried into the tree's metadata. The tree is colored by `strain_type` and
# `subclade` and labels tips by `derived_haplotype`, per the configuration.
metadata_columns = [
    "strain",
    "strain_type",
    "vaccine_type",
    "subclade",
    "derived_haplotype",
    "genbank_accession",
    "library",
    "date",
]

# `augur` wants the collection date in a column called `date`, as a decimal year.
viruses = viruses.rename(columns={"collection_date": "date"})

for subtype in subtypes:
    print(f"\nProcessing {subtype=}")
    subtype_df = viruses[viruses["subtype"] == subtype]
    if len(subtype_df) == 0:
        raise ValueError(f"No strains found for {subtype=}")
    print(f"{len(subtype_df)} of {len(viruses)} strains are {subtype}")

    alignment_file = snakemake.output[f"alignment_{subtype}"]
    metadata_file = snakemake.output[f"metadata_{subtype}"]

    prefix = prefix_alignment[subtype]
    print(f"Writing alignment to {alignment_file} with {prefix=}")
    lengths = set()
    with open(alignment_file, "w") as f:
        for tup in subtype_df.itertuples():
            seq = prefix + tup.protein_sequence_HA_ectodomain
            lengths.add(len(seq))
            f.write(f">{tup.strain}\n{seq}\n")
    # The tree aligns these to the outgroup, which assumes they are all of one length.
    if len(lengths) != 1:
        raise ValueError(
            f"the {subtype} sequences are not all the same length: {sorted(lengths)}"
        )
    print(f"Wrote {len(subtype_df)} sequences of length {lengths.pop()}")

    metadata = subtype_df[metadata_columns]
    print(f"Writing metadata to {metadata_file}")
    metadata.to_csv(metadata_file, index=False, sep="\t", float_format="%.6g")
