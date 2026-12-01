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

# Columns that name something are read as strings, so that an all-digit barcode,
# accession, or plasmid id cannot be taken for a number. `collection_date` is
# deliberately absent: the tree needs it as a number.
identifier_columns = [
    "strain",
    "barcode",
    "genbank_accession",
    "bloom_lab_plasmid_log_id",
    "shortname_strain",
    "shortname_barcoded_construct",
    "subclade",
    "derived_haplotype",
]
viruses = pd.read_csv(
    snakemake.input.viral_libraries_csv,
    dtype=dict.fromkeys(identifier_columns, str),
)
print(f"Read {len(viruses)} constructs from {snakemake.input.viral_libraries_csv}")

# The viral library has one row per barcoded construct, so a strain given more than one
# barcode appears more than once. A tree has one tip per strain, so collapse to that,
# after checking the constructs of a strain agree on everything the tree reads.
strain_level_columns = [
    "strain_type",
    "vaccine_type",
    "subclade",
    "derived_haplotype",
    "genbank_accession",
    "library",
    "collection_date",
    "protein_sequence_HA_ectodomain",
]
varies = viruses.groupby("strain")[strain_level_columns].nunique(dropna=False)
disagreeing = varies.columns[(varies > 1).any()].tolist()
if disagreeing:
    raise ValueError(
        f"{disagreeing} differ among the barcoded constructs of a strain, so there is "
        "no single value to put on its tip"
    )
viruses = viruses.drop_duplicates("strain")
print(f"{len(viruses)} strains after collapsing a strain's barcoded constructs")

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
