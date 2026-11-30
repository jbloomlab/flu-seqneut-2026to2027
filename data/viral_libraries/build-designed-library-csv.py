"""Build the designed viral-library CSV from the construct-order final library.

One row per barcoded construct, as in the designed library of flu-seqneut-2026, which
is the shape `seqneut-pipeline` expects of a viral library: `barcode` is what a seqneut
experiment reads out. The pipeline-level trees (see `rules/trees.smk`) need one tip per
strain and collapse these rows themselves.

The authoritative record of the library is
`construct_order/results/final_library/final_library.csv`, but it lacks a few columns
the trees and the library validation need, so this script reshapes it:

* Strain-level values resolved once per strain and merged back onto each of its
  constructs, so every row is a complete record of one construct. The constructs of a
  strain must agree on those values, which is asserted rather than assumed.
* A `strain_type` column, which `final_library.csv` does not have. It is taken from
  `vaccine_annotation`, not from `need_to_order`: a strain can be dropped from the order
  because its ectodomain is already in the construct log from a prior library and still
  be a circulating strain, not a vaccine reference.
* `collection_date` as a decimal year. `construct_order` converts decimal years to
  YYYY-MM-DD for the plasmid log; the tree script requires the numeric form and raises
  on anything else.
* `subclade` filled in where missing, from the clade prefix of `derived_haplotype`.
  The two agree for every strain where both are present, which is asserted.

Provisional haplotypes are excluded. They have no deposited isolate, so no collection
date exists for them, and they are not part of the library until an isolate turns up.

Where one HA protein was built twice, from different isolates in different earlier
libraries, only one of the two plasmid lineages is in this season's library; the
constructs of the other are excluded rather than recorded here.

A few strains have no collection date in this repository at all: they are carried
forward from an earlier library, so their dates live in that library's viral-library
CSV. `PRIOR_VIRAL_LIBRARIES` below names those, and a date is taken from one only when
the HA ectodomain protein sequence is identical, so the row is known to be the same
construct rather than merely a strain with the same name.

The `subclade` and `derived_haplotype` this writes are the hand-curated labels carried
over from the library design. `assign-haplotypes-nextclade.py` then re-assigns both from
`nt_sequence_HA_ectodomain`, so run this first and that second; see README.md. Both are
run by hand rather than from the pipeline, because the pipeline would regenerate this
file and so discard the nextclade assignment.

The inputs are the constants below. `config.yml` is read for the strain type and for
where to write, since the trees read that same path. Run from this directory with no
arguments, or point it at another configuration:

    python build-designed-library-csv.py --config <config.yml>

"""

import argparse
import pathlib
import re

import pandas as pd
import yte

# Inputs, relative to this script's directory. These are not in `config.yml`: this
# script is run by hand, and its inputs are not configuration of the pipeline.
FINAL_LIBRARY = (
    "../../non-pipeline_analyses/library_design/construct_order/results/final_library"
    "/final_library.csv"
)

# Designed viral-library CSVs of earlier libraries, consulted in this order and used
# only to fill in a collection date missing from `FINAL_LIBRARY`.
PRIOR_VIRAL_LIBRARIES = ["flu-seqneut-2026-barcode-to-strain-designed.csv"]

# Output columns, in this order, matching the designed library of flu-seqneut-2026 plus
# `library`, which records the library a carried-forward construct was first built for.
OUTPUT_COLUMNS = [
    "strain",
    "subtype",
    "strain_type",
    "vaccine_type",
    "subclade",
    "derived_haplotype",
    "genbank_accession",
    "shortname_strain",
    "shortname_barcoded_construct",
    "bloom_lab_plasmid_log_id",
    "passage_history_annotation",
    "barcode",
    "collection_date",
    "library",
    "nt_sequence_HA_ectodomain",
    "protein_sequence_HA_ectodomain",
]

# Strain-level columns computed on one row per strain and then merged back onto every
# construct of that strain, so each row is a complete record of one barcoded construct.
MERGED_BACK_COLUMNS = [
    "strain_type",
    "vaccine_type",
    "subclade",
    "collection_date",
    "shortname_strain",
    "nt_sequence_HA_ectodomain",
]

# Strain-level metadata that must agree among a strain's barcoded constructs. The tree
# is built from the protein sequence, so that one has to be single-valued; the
# nucleotide sequence is deliberately absent, because a protein can be reached by
# different codons in different plasmid lineages (see `AMBIGUOUS_NT_COLUMN`).
STRAIN_LEVEL_COLUMNS = [
    "subtype",
    "derived_haplotype",
    "subclade",
    "collection_date",
    "vaccine_annotation",
    "protein_sequence_HA_ectodomain",
]

# A strain can hold more than one of these: the same HA protein may be encoded by
# synonymously different constructs, built from different isolates in different earlier
# libraries. Only one of those plasmid lineages goes into this season's library, so the
# constructs of the others are dropped rather than carried as extra rows. The lineage an
# earlier library already used is the one kept, so that the haplotype
# `assign-haplotypes-nextclade.py` calls from this column is the one that library's own
# annotation was built from.
AMBIGUOUS_NT_COLUMN = "nt_sequence_HA_ectodomain"


def decimal_year(date):
    """Convert a date to the decimal year the tree script requires.

    Accepts YYYY-MM-DD, which is what `construct_order` writes, and a decimal year,
    which is already in the target form: the back-fill sources carry dates in both
    forms, and a decimal year read from one of them reaches here unconverted.
    """
    text = str(date).strip()
    if re.fullmatch(r"\d{4}(\.\d+)?", text):
        return round(float(text), 2)
    ts = pd.Timestamp(text)
    year_start = pd.Timestamp(year=ts.year, month=1, day=1)
    year_end = pd.Timestamp(year=ts.year + 1, month=1, day=1)
    return round(ts.year + (ts - year_start) / (year_end - year_start), 2)


def build_viral_library(
    final_library,
    output,
    prior_viral_libraries=(),
    circulating_strain_type="circulating_2026to2027",
):
    """Write the designed viral-library CSV. See the module docstring."""
    df = pd.read_csv(final_library)
    print(f"Read {len(df)} rows from {final_library}")

    # Drop provisional haplotypes: reconstructed, with no isolate and so no date.
    provisional = df["strain"].str.endswith("_provisional")
    print(f"Excluding {provisional.sum()} provisional rows")
    df = df[~provisional].copy()

    # Collapse to one row per strain, checking the duplicates really are duplicates.
    for col in STRAIN_LEVEL_COLUMNS:
        varies = df.groupby("strain")[col].nunique(dropna=False)
        if (varies > 1).any():
            disagreeing = varies[varies > 1].index.tolist()
            raise ValueError(
                f"{col!r} differs among the barcoded constructs of {disagreeing}, so "
                "there is no single strain-level value to write"
            )
    # A strain's constructs can carry synonymously different nucleotide sequences, built
    # from different isolates in different earlier libraries. Only one of those plasmid
    # lineages is in this season's library, so keep the one an earlier library already
    # used and drop the constructs of the others.
    n_nt = df.groupby("strain")[AMBIGUOUS_NT_COLUMN].nunique(dropna=False)
    ambiguous = set(n_nt[n_nt > 1].index)
    prior_nt = set()
    for prior_path in prior_viral_libraries:
        prior_nt |= set(
            pd.read_csv(prior_path, usecols=[AMBIGUOUS_NT_COLUMN])[
                AMBIGUOUS_NT_COLUMN
            ].dropna()
        )
    for strain in sorted(ambiguous):
        candidates = df.loc[df["strain"] == strain, AMBIGUOUS_NT_COLUMN]
        in_prior = [nt for nt in candidates.unique() if nt in prior_nt]
        if len(in_prior) != 1:
            raise ValueError(
                f"{strain} has {candidates.nunique()} distinct nucleotide sequences, of "
                f"which {len(in_prior)} are in a prior viral library, so the earlier "
                "libraries do not single one out; the haplotype is called from this "
                "column, so one has to be chosen"
            )
        dropped = df[
            (df["strain"] == strain) & (df[AMBIGUOUS_NT_COLUMN] != in_prior[0])
        ]
        df = df[(df["strain"] != strain) | (df[AMBIGUOUS_NT_COLUMN] == in_prior[0])]
        print(
            f"  {strain}: {candidates.nunique()} distinct nucleotide sequences for one "
            f"protein; keeping the {len(df[df['strain'] == strain])} construct(s) from "
            f"{sorted(df.loc[df['strain'] == strain, 'library'].unique())}, as the prior "
            f"library did, and dropping {len(dropped)} from "
            f"{sorted(dropped['library'].unique())} "
            f"({', '.join(sorted(dropped['barcode']))})"
        )

    strains = df.drop_duplicates("strain").copy()
    print(f"{len(strains)} unique strains from {len(df)} barcoded constructs")

    # `shortname_strain` names the strain, not one of its barcoded constructs, so the
    # `_bc<n>` suffix comes off. The constructs of one strain must then agree, which they
    # will once an ambiguous strain has been narrowed to a single plasmid lineage above.
    strains["shortname_strain"] = strains["shortname"].str.replace(
        r"_bc\d+$", "", regex=True
    )
    per_strain = df.assign(
        shortname_strain=df["shortname"].str.replace(r"_bc\d+$", "", regex=True)
    )
    varies = per_strain.groupby("strain")["shortname_strain"].nunique()
    if (varies > 1).any():
        raise ValueError(
            "`shortname_strain` differs among the barcoded constructs of "
            f"{varies[varies > 1].index.tolist()}"
        )

    # `strain_type` from the vaccine annotation. `need_to_order` is not usable here: a
    # strain already present in the construct log from a prior library is dropped from
    # the order while still being a circulating strain.
    # `annotation_file` only carries the strains that are vaccine references, so a
    # missing value means "not a vaccine" rather than "unknown".
    strains["strain_type"] = [
        "vaccine" if is_vaccine is True else circulating_strain_type
        for is_vaccine in strains["vaccine_annotation"]
    ]
    print(f"strain_type: {strains['strain_type'].value_counts().to_dict()}")

    # `vaccine_type` is `cell` or `egg` for a vaccine reference and empty otherwise, as
    # in the designed CSVs of the earlier libraries. The passage history carries exactly
    # that distinction, and only for the vaccine strains, which is checked here.
    strains["vaccine_type"] = strains["passage_history_annotation"]
    mislabeled = strains[
        (strains["strain_type"] == "vaccine") != strains["vaccine_type"].notna()
    ]
    if len(mislabeled):
        raise ValueError(
            "`passage_history_annotation` is set for exactly the vaccine strains in "
            "every earlier library, but these disagree: "
            f"{mislabeled['strain'].tolist()}"
        )
    print(f"vaccine_type: {strains['vaccine_type'].value_counts().to_dict()}")

    # `subclade` from the clade prefix of `derived_haplotype` where missing. Check the
    # two agree wherever both are known before relying on the prefix.
    prefix = strains["derived_haplotype"].str.split(":").str[0]
    known = strains["subclade"].notna()
    disagree = strains[known & (prefix != strains["subclade"])]
    if len(disagree):
        raise ValueError(
            "`subclade` disagrees with the clade prefix of `derived_haplotype` for "
            f"{disagree['strain'].tolist()}, so the prefix cannot be used to fill the "
            "missing values"
        )
    print(
        f"subclade: {known.sum()} given and agree with the derived_haplotype prefix; "
        f"filling {(~known).sum()} from the prefix"
    )
    strains["subclade"] = prefix

    # Dates: convert the ones we have, then look up the rest in the prior libraries.
    strains["collection_date"] = strains["collection_date"].map(
        lambda d: decimal_year(d) if pd.notna(d) else pd.NA
    )

    missing = strains["collection_date"].isna()
    if missing.any():
        print(f"\n{missing.sum()} strains have no collection date in {final_library}")
        for prior_path in prior_viral_libraries:
            still_missing = strains["collection_date"].isna()
            if not still_missing.any():
                break
            prior = pd.read_csv(prior_path)
            # Match on protein sequence, so a date is only taken from a row that is
            # the same construct, not merely a strain with the same name.
            prior_dates = (
                prior[["protein_sequence_HA_ectodomain", "collection_date"]]
                .dropna()
                .drop_duplicates("protein_sequence_HA_ectodomain")
                .set_index("protein_sequence_HA_ectodomain")["collection_date"]
            )
            found = strains.loc[still_missing, "protein_sequence_HA_ectodomain"].map(
                prior_dates
            )
            label = pathlib.Path(prior_path).name
            for strain, date in zip(
                strains.loc[still_missing, "strain"], found, strict=True
            ):
                if pd.notna(date):
                    print(f"  {strain}: {date} from {label}")
            strains.loc[still_missing, "collection_date"] = found

    unresolved = strains[strains["collection_date"].isna()]
    if len(unresolved):
        raise ValueError(
            "No collection date found for "
            f"{unresolved['strain'].tolist()}. The tree script requires a numeric date "
            "for every strain; supply another prior viral library containing these "
            "constructs, or exclude them."
        )

    # One row per barcoded construct, carrying the strain-level values resolved above.
    # `nt_sequence_HA_ectodomain` is among them: where a strain's constructs encode one
    # protein with synonymously different nucleotides, every row takes the chosen
    # sequence, which is the one the haplotype is called from.
    constructs = df.merge(
        strains.set_index("strain")[MERGED_BACK_COLUMNS],
        on="strain",
        how="left",
        suffixes=("_dropped", ""),
        validate="many_to_one",
    )
    constructs["shortname_barcoded_construct"] = constructs["shortname"]

    missing_barcode = constructs["barcode"].isna()
    if missing_barcode.any():
        raise ValueError(
            f"no barcode for {constructs.loc[missing_barcode, 'strain'].tolist()}"
        )
    if constructs["barcode"].duplicated().any():
        dups = constructs.loc[constructs["barcode"].duplicated(), "barcode"].tolist()
        raise ValueError(f"barcodes are not unique: {dups}")

    constructs = constructs.sort_values(["subtype", "strain", "barcode"])[
        OUTPUT_COLUMNS
    ]
    pathlib.Path(output).parent.mkdir(parents=True, exist_ok=True)
    constructs.to_csv(output, index=False)
    print(
        f"\nWrote {len(constructs)} barcoded constructs of "
        f"{constructs['strain'].nunique()} strains to {output}"
    )
    print(
        constructs.drop_duplicates("strain")
        .groupby(["subtype", "strain_type"])
        .size()
        .to_string()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        default="../../config.yml",
        help="pipeline configuration, read for the paths and the strain type",
    )
    args = parser.parse_args()

    # the configuration's paths are relative to the repository root, the constants
    # above to this script's directory
    root = pathlib.Path(args.config).parent
    here = pathlib.Path(__file__).parent
    with open(args.config) as f:
        config = yte.process_yaml(f, require_use_yte=True)

    build_viral_library(
        final_library=here / FINAL_LIBRARY,
        prior_viral_libraries=[here / p for p in PRIOR_VIRAL_LIBRARIES],
        output=root
        / config["viral_libraries"][
            config["nextstrain-prot-titers-tree_viral_library"]
        ],
        circulating_strain_type=config["circulating_strain_type"],
    )
