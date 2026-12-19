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
Once one does, the plasmid is listed in `PROVISIONAL_PROMOTIONS` with the isolate's
collection date and that construct is kept. Whether an isolate carrying the haplotype
has been deposited cannot be derived from anything here, so it is recorded by hand.

Constructs built for an earlier library can also be added to this one without being
re-ordered, by listing their plasmids in `PAST_LIBRARY_CONSTRUCTS`. They are not in
this season's design, so everything but the collection date is read from `CONSTRUCT_LOG`,
the plasmid log that records every plasmid the lab has built. The date is stated in the
file because the log does not have one for most older plasmids; where the log does have
one, the two must agree, which is asserted. These strains get the
`past_library_strain_type` of `config.yml` rather than its circulating type.

Where one HA protein was built twice, from different isolates in different earlier
libraries, only one of the two plasmid lineages is in this season's library; the
constructs of the other are excluded rather than recorded here. Which lineage that is
cannot be derived from the sequences, so it is recorded by hand in
`PLASMID_LINEAGE_CHOICES`, one row per plasmid kept. Every HA with more than one
lineage must appear there, and a lineage is kept only if it is listed.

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

# Hand-recorded choice of plasmid lineage for an HA protein built more than once, as
# `bloom_lab_plasmid_log_id` of each plasmid kept. See the module docstring.
PLASMID_LINEAGE_CHOICES = "plasmid_lineage_choices.csv"

# Provisional constructs for which an isolate carrying the haplotype has since been
# deposited, as `bloom_lab_plasmid_log_id` plus that isolate's `collection_date`. See
# the module docstring.
PROVISIONAL_PROMOTIONS = "provisional_promotions.csv"

# Plasmids from earlier libraries added to this one without being re-ordered, as
# `bloom_lab_plasmid_log_id` plus `collection_date`. See the module docstring.
PAST_LIBRARY_CONSTRUCTS = "past_library_constructs.csv"

# The seqneut plasmid log, which records every plasmid the lab has built. It is the
# source of everything but the collection date for a construct carried in from an
# earlier library, since such a construct is not in this season's design.
CONSTRUCT_LOG = (
    "../../non-pipeline_analyses/library_design/construct_order/data"
    "/2026-11-13_seqneut_construct_log.csv"
)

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

# Columns that name something rather than measure it, read as strings so that an
# all-digit barcode, accession, or plasmid id cannot be taken for a number.
# `collection_date` is deliberately absent: it is a date and must stay numeric.
IDENTIFIER_COLUMNS = [
    "strain",
    "barcode",
    "genbank_accession",
    "bloom_lab_plasmid_log_id",
    "shortname",
    "subclade",
    "derived_haplotype",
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


def load_past_library_constructs(past_library_constructs, construct_log, final_library):
    """Return the carried-in constructs, shaped like rows of the final library.

    Everything but the collection date comes from the plasmid log, since a construct
    built for an earlier library is not in this season's design. See the module
    docstring.
    """
    listed = pd.read_csv(
        past_library_constructs, dtype=dict.fromkeys(IDENTIFIER_COLUMNS, str)
    )
    if listed["bloom_lab_plasmid_log_id"].duplicated().any():
        dups = listed.loc[
            listed["bloom_lab_plasmid_log_id"].duplicated(), "bloom_lab_plasmid_log_id"
        ].tolist()
        raise ValueError(
            f"{past_library_constructs} lists plasmids twice: {sorted(dups)}"
        )
    undated = listed[listed["collection_date"].isna()]
    if len(undated):
        raise ValueError(
            f"{past_library_constructs} gives no `collection_date` for "
            f"{undated['bloom_lab_plasmid_log_id'].tolist()}. The plasmid log has no "
            "date for most older plasmids, so each carried-in construct states one."
        )

    # Checked before the plasmid log, so that a construct of this season's own design is
    # reported as such rather than as one the log happens not to carry.
    already = set(listed["bloom_lab_plasmid_log_id"]) & set(
        final_library["bloom_lab_plasmid_log_id"]
    )
    if already:
        raise ValueError(
            f"{past_library_constructs} names plasmids that this season's design "
            f"already contains, so they are not carried in: {sorted(already)}"
        )

    log = pd.read_csv(construct_log, dtype=dict.fromkeys(IDENTIFIER_COLUMNS, str))
    unknown = set(listed["bloom_lab_plasmid_log_id"]) - set(
        log["bloom_lab_plasmid_log_id"]
    )
    if unknown:
        raise ValueError(
            f"{past_library_constructs} names plasmids that are not in {construct_log}: "
            f"{sorted(unknown)}"
        )

    carried = log[
        log["bloom_lab_plasmid_log_id"].isin(listed["bloom_lab_plasmid_log_id"])
    ]
    carried = carried.merge(
        listed, on="bloom_lab_plasmid_log_id", suffixes=("_log", "")
    )

    # The log carries a date for some plasmids. Where it does, it must agree with the
    # stated one, so that a typo is caught rather than silently overriding the log.
    both = carried[carried["collection_date_log"].notna()]
    disagree = both[
        both["collection_date_log"].map(decimal_year)
        != both["collection_date"].map(decimal_year)
    ]
    if len(disagree):
        raise ValueError(
            "`collection_date` in "
            f"{past_library_constructs} disagrees with {construct_log} for "
            + ", ".join(
                f"{r['bloom_lab_plasmid_log_id']} ({r['collection_date']} vs "
                f"{r['collection_date_log']})"
                for _, r in disagree.iterrows()
            )
        )
    return carried.drop(columns=["collection_date_log"])


def build_viral_library(
    final_library,
    output,
    plasmid_lineage_choices,
    provisional_promotions,
    past_library_constructs,
    construct_log,
    circulating_strain_type,
    past_library_strain_type,
):
    """Write the designed viral-library CSV. See the module docstring."""
    df = pd.read_csv(final_library, dtype=dict.fromkeys(IDENTIFIER_COLUMNS, str))
    print(f"Read {len(df)} rows from {final_library}")

    # Drop provisional haplotypes: reconstructed, with no isolate and so no date. A
    # provisional construct whose haplotype has since been seen in a deposited isolate is
    # promoted instead, taking that isolate's collection date; the plasmid keeps the
    # `_provisional` strain name it carries in the plasmid log and the GenBank files.
    promotions = pd.read_csv(
        provisional_promotions, dtype=dict.fromkeys(IDENTIFIER_COLUMNS, str)
    )
    provisional = df["strain"].str.endswith("_provisional")
    promoted_ids = set(promotions["bloom_lab_plasmid_log_id"])

    not_provisional = promoted_ids - set(
        df.loc[provisional, "bloom_lab_plasmid_log_id"]
    )
    if not_provisional:
        raise ValueError(
            f"{provisional_promotions} names plasmids that are not provisional "
            f"constructs of {final_library}: {sorted(not_provisional)}"
        )
    undated = promotions[promotions["collection_date"].isna()]
    if len(undated):
        raise ValueError(
            f"{provisional_promotions} gives no `collection_date` for "
            f"{undated['bloom_lab_plasmid_log_id'].tolist()}. A promoted construct takes "
            "the collection date of the isolate that was deposited, which is the fact "
            "that makes it promotable."
        )

    promoted = provisional & df["bloom_lab_plasmid_log_id"].isin(promoted_ids)
    for _, row in df[promoted].iterrows():
        print(
            f"  promoting {row['strain']} ({row['bloom_lab_plasmid_log_id']}): an "
            "isolate carrying this haplotype has been deposited"
        )
    print(
        f"Excluding {(provisional & ~promoted).sum()} provisional rows, promoting "
        f"{promoted.sum()}"
    )
    df = df[~provisional | promoted].copy()

    # The promoted constructs are the only rows reaching here with no `collection_date`,
    # since every other strain carries the date of its own isolate.
    dates = promotions.set_index("bloom_lab_plasmid_log_id")["collection_date"]
    df["collection_date"] = df["collection_date"].fillna(
        df["bloom_lab_plasmid_log_id"].map(dates)
    )

    # Constructs built for an earlier library and added to this one without being
    # re-ordered. They are appended before the strain-level checks below, so a carried-in
    # construct is validated exactly like one from this season's design.
    carried = load_past_library_constructs(past_library_constructs, construct_log, df)
    carried_plasmid_ids = set(carried["bloom_lab_plasmid_log_id"])
    if len(carried):
        for strain, rows in carried.groupby("strain", sort=True):
            print(
                f"  carrying forward {strain} ({len(rows)} construct(s) from "
                f"{sorted(rows['library'].unique())})"
            )
        print(
            f"Carried {len(carried)} construct(s) of {carried['strain'].nunique()} "
            f"strain(s) in from earlier libraries"
        )
        df = pd.concat([df, carried], ignore_index=True)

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
    # lineages is in this season's library; which one is recorded by hand, since the
    # sequences themselves do not say.
    chosen = pd.read_csv(
        plasmid_lineage_choices, dtype=dict.fromkeys(IDENTIFIER_COLUMNS, str)
    )
    unknown = set(chosen["bloom_lab_plasmid_log_id"]) - set(
        df["bloom_lab_plasmid_log_id"]
    )
    if unknown:
        raise ValueError(
            f"{plasmid_lineage_choices} names plasmids that are not in {final_library}: "
            f"{sorted(unknown)}"
        )
    keep_ids = set(chosen["bloom_lab_plasmid_log_id"])

    n_nt = df.groupby("strain")[AMBIGUOUS_NT_COLUMN].nunique(dropna=False)
    for strain in sorted(n_nt[n_nt > 1].index):
        rows = df[df["strain"] == strain]
        keep = rows[rows["bloom_lab_plasmid_log_id"].isin(keep_ids)]
        if keep[AMBIGUOUS_NT_COLUMN].nunique() != 1:
            raise ValueError(
                f"{strain} has {rows[AMBIGUOUS_NT_COLUMN].nunique()} distinct nucleotide "
                f"sequences for one protein, of which {keep[AMBIGUOUS_NT_COLUMN].nunique()}"
                f" are chosen in {plasmid_lineage_choices}; the haplotype is called from "
                "this column, so exactly one lineage has to be listed there. Plasmids: "
                f"{sorted(rows['bloom_lab_plasmid_log_id'])}"
            )
        dropped = rows[~rows["bloom_lab_plasmid_log_id"].isin(keep_ids)]
        df = df[
            (df["strain"] != strain) | df["bloom_lab_plasmid_log_id"].isin(keep_ids)
        ]
        print(
            f"  {strain}: {rows[AMBIGUOUS_NT_COLUMN].nunique()} distinct nucleotide "
            f"sequences for one protein; keeping {len(keep)} construct(s) from "
            f"{sorted(keep['library'].unique())} and dropping {len(dropped)} from "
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
    # A construct carried in from an earlier library was selected for a past season, so
    # it is neither a vaccine reference nor one of this season's circulating strains.
    # The plasmid log writes `vaccine_annotation` as text, so compare against both forms.
    strains["strain_type"] = [
        (
            "vaccine"
            if is_vaccine is True or is_vaccine == "True"
            else (past_library_strain_type if is_carried else circulating_strain_type)
        )
        for is_vaccine, is_carried in zip(
            strains["vaccine_annotation"],
            strains["bloom_lab_plasmid_log_id"].isin(carried_plasmid_ids),
        )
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

    strains["collection_date"] = strains["collection_date"].map(
        lambda d: decimal_year(d) if pd.notna(d) else pd.NA
    )
    unresolved = strains[strains["collection_date"].isna()]
    if len(unresolved):
        raise ValueError(
            f"No collection date in {final_library} for "
            f"{unresolved['strain'].tolist()}. The tree script requires a numeric date "
            "for every strain; add one to `collection_date_reference_files` of the "
            "construct_order workflow."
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
        plasmid_lineage_choices=here / PLASMID_LINEAGE_CHOICES,
        provisional_promotions=here / PROVISIONAL_PROMOTIONS,
        past_library_constructs=here / PAST_LIBRARY_CONSTRUCTS,
        construct_log=here / CONSTRUCT_LOG,
        output=root
        / config["viral_libraries"][
            config["nextstrain-prot-titers-tree_viral_library"]
        ],
        circulating_strain_type=config["circulating_strain_type"],
        past_library_strain_type=config["past_library_strain_type"],
    )
