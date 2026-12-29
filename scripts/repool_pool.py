"""Compute the re-pooling of a library pool from the composition `seqneut-pipeline` measured.

Writes a CSV giving, per strain, its share of the pool, whether it is left out of the
re-pooling, and either `ratio_to_add`, the volume to add relative to a typical strain to
re-pool the library so that its strains are equally represented, or `fold_of_even_share`,
how balanced the pool came out. A strain below `low_titer_frac_of_even_share` or named in
`excluded_strains` is left out, as balancing it would take a volume out of all proportion
to what it contributes and so would set the volume of the whole pool.

Scaling the ratios to a total pool volume is left to whoever makes the pool, as the volume
available is set by the stocks on hand.

The re-pooling assumes that the pool was made by mixing **equal volumes** of each strain's
stock. That is what makes a strain's share of the reads proportional to the titer of its
stock, and so what lets the re-pool's titer be computed as the volume-weighted mean of
those shares. A pool mixed any other way breaks that step, and nothing in the data gives it
away, so `pooled_by_equal_volume` records how a pool was made. For a pool not mixed that
way, such as a trial re-pool already balanced by volume, the re-pooling is not computed and
the CSV gives each strain's share as a multiple of an even share, `fold_of_even_share`.

"""

import math
import sys

import pandas as pd

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

pool = snakemake.wildcards.pool
config = snakemake.params.repool_config
addtl_viral_cols = list(snakemake.params.addtl_viral_cols)

required_keys = {
    "pooled_by_equal_volume",
    "low_titer_frac_of_even_share",
    "excluded_strains",
}
if set(config) != required_keys:
    raise ValueError(
        f"`repool_pools` {pool} has keys {sorted(config)}, but needs exactly "
        f"{sorted(required_keys)}"
    )
if not isinstance(config["pooled_by_equal_volume"], bool):
    raise ValueError(f"'pooled_by_equal_volume' of {pool} must be true or false")
low_titer_frac_of_even_share = config["low_titer_frac_of_even_share"]
if not 0 <= low_titer_frac_of_even_share < 1:
    raise ValueError(f"'low_titer_frac_of_even_share' of {pool} must be in [0, 1)")
excluded_strains = config["excluded_strains"]

# Only a strain's volume can be changed, so the re-pooling balances strains, which needs
# the pool analyzed per strain.
if snakemake.params.analyze_by != "strain":
    raise ValueError(
        f"`analyze_pools` {pool} has 'analyze_by' {snakemake.params.analyze_by!r}, but "
        "re-pooling needs it to be 'strain'"
    )

(summary,) = pd.read_csv(snakemake.input.pool_summary).to_dict("records")
composition = pd.read_csv(
    snakemake.input.barcode_composition, dtype={"barcode": str, "strain": str}
)
# With no linear range the pipeline writes no composition, which is not something to
# re-pool from.
if composition.empty or pd.isna(summary["analysis_dilution"]):
    raise ValueError(
        f"`seqneut-pipeline` found no linear range for pool {pool}, so it measured no "
        "composition to re-pool from; see its report, and set `linear_range_wells` in "
        "`analyze_pools` if the wells to read are known"
    )
analysis_dilution = summary["analysis_dilution"]
# Whether a window of the dilution series within tolerance of the ideal slope centers on the
# analysis dilution. Not so where `linear_range_wells` names wells the fit did not locate,
# and then that dilution is not shown to be in the linear range, which the predicted
# dilution of the re-pool rests on.
in_linear_range = summary["linear_range_strict"]
if not isinstance(in_linear_range, bool):
    raise ValueError(
        f"'linear_range_strict' of pool {pool} is {in_linear_range!r}, not True or False"
    )

# A strain's share is the sum of its barcodes' shares, as the per-well shares are summed
# before being averaged over the wells.
strain_means = (
    composition.groupby(["strain", *addtl_viral_cols], as_index=False, dropna=False)
    .aggregate(
        n_barcodes=pd.NamedAgg("barcode", "count"),
        mean_fraction_per_strain=pd.NamedAgg("mean_fraction", "sum"),
    )
    .sort_values("mean_fraction_per_strain", ascending=False)
    .reset_index(drop=True)
)
n_strains = len(strain_means)
if n_strains != strain_means["strain"].nunique() or n_strains != summary["n_strains"]:
    raise ValueError(
        f"pool {pool} has {strain_means['strain'].nunique()} strains in its composition, "
        f"{n_strains} with their annotations, and {summary['n_strains']} in its summary"
    )

# Validated against the strains measured so that a misspelled name fails rather than
# silently excluding nothing.
unknown_excluded = set(excluded_strains) - set(strain_means["strain"])
if unknown_excluded:
    raise ValueError(
        f"'excluded_strains' for pool {pool} names {sorted(unknown_excluded)}, which are "
        "not strains of this pool"
    )
strain_means["excluded"] = strain_means["strain"].isin(excluded_strains)

# Threshold as a fraction of the share a strain would hold if every strain were evenly
# represented, so that it does not have to be re-chosen as strains are added or dropped.
low_titer_frac = low_titer_frac_of_even_share / n_strains
strain_means["low_titer"] = strain_means["mean_fraction_per_strain"] < low_titer_frac
repooled = ~(strain_means["low_titer"] | strain_means["excluded"])
if not repooled.any():
    raise ValueError(
        f"every strain of pool {pool} is either below the low-titer threshold of "
        f"{low_titer_frac:.3g} or named in 'excluded_strains', so there is nothing to "
        "re-pool"
    )
low_titer_strains = strain_means[strain_means["low_titer"] & ~strain_means["excluded"]]
print(f"{len(low_titer_strains)} strains are below a fraction of {low_titer_frac:.3g}")


print(
    f"Composition of pool {pool} measured in wells {summary['analysis_wells']} at a "
    f"{analysis_dilution:g}-fold dilution"
)
if not in_linear_range:
    print(
        f"WARNING: the {analysis_dilution:g}-fold dilution is not shown to be in the "
        "linear range: `linear_range_wells` set the wells, and no window of the dilution "
        "series within tolerance of the ideal slope centers on their dilution"
    )

if not config["pooled_by_equal_volume"]:
    strain_means["fold_of_even_share"] = (
        strain_means["mean_fraction_per_strain"] * n_strains
    )
    repooling_math = strain_means[
        [
            "strain",
            *addtl_viral_cols,
            "n_barcodes",
            "mean_fraction_per_strain",
            "fold_of_even_share",
            "low_titer",
            "excluded",
        ]
    ]
    print(
        "fold_of_even_share ranges from "
        f"{repooling_math['fold_of_even_share'].min():.2g} to "
        f"{repooling_math['fold_of_even_share'].max():.2g}"
    )

else:
    # Normalized so that its geometric mean over the re-pooled strains is one, making it
    # the volume of a strain relative to that of a typical strain. Only the ratios between
    # strains matter, as scaling them to a total pool volume cancels any constant factor.
    repooled_fracs = strain_means.loc[repooled, "mean_fraction_per_strain"]
    geometric_mean_fraction = math.exp(repooled_fracs.map(math.log).mean())
    strain_means["ratio_to_add"] = geometric_mean_fraction / repooled_fracs
    repooling_math = strain_means[
        [
            "strain",
            *addtl_viral_cols,
            "n_barcodes",
            "mean_fraction_per_strain",
            "low_titer",
            "excluded",
            "ratio_to_add",
        ]
    ]
    assert repooling_math.loc[repooled, "ratio_to_add"].notna().all()
    assert repooling_math.loc[~repooled, "ratio_to_add"].isna().all()

    # The pool was made by mixing equal volumes of each strain, so a strain's share `g` of
    # the reads is proportional to the titer of its stock, and the pool's titer is the mean
    # of those stock titers. The re-pool mixes volume `V` of each strain instead, so its
    # titer is the `V`-weighted mean of the same stock titers. `ratio_to_add` stands in for
    # `V`, as a constant factor cancels.
    repooled_means = strain_means[repooled]
    relative_titer = (
        n_strains
        * (
            repooled_means["ratio_to_add"] * repooled_means["mean_fraction_per_strain"]
        ).sum()
        / repooled_means["ratio_to_add"].sum()
    )
    print(f"Re-pool is {relative_titer:.4f} of the current pool's titer")
    # A starting point for titrating the re-pool, which assumes reads are proportional to
    # infectivity and stock titers are unchanged; only meaningful from a dilution in the
    # linear range.
    if in_linear_range:
        print(
            "Predicted dilution of the re-pool: about "
            f"{analysis_dilution * relative_titer:.0f}-fold"
        )

# four significant digits, far finer than any volume scaled from these ratios can be
# pipetted, as the pipeline writes the composition they come from
repooling_math.to_csv(snakemake.output.repooling_math, index=False, float_format="%.4g")
