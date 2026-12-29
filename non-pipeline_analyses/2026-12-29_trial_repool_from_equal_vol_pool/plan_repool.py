"""Plan a small-scale trial re-pool of the library from the 2026-12-23 equal-volume
pool composition.

The trial pool is made and sequenced before any full-scale pool is committed to, so that
the proportions it is mixed at are measured on a pool small enough to throw away. The
volumes of a full-scale pool are not written out: they would come from this pool's
measurement of the proportions rather than from the equal-volume pool's, and the stock on
hand has not been measured tube by tube. The ceiling the stock implies is reported, as it
says which strain a full-scale pool would run out of first.

A strain whose share of SMALL_SCALE_POOL_TARGET_UL falls below MIN_PIPETTE_UL is instead
pre-diluted: SOURCE_VOLUME_UL of its stock into diluent, at whichever of DILUTION_TIERS
is the smallest that brings the pool-bound aliquot back to at least MIN_PIPETTE_UL. Both
steps are then volumes that can be pipetted accurately: the dilution is made from
SOURCE_VOLUME_UL rather than from the pipetting floor itself, and most of it is discarded.
The pool a strain's own share is measured against is of neat virus, so a diluted strain
brings diluent into the tube on top of it and the tube holds more than the target.

Run from this directory. Reads only `config.yml`, `results/` and `data/`, and writes only
its output CSV here.
"""

from pathlib import Path

import pandas as pd
import yte

CONFIG_YML = Path("../../config.yml")
POOL_CSV = Path("../../results/library_qc/20261223_equal_vol_pool_repooling_math.csv")
VIRAL_LIBRARY_CSV = Path(
    "../../data/viral_libraries/flu-seqneut-2026to2027-barcode-to-strain-designed.csv"
)
SMALL_SCALE_OUTPUT_CSV = Path("small_scale_repool.csv")

# Total volume of neat virus in the small-scale trial pool.
SMALL_SCALE_POOL_TARGET_UL = 1000

# Smallest volume that can be pipetted accurately by hand.
MIN_PIPETTE_UL = 2

# Stock pipetted into diluent to make a pre-dilution, the same for every tier so only the
# diluent volume differs between them. Well above MIN_PIPETTE_UL, so the dilution a
# strain's pool volume is drawn from is itself made accurately.
SOURCE_VOLUME_UL = 10

# Single-step dilution factors a strain needing pre-dilution snaps up to (the smallest
# tier that still clears MIN_PIPETTE_UL).
DILUTION_TIERS = [4, 10]

if DILUTION_TIERS != sorted(DILUTION_TIERS):
    raise ValueError("DILUTION_TIERS must be sorted ascending")

with open(CONFIG_YML) as f:
    config = yte.process_yaml(f)["repool_planning"]
available_volume_uL = config["available_volume_per_strain"]
fold_overrides = config["fold_of_even_share_overrides"]

pool = pd.read_csv(POOL_CSV, dtype={"strain": str})
viral_library = pd.read_csv(
    VIRAL_LIBRARY_CSV,
    dtype={"strain": str, "shortname_strain": str},
)

if pool["strain"].duplicated().any():
    raise ValueError(f"duplicate strains in {POOL_CSV}")

strain_cols = viral_library[["strain", "shortname_strain"]].drop_duplicates()
if strain_cols["strain"].duplicated().any():
    raise ValueError(
        f"a strain has more than one shortname_strain in {VIRAL_LIBRARY_CSV}"
    )
if strain_cols["shortname_strain"].duplicated().any():
    raise ValueError(f"two strains share a shortname in {VIRAL_LIBRARY_CSV}")

missing_shortname = set(pool["strain"]) - set(strain_cols["strain"])
if missing_shortname:
    raise ValueError(
        f"{VIRAL_LIBRARY_CSV} has no shortname for {sorted(missing_shortname)}"
    )

unknown_override = set(fold_overrides) - set(pool["strain"])
if unknown_override:
    raise ValueError(
        f"'fold_of_even_share_overrides' names {sorted(unknown_override)}, which are "
        f"not strains of {POOL_CSV}"
    )

# An override replaces the share the pool measured, as for a strain whose measurement is
# distrusted or absent, so it may bring back a strain below the low-titer threshold but not
# one named in `excluded_strains`, which would silently bypass that list.
override_excluded = sorted(
    set(fold_overrides) & set(pool.loc[pool["excluded"], "strain"])
)
if override_excluded:
    raise ValueError(
        f"'fold_of_even_share_overrides' names {override_excluded}, which are in "
        "'excluded_strains'; remove the override or stop excluding the strain"
    )

pool = pool.merge(strain_cols, on="strain", validate="one_to_one")

# `ratio_to_add` is the geometric mean share of the re-pooled strains over a strain's own
# share, so the product of the two is the same constant for every strain the analysis
# re-pooled; an override's ratio is that constant over its estimated share.
measured = pool[pool["ratio_to_add"].notna()]
geometric_mean_fraction = (
    measured["ratio_to_add"] * measured["mean_fraction_per_strain"]
).iloc[0]
assert (
    (measured["ratio_to_add"] * measured["mean_fraction_per_strain"])
    .sub(geometric_mean_fraction)
    .abs()
    .lt(1e-3 * geometric_mean_fraction)
    .all()
)
for strain, fold in fold_overrides.items():
    pool.loc[pool["strain"] == strain, "ratio_to_add"] = geometric_mean_fraction / (
        fold / len(pool)
    )

# a strain the pool analysis left out of the re-pooling has no ratio, and an override
# supplies one for a strain re-pooled from different stock than the pool measured
repooled = pool[pool["ratio_to_add"].notna()].copy()
excluded = pool[pool["ratio_to_add"].isna()].copy()
ratio_sum = repooled["ratio_to_add"].sum()

# --- what the stock on hand would allow at these proportions -----------------------------

# if this strain were the limiting one, this is the largest total pool its stock allows
max_pool_if_limiting = available_volume_uL * ratio_sum / repooled["ratio_to_add"]
max_total_pool_uL = max_pool_if_limiting.min()
limiting_strain = repooled.loc[max_pool_if_limiting.idxmin(), "strain"]

# --- the small-scale trial pool ----------------------------------------------------------

repooled["target_uL"] = (
    repooled["ratio_to_add"] / ratio_sum * SMALL_SCALE_POOL_TARGET_UL
)

needs_predilution = repooled["target_uL"] < MIN_PIPETTE_UL


def pick_tier(factor):
    """Smallest configured dilution tier that is at least `factor`."""
    for tier in DILUTION_TIERS:
        if tier >= factor:
            return tier
    raise ValueError(
        f"dilution factor {factor:.2f} exceeds the largest configured tier "
        f"{DILUTION_TIERS[-1]}; add a bigger tier to DILUTION_TIERS"
    )


repooled["dilution_factor"] = (
    (MIN_PIPETTE_UL / repooled.loc[needs_predilution, "target_uL"])
    .apply(pick_tier)
    .reindex(repooled.index)
)
repooled["dilute_stock_uL"] = (
    repooled["dilution_factor"]
    .notna()
    .map({True: SOURCE_VOLUME_UL, False: float("nan")})
)
repooled["dilute_IGM_uL"] = (repooled["dilution_factor"] - 1) * SOURCE_VOLUME_UL

# The volume to pipette into the pool, in the column naming the vessel it comes out of, so
# that which vessel to draw from is not a flag to read but the only column with a number
# in it. A diluted strain's aliquot is larger than the neat volume it delivers by exactly
# the dilution factor.
repooled["uL_from_stock"] = repooled["target_uL"].where(~needs_predilution)
repooled["uL_from_dilution"] = (
    repooled["target_uL"] * repooled["dilution_factor"]
).where(needs_predilution)

aliquot = repooled["uL_from_stock"].fillna(repooled["uL_from_dilution"])
overdrawn = (
    repooled["uL_from_dilution"] > repooled["dilution_factor"] * SOURCE_VOLUME_UL
)
if overdrawn.any():
    raise ValueError(
        "a dilution is too small to draw the pool aliquot from: "
        f"{repooled.loc[overdrawn, 'strain'].tolist()}"
    )
if (aliquot < MIN_PIPETTE_UL).any():
    raise ValueError("a pool aliquot is still below MIN_PIPETTE_UL after pre-dilution")
if aliquot.isna().any():
    raise ValueError("a re-pooled strain has no volume to pipette")

# --- outputs ----------------------------------------------------------------------------

id_cols = ["shortname_strain", "strain"]

# every shortname ends in a number, which orders the strains within the library the rest
# of the shortname names; sorting on the whole string instead would put 10 before 2
shortname_parts = pool["shortname_strain"].str.extract(r"^(?P<prefix>.*?)(?P<num>\d+)$")
if shortname_parts["num"].isna().any():
    raise ValueError(
        "shortnames not ending in a number: "
        f"{pool.loc[shortname_parts['num'].isna(), 'shortname_strain'].tolist()}"
    )
sort_key = pd.DataFrame(
    {
        "prefix": shortname_parts["prefix"],
        "num": shortname_parts["num"].astype(int),
        "shortname_strain": pool["shortname_strain"],
    }
)


volume_cols = ["dilute_stock_uL", "dilute_IGM_uL", "uL_from_stock", "uL_from_dilution"]

# a strain left out of the re-pooling is written with its volumes blank, as the empty
# fields of a float column, so that the table lists the whole library and says of every
# strain what to do with it
blank = excluded.reindex(columns=id_cols + volume_cols)
blank[volume_cols] = blank[volume_cols].astype(float)

table = pd.concat([repooled[id_cols + volume_cols], blank], ignore_index=True)
table = table.merge(sort_key, on="shortname_strain", validate="one_to_one")
table.sort_values(["prefix", "num"]).drop(columns=["prefix", "num"]).to_csv(
    SMALL_SCALE_OUTPUT_CSV, index=False, float_format="%.5g"
)
print(f"Wrote {SMALL_SCALE_OUTPUT_CSV}")

print(f"\n{len(repooled)} strains re-pooled, {len(excluded)} left out")
for strain, fold in fold_overrides.items():
    print(f"  {strain} at {fold} of an even share, overriding what this pool measured")
print(f"left out, nothing to add: {sorted(excluded['strain'])}")

n_diluted = int(needs_predilution.sum())
pool_liquid_uL = aliquot.sum()
print(f"\nTrial pool: {SMALL_SCALE_POOL_TARGET_UL} uL of neat virus")
print(f"  {n_diluted} strains pre-diluted, {len(repooled) - n_diluted} pipetted neat")
for tier, group in repooled.groupby("dilution_factor"):
    print(
        f"    {tier:g}x: {len(group)} strains, {SOURCE_VOLUME_UL:g} uL stock + "
        f"{(tier - 1) * SOURCE_VOLUME_UL:g} uL IGM, draw "
        f"{group['uL_from_dilution'].min():.2f}-{group['uL_from_dilution'].max():.2f} uL"
    )
print(f"  aliquots {aliquot.min():.2f}-{aliquot.max():.2f} uL")
print(
    f"  {pool_liquid_uL:.1f} uL of liquid in the tube, the diluted strains bringing IGM "
    f"in with them, so the pool is {SMALL_SCALE_POOL_TARGET_UL / pool_liquid_uL:.3f}x "
    "the concentration of one pipetted entirely neat"
)
print(
    "  stock used "
    f"{repooled['dilute_stock_uL'].fillna(repooled['target_uL']).sum():.0f} uL, the "
    "dilutions mostly discarded"
)

print(
    f"\nAt these proportions the stock on hand would allow {max_total_pool_uL:.0f} uL"
)
print(
    f"  of pool before {limiting_strain} ran out, its whole "
    f"{available_volume_uL} uL going in. A full-scale pool is not planned from that: its "
    "proportions come from sequencing the trial pool, and the stock has not been measured"
)
print("  tube by tube, so the figure stands only as which strain is the first to limit")
