"""QC of the viral library itself, as opposed to the neutralization titers.

`seqneut-pipeline` analyzes the plates that infect each well with a single virus and the
composition of the library pools (`analyze_pools`). This file computes the re-pooling from
those compositions.

"""

import re

# Read with a default of empty rather than required, as `seqneut-pipeline` does not require
# a project to analyze pools.
analyze_pools = config.get("analyze_pools") or {}
# Read with a default of empty rather than required, as a project need not re-pool.
repool_pools = config.get("repool_pools") or {}

# Checked here rather than in the scripts because only the workflow sees every section, and
# a misnamed pool would otherwise surface as an obscure missing-input error.
_unknown_repools = sorted(set(repool_pools) - set(analyze_pools))
if _unknown_repools:
    raise ValueError(
        f"`repool_pools` names {_unknown_repools}, which are not in `analyze_pools`"
    )

# Place the pipeline's library QC reports ahead of this project's headings in the docs
add_htmls_to_docs["Library quality-control"] = {}


rule repool_pool:
    """Compute the re-pooling of a library pool from its measured composition."""
    input:
        barcode_composition="results/pool_composition/{pool}_barcode_composition.csv",
        pool_summary="results/pool_composition/{pool}_pool_summary.csv",
    output:
        repooling_math="results/library_qc/{pool}_repooling_math.csv",
    log:
        "results/logs/repool_pool_{pool}.txt",
    wildcard_constraints:
        pool="|".join(map(re.escape, repool_pools)) or "(?!)",
    conda:
        "../seqneut-pipeline/environment.yml"
    params:
        analyze_by=lambda wc: analyze_pools[wc.pool]["analyze_by"],
        addtl_viral_cols=lambda wc: analyze_pools[wc.pool]["addtl_viral_cols_to_show"],
        repool_config=lambda wc: repool_pools[wc.pool],
    script:
        "../scripts/repool_pool.py"


library_qc_outputs = expand(rules.repool_pool.output.repooling_math, pool=repool_pools)
