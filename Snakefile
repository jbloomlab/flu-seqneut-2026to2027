"""Top-level ``snakemake`` file that runs analysis.

The core analysis is done by the `seqneut-pipeline` submodule; the additional analyses
specific to this project are in the `.smk` files in `rules/`, each of which defines the
final outputs it contributes to `rule all`.

The library has been designed but not yet assayed, so there are no plates for
`seqneut-pipeline` to process: it validates the viral library and builds the docs, and
the rest of what it does begins once `plates` and `sera` are configured.

"""


configfile: "config.yml"


include: "seqneut-pipeline/seqneut-pipeline.smk"
include: "rules/library_qc.smk"
include: "rules/trees.smk"


rule all:
    input:
        seqneut_pipeline_outputs,
        library_qc_outputs,
        trees_outputs,
