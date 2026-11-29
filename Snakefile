"""Top-level ``snakemake`` file that runs analysis.

The library has been designed but not yet assayed, so this pipeline does not yet run
`seqneut-pipeline` itself: there are no barcode FASTQs for it to process. What it builds
are the protein trees of the designed library, defined in `rules/trees.smk`, which takes
its strains from the construct order under `non-pipeline_analyses/library_design/`.

`seqneut-pipeline` is a submodule here so that the analyses of the assay data can be
added to this same pipeline once that data exists, as in flu-seqneut-2026; at that point
this file includes `seqneut-pipeline/seqneut-pipeline.smk` and adds
`seqneut_pipeline_outputs` to `rule all`.

"""


configfile: "config.yml"


include: "rules/trees.smk"


rule all:
    input:
        trees_outputs,
