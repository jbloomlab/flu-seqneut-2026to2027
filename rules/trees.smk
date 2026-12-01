"""Building of the `nextstrain-prot-titers-tree` protein trees for each subtype.

The library has not been assayed yet, so these trees carry no titers: every tree's
`titers` is null in the configuration, which `nextstrain-prot-titers-tree` supports, and
the rules below build only the alignment and metadata each tree needs. When there is
titer data, this file gains the titer inputs and colorings that the equivalent file in
flu-seqneut-2026 has.
"""


rule nextstrain_prot_titers_tree_alignment_and_metadata:
    """Build the alignment and metadata used by `nextstrain-prot-titers-tree`."""
    input:
        viral_libraries_csv=config["viral_libraries"][
            config["nextstrain-prot-titers-tree_viral_library"]
        ],
    output:
        **{
            f"alignment_{subtype}": f"results/nextstrain-prot-titers-tree/{subtype}/alignment.fa"
            for subtype in config["subtypes"]
        },
        **{
            f"metadata_{subtype}": f"results/nextstrain-prot-titers-tree/{subtype}/metadata.tsv"
            for subtype in config["subtypes"]
        },
    log:
        "results/logs/nextstrain_prot_titers_tree_alignment_and_metadata.txt",
    conda:
        "../seqneut-pipeline/environment.yml"
    params:
        subtypes=config["subtypes"],
        prefix_alignment=config["nextstrain-prot-titers-tree_prefix_alignment"],
    script:
        "../scripts/nextstrain_prot_titers_tree_alignment_and_metadata.py"


# run the nextstrain-prot-titers-tree submodule on each subtype
for subtype in config["subtypes"]:
    module_name = f"nextstrain-prot-titers-tree_{subtype}"

    module:
        name: module_name
        snakefile:
            "../nextstrain-prot-titers-tree/Snakefile"
        config:
            config["nextstrain-prot-titers-tree_config"][subtype]

    use rule * from module_name as module_name*


# auspice JSONs built by the module above. No measurements JSONs, as no tree has titers.
trees_outputs = [
    tree_config["auspice_json"]
    for tree_config in config["nextstrain-prot-titers-tree_config"].values()
]
