rule all:
    input:
        "auspice/auspice.json"
#        "results/traits.json"
#        "data/sequences_renamed.fasta",
#        "data/metadata.tsv",
#        "results/filtered.fasta",
#        "results/alignment.fasta",
#        "results/masked.fasta",
#        "results/sequence_index.tsv"

input_fasta = "data/sequences.fasta",
annotation_gff3 = "config/genome_annotation.gff3",
pjsonfile = "config/pathogen.json",
maskingfile = "config/mask_for_tree.bed"
#input_metadata = "data/metadata.tsv",
#dropped_strains = "config/dropped_strains.txt",
exclude_sequences = "config/exclude.txt"
reference = "config/reference.fasta",
colors = "config/colors.tsv",
lat_longs = "config/lat_longs.tsv",
auspice_config = "config/auspice_config.json"


genes = ["pro", "RT-p66", "RT-p51", "INT",
         "p17", "p24", "p2", "p7", "p1", "p6",
         "vif", "vpr", "tat",  "rev", "vpu",
         "gp120", "gp41", "nef"]


rule make_metadata_and_index_seqs:
    message: """pull metadata from description of sequences"""
    input:
        sequences = input_fasta
    output:
        metadata = "data/metadata.tsv" ,
        sequence_index = "results/sequence_index.tsv"
    shell:
        """
        python scripts/get_meta_from_fastaname.py --fasta {input.sequences} --output {output.metadata}
        augur index \
            --sequences {input.sequences} \
            --output {output.sequence_index}        
        """
        
rule rename_sequences:
    message: """pull metadata from description of sequences"""
    input:
        sequences = input_fasta,
        exclude =  exclude_sequences
    output:
        renamed = "data/sequences_renamed.fasta"
    shell:
        """
        python scripts/rename_fastas.py --sequences  {input.sequences} --exclude {input.exclude} --output  {output.renamed}
        """


rule filter:
    message:
        """
        Filtering to
          - {params.sequences_per_group} sequence(s) per {params.group_by!s}
          - from {params.min_date} onwards
          - excluding strains in {input.exclude}
        """
    input:
        sequences = "data/sequences_renamed.fasta",
        sequence_index = "results/sequence_index.tsv",
        metadata = "data/metadata.tsv",
        exclude = exclude_sequences
    output:
        sequences = "results/filtered.fasta"
    params:
        group_by = "country date ",
        sequences_per_group = 20,
        min_date = 1970

    shell:
        """
        augur filter \
            --sequences {input.sequences} \
            --sequence-index {input.sequence_index} \
            --metadata {input.metadata} \
            --exclude {input.exclude} \
            --output-sequences {output.sequences} \
            --group-by {params.group_by} \
            --exclude-where "subtype!=B"  \
            --sequences-per-group {params.sequences_per_group} \
            --min-date {params.min_date}
        """


rule align:
    message: """aligning sequences to the reference using nextclade v3"""
    input:
        sequences = "results/filtered.fasta",
        ref = reference,
        annotation = annotation_gff3,
        pjson = pjsonfile 
    output:
        alignment = "results/alignment.fasta",
        translations = expand("results/translation_{gene}.fasta", gene=genes)
    params:
        translations = lambda w:"results/translation_{cds}.fasta"
    threads: 4
    shell:
        """
        nextclade3 run -j {threads} --input-ref {input.ref} \
                   --input-pathogen-json {input.pjson} --input-annotation {input.annotation} \
                   --output-fasta {output.alignment} --output-translations {params.translations} \
                   --include-reference --output-csv results/nextclade.csv  \
                   {input.sequences}
        """

rule mask_for_tree:
    input:
        sequences = "results/alignment.fasta",
        mask = maskingfile
    output:
        masked = "results/masked.fasta"
    shell:
        """
        augur mask --mask {input.mask} --sequences {input.sequences} --output {output.masked}
        """

rule tree:
    message: "Building tree"
    input:
        alignment = "results/masked.fasta"
    output:
        tree = "results/tree_raw.nwk"
    shell:
        """
        augur tree \
            --alignment {input.alignment} \
            --output {output.tree}
        """

rule refine:
    message:
        """
        Refining tree
          - estimate timetree
          - use {params.coalescent} coalescent timescale
          - estimate {params.date_inference} node dates
          - filter tips more than {params.clock_filter_iqd} IQDs from clock expectation
        """
    input:
        tree = "results/tree_raw.nwk",
        alignment = "results/masked.fasta",
        metadata = "data/metadata.tsv"
    output:
        tree = "results/tree.nwk",
        node_data = "results/branch_lengths.json"
    params:
        coalescent = "opt",
        date_inference = "marginal",
        clock_filter_iqd = 4
    shell:
        """
        augur refine \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --metadata {input.metadata} \
            --output-tree {output.tree} \
            --output-node-data {output.node_data} \
            --timetree \
            --coalescent {params.coalescent} \
            --date-confidence \
            --date-inference {params.date_inference} \
            --clock-filter-iqd {params.clock_filter_iqd}  \
            --stochastic-resolve
        """
        
rule ancestral:
    message: "Reconstructing ancestral sequences and mutations"
    input:
        tree = "results/tree.nwk",
        alignment = "results/masked.fasta"
    output:
        node_data = "results/nt_muts.json"
    params:
        inference = "joint"
    shell:
        """
        augur ancestral \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --output-node-data {output.node_data} \
            --inference {params.inference}
        """

rule traits:
    message: "Inferring ancestral traits for {params.columns!s}"
    input:
        tree = "results/tree.nwk",
        metadata = "data/metadata.tsv"
    output:
        node_data = "results/traits.json",
    params:
        columns = "subtype country date Origin"
    shell:
        """
        augur traits \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --output-node-data {output.node_data} \
            --columns {params.columns} \
            --confidence
        """

rule export:
    message: "Exporting data files for for auspice"
    input:
        tree = "results/tree.nwk",
        metadata = "data/metadata.tsv",
        branch_lengths = "results/branch_lengths.json",
        traits = "results/traits.json",
        nt_muts = "results/nt_muts.json",
#        aa_muts = rules.translate.output.node_data,
        colors = colors,
        lat_longs = lat_longs,
        auspice_config = auspice_config
    output:
        auspice_json = "auspice/auspice.json",
    shell:
        """
        augur export v2 \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --node-data {input.branch_lengths} {input.traits} {input.nt_muts}  \
            --colors {input.colors} \
            --lat-longs {input.lat_longs} \
            --auspice-config {input.auspice_config} \
            --include-root-sequence \
            --output {output.auspice_json}
        """
rule clean:
    shell:
        """
        rm -rf results
        rm -r dataset/tree.json
        """