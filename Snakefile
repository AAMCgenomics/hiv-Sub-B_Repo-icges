rule all:
    input:
        auspice_json = "auspice/sub_b_hiv.json",

input_fasta = "data/sequences.fasta",
input_metadata = "data/metadata.tsv",
dropped_strains = "config/dropped_strains.txt",
reference = "config/reference.fasta",
annotations = "config/reference.gb"
colors = "config/colors.tsv",
lat_longs = "config/lat_longs.tsv",
auspice_config = "config/auspice_config.json"

rule download:
    """
    Downloading sequences and metadata from data.nextstrain.org
    """
    output:
        sequences="data/sequences.fasta"
    params:
        sequences_url="https://raw.githubusercontent.com/AAMCgenomics/testdata/refs/heads/main/HIV1_NXT_2021_genome_DNA.fasta"
    log:
        "logs/download.txt",
    benchmark:
        "benchmarks/download.txt"
    shell:
        r"""
        exec &> >(tee {log:q})

        curl -fsSL --compressed {params.sequences_url:q} --output {output.sequences:q}
        """

rule make_metadata:
    message: """pull metadata from description of sequences"""
    input:
        "data/sequences.fasta"
    output:
        "results/metadata.tsv"
    run:
        from Bio import SeqIO
        import pandas as pd
        metadata = [{'strain':'NC_001802','subtype':'B', 'country':'FR', 'date':1983, 'accession':'NC_001802', 'name':"HXB2_reference", 'Origin':"Other"}]
        fields = {'strain': -1, 'subtype': 0, 'country': 1, 'date': 2, 'accession': -1,  'name': [3, -1], 'country': 1}
        accessions = {metadata[0]['strain']}
        for fname in input:
            for record in SeqIO.parse(fname, "fasta"):
                entries = record.id.split(".")
                if len(entries)<5:
                    print(entries)
                    continue
                datum = {k: entries[v] if type(v)==int else '.'.join(entries[v[0]:v[1]]) for k, v in fields.items()}
                subtype = datum['subtype']
                if subtype in subtypes_to_exclude:
                    continue

                if '_' in subtype:
                    datum['subtype'] = 'CRF'+subtype
                elif subtype not in subtypes_to_include:
                    datum['subtype'] = 'other'
                try:
                    if datum['date']< '30':
                        datum['date'] = 2000 + int(datum['date'])
                    else:
                        datum['date'] = 1900 + int(datum['date'])
                except:
                    datum['date'] = None
                try:
                    if datum['country'] == 'PA' :
                        datum['Origin'] = 'Panama'
                    else:
                        datum['Origin'] = 'Other'
                except:
                    datum['Origin'] = None
                if datum['strain'] in accessions:
                    continue
                accessions.add(datum['strain'])
                metadata.append(datum)
        pd.DataFrame(metadata).to_csv(output[0], sep='\t', index=False)


rule clean:
    message: "Removing directories: {params}"
    params:
        "results ",
        "auspice"
    shell:
        "rm -rfv {params}"
