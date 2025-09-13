
from Bio import SeqIO
import pandas as pd
import argparse

# Subtypes lists (customize as needed)
subtypes_to_exclude = ['U', 'UO', 'O','N', 'P', 'CPZ', 'GOR']
subtypes_to_include = ['A1', 'A2', 'A3', 'A4', 'A6', 'A7', 'A8', 'B', 'C', 'D', 'F1', 'F2', 'G', 'H', 'J', 'K', 'L']

def main():
    parser = argparse.ArgumentParser(description='Create metadata file from fasta names')
    parser.add_argument('--fasta', type=str, required=True, help='Input fasta file')
    parser.add_argument('--output', type=str, required=True, help='Output metadata TSV file')
    args = parser.parse_args()

    metadata = [{
        'strain': 'NC_001802',
        'subtype': 'B',
        'country': 'FR',
        'date': 1983,
        'accession': 'NC_001802',
        'name': "HXB2_reference",
        'Origin': "Other"
    }]

    # Field mapping for parsing record IDs
    fields = {
        'strain': -1,
        'subtype': 0,
        'country': 1,
        'date': 2,
        'accession': -1,
        'name': [3, -1]
    }

    accessions = {metadata[0]['strain']}
    with open(args.fasta) as fasta_handle:
        for record in SeqIO.parse(fasta_handle, "fasta"):
            entries = record.id.split(".")
            if len(entries) < 5:
                print(f"Skipping: {entries}")
                continue
            datum = {}
            for k, v in fields.items():
                try:
                    if type(v) == int:
                        datum[k] = entries[v]
                    else:
                        datum[k] = '.'.join(entries[v[0]:v[1]])
                except Exception:
                    datum[k] = None
            subtype = datum['subtype']
            if subtype in subtypes_to_exclude:
                continue

            if '_' in subtype:
                datum['subtype'] = 'CRF' + subtype
            elif subtype not in subtypes_to_include:
                datum['subtype'] = 'other'
            try:
                date_val = int(datum['date'])
                if date_val < 30:
                    datum['date'] = 2000 + date_val
                else:
                    datum['date'] = 1900 + date_val
            except Exception:
                datum['date'] = None
            try:
                if datum['country'] == 'PA':
                    datum['Origin'] = 'Panama'
                else:
                    datum['Origin'] = 'Other'
            except Exception:
                datum['Origin'] = None
            if datum['strain'] in accessions:
                continue
            accessions.add(datum['strain'])
            metadata.append(datum)
    pd.DataFrame(metadata).to_csv(args.output, sep='\t', index=False)

if __name__ == "__main__":
    main()