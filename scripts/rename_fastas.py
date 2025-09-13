from Bio import SeqIO
import argparse

# Define subtypes to include (customize as needed)
subtypes_to_exclude = ['U', 'UO', 'O','N', 'P', 'CPZ', 'GOR']
subtypes_to_include = ['A1', 'A2', 'A3', 'A4', 'A6', 'A7', 'A8', 'B', 'C', 'D', 'F1', 'F2', 'G', 'H', 'J', 'K', 'L']

def main():
    parser = argparse.ArgumentParser(description="Rename sequences by accession and filter subtypes/exclusions.")
    parser.add_argument('--sequences', nargs='+', required=True, help="Input FASTA file(s)")
    parser.add_argument('--exclude', required=True, help="Text file with accession IDs to exclude (one per line)")
    parser.add_argument('--output', required=True, help="Output FASTA file")
    args = parser.parse_args()

    to_exclude = set()
    accessions = set()

    # Read exclusion list
    with open(args.exclude) as f_exclude:
        for line in f_exclude:
            to_exclude.add(line.strip())

    with open(args.output, "w") as f_out:
        for fname in args.sequences:
            for record in SeqIO.parse(fname, "fasta"):
                subtype = record.id.split(".")[0]
                record.id = record.id.split(".")[-1]
                if record.id in accessions or record.id in to_exclude:
                    continue
                if subtype in subtypes_to_include or '_' in subtype:
                    accessions.add(record.id)
                    record.description = ""
                    record.seq = record.seq.replace('-', '')
                    SeqIO.write(record, f_out, "fasta")

if __name__ == "__main__":
    main()