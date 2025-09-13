import argparse
import subprocess
import os

# List of genes for translation output
genes = [
    "pro", "RT-p66", "RT-p51", "INT",
    "p17", "p24", "p2", "p7", "p1", "p6",
    "vif", "vpr", "tat", "rev", "vpu",
    "gp120", "gp41", "nef"
]

def main():
    parser = argparse.ArgumentParser(description="Run Nextclade v3 alignment and translation for HIV genes.")
    parser.add_argument('--sequences', required=True, help="Input FASTA file with renamed sequences")
    parser.add_argument('--ref', required=True, help="Reference FASTA file")
    parser.add_argument('--annotation', required=True, help="Genome annotation GFF3 file")
    parser.add_argument('--pjson', required=True, help="Pathogen JSON config file")
    parser.add_argument('--output_alignment', required=True, help="Output alignment FASTA file")
    parser.add_argument('--output_csv', required=True, help="Output CSV file for Nextclade results")
    parser.add_argument('--output_translations_dir', required=True, help="Directory for gene translation FASTA files")
    parser.add_argument('--threads', type=int, default=4, help="Number of threads for Nextclade")
    args = parser.parse_args()

    # Ensure output directory for translations exists
    os.makedirs(args.output_translations_dir, exist_ok=True)

    # Build translation arguments
    translation_args = []
    for gene in genes:
        translation_args.extend([
            '--output-translations',
            os.path.join(args.output_translations_dir, f'translation_{gene}.fasta')
        ])

    # Build Nextclade command
    cmd = [
        'nextclade3', 'run',
        '-j', str(args.threads),
        '--input-ref', args.ref,
        '--input-pathogen-json', args.pjson,
        '--input-annotation', args.annotation,
        '--output-fasta', args.output_alignment,
        '--include-reference',
        '--output-csv', args.output_csv,
        args.sequences
    ] + translation_args

    print("Running command:")
    print(" ".join(cmd))
    subprocess.run(cmd, check=True)

if __name__ == "__main__":
    main()