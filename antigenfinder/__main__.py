import argparse
import sys
import logging
import os
from importlib.metadata import version as get_version

from antigenfinder.parse_vcf import process_vcf
from antigenfinder.prepare_gtf import TranscriptCache


def build_parser():
    try:
        pkg_version = get_version('antigenfinder')
    except Exception:
        pkg_version = 'unknown'

    parser = argparse.ArgumentParser(description='antigenfinder')
    parser.add_argument('-v', '--version', action='version', version=f'antigenfinder {pkg_version}')

    subparsers = parser.add_subparsers(title='subcommands', dest='subcommand')

    prepare_gtf_parser = subparsers.add_parser('prepare-gtf')
    prepare_gtf_parser.add_argument('--gtf-file', help='The path to the GTF file.', type=str, required=True)
    prepare_gtf_parser.add_argument('--fasta-file', help='The path to the genome FASTA file.', type=str, required=True)
    prepare_gtf_parser.add_argument('--cache-dir', help='The path where the output will be created.', type=str, required=False)
    prepare_gtf_parser.add_argument('--skip-processing-if-cached', help='An optional flag to skip re-processing. If the GFF DB exists in --cache-dir, it will be re-used, instead of re-processing the GTF, ', action="store_true", default=False, required=False)
    prepare_gtf_parser.add_argument('--debug-output', help='If provided, all inferred AA sequences will be written to this FASTA file. This can help troubleshoot processing of a GTF.', type=str, required=False)

    process_vcf_parser = subparsers.add_parser('process-vcf')
    process_vcf_parser.add_argument('--vcf-file', help='The path to the VCF file.', type=str, required=True)
    process_vcf_parser.add_argument('--source-sample', help='The name of the sample to test for neoantigens.', type=str, required=True)
    process_vcf_parser.add_argument('--aa-flank-window', help='The number of amino acids to report on either side of the variant', type=int, default=10, required=False)
    process_vcf_parser.add_argument('--output-file', help='The path where the output TSV will be written.', type=str, required=True)

    process_vcf_parser.add_argument('--gtf-file', help='The path to the GTF file.', type=str, required=True)
    process_vcf_parser.add_argument('--fasta-file', help='The path to the genome FASTA file.', type=str, required=True)
    process_vcf_parser.add_argument('--cache-dir', help='The path where the parsed GTF/FASTA output read or created.', type=str, required=False)
    process_vcf_parser.add_argument('--skip-processing-if-cached', help='An optional flag to skip re-processing. If the GFF DB exists in --cache-dir, it will be re-used, instead of re-processing the GTF, ', action="store_true", default=False, required=False)

    predict_parser = subparsers.add_parser('predict-epitopes', help='Run MHC class I predictors on mutant peptides from process-vcf output.')
    predict_parser.add_argument('--input', help='The process-vcf output TSV.', type=str, required=True)
    predict_parser.add_argument('--alleles', help='Comma-separated alleles, e.g. HLA-A*02:01,HLA-B*07:02. May also be a file with one allele per line.', type=str, required=True)
    predict_parser.add_argument('--predictors', help='Comma-separated predictors to run.', type=str, default='netmhcpan,mhcflurry,hlathena')
    predict_parser.add_argument('--lengths', help='Comma-separated peptide lengths.', type=str, default='8,9,10,11')
    predict_parser.add_argument('--output-prefix', help='Outputs are written to <prefix>.<tool>.tsv, <prefix>.merged.tsv and <prefix>.peptides.tsv.', type=str, required=True)
    predict_parser.add_argument('--skip-unavailable', help='Skip predictors that are not installed, instead of failing.', action='store_true', default=False)
    predict_parser.add_argument('--netmhcpan-path', help='Path to the netMHCpan executable. Defaults to $ANTIGENFINDER_NETMHCPAN, then PATH.', type=str, required=False)
    predict_parser.add_argument('--mhcflurry-path', help='Path to mhcflurry-predict. Defaults to $ANTIGENFINDER_MHCFLURRY, then PATH.', type=str, required=False)
    predict_parser.add_argument('--hlathena-path', help='Path to the HLAthena predict script or wrapper. Defaults to $ANTIGENFINDER_HLATHENA, then hlathena-predict on PATH.', type=str, required=False)
    predict_parser.add_argument('--work-dir', help='Parent directory for temporary files.', type=str, required=False)

    return parser


def _read_alleles(value: str) -> list[str]:
    if os.path.isfile(value):
        with open(value) as f:
            return [line.strip() for line in f if line.strip() and not line.startswith('#')]

    return [value]


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.subcommand == 'prepare-gtf':
        tc = TranscriptCache(gff_file = args.gtf_file, fasta_file = args.fasta_file, cache_dir = args.cache_dir, skip_if_exists = args.skip_processing_if_cached)

        if args.debug_output:
            print('Writing FASTA with all inferred AA sequences to {}'.format(args.debug_output))
            with open(args.output_file, mode='w') as out:
                total = 0
                for transcript in tc.gffdb.features_of_type('transcript'):
                    out.write(transcript.id + '\n')
                    aa = tc.find_transcript_sequence(transcript.id)
                    out.write(aa + '\n')
                    total += 1

                print('Total written: {}'.format(total))

        return 0


    elif args.subcommand == 'process-vcf':
        tc = TranscriptCache(gff_file = args.gtf_file, fasta_file = args.fasta_file, cache_dir = args.cache_dir, skip_if_exists = args.skip_processing_if_cached)
        process_vcf(vcf_file = args.vcf_file, source_sample = args.source_sample, transcript_cache = tc, aa_flank_window = args.aa_flank_window, output_file=args.output_file)
        return 0

    elif args.subcommand == 'predict-epitopes':
        from antigenfinder.epitopes import predict_epitopes
        from antigenfinder.epitopes.alleles import parse_alleles
        from antigenfinder.epitopes.peptides import read_process_vcf_output

        predict_epitopes(
            input_df=read_process_vcf_output(args.input),
            alleles=parse_alleles(_read_alleles(args.alleles)),
            predictors=[p.strip().lower() for p in args.predictors.split(',') if p.strip()],
            output_prefix=args.output_prefix,
            lengths=[int(x) for x in args.lengths.split(',') if x.strip()],
            executables={'netmhcpan': args.netmhcpan_path, 'mhcflurry': args.mhcflurry_path, 'hlathena': args.hlathena_path},
            skip_unavailable=args.skip_unavailable,
            workdir=args.work_dir,
        )
        return 0

    else:
        print('Unknown subcommand: {}'.format(args.subcommand))
        return 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("\nProcess interrupted by user.", file=sys.stderr)
        sys.exit(130)
    except Exception as e:
        logging.exception("Error running antigenfinder")
        sys.exit(1)
