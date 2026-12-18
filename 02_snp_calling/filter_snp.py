#!/usr/bin/env python3
import argparse
import gzip

## Chuanshuai Xie 2025-09-28
## Genotype filtering for polyploid non-recombining species

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Filter VCF by missing rate and homozygous-alt frequency",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example:
  python filter_snp.py -i input.vcf.gz -o filtered.vcf -missing 0.2 -maf 0.05
        """
    )
    parser.add_argument('-i', '--input', required=True, help='Input VCF file (plain text or gzip-compressed)')
    parser.add_argument('-o', '--output', required=True, help='Output VCF file')
    parser.add_argument('-missing', type=float, required=True, help='Maximum missing rate')
    parser.add_argument('-maf', type=float, required=True, help='Minimum homozygous-alt frequency')
    return parser.parse_args()


def open_maybe_gzip(filename, mode='rt'):
    """
    Open plain text or gzip-compressed file automatically based on file magic number.
    Works even if the file does not end with .gz
    """
    with open(filename, 'rb') as f:
        magic = f.read(2)
    if magic == b'\x1f\x8b':
        return gzip.open(filename, mode)
    else:
        return open(filename, mode)


def filter_vcf(input_vcf, output_vcf, max_missing_rate, min_hom_alt_freq):
    with open_maybe_gzip(input_vcf, 'rt') as infile, open(output_vcf, 'w') as outfile:
        for line in infile:
            if not line.strip():
                continue

            if line.startswith('#'):
                outfile.write(line)
                continue

            fields = line.rstrip('\n').split('\t')

            # skip malformed lines
            if len(fields) < 10:
                # 至少要有 9 个固定列 + 1 个样本列才有意义
                continue

            format_field = fields[8]
            sample_fields = fields[9:]

            format_keys = format_field.split(':')
            try:
                gt_index = format_keys.index('GT')
            except ValueError:
                continue

            total_samples = len(sample_fields)
            missing_count = 0
            hom_alt_count = 0
            new_sample_fields = []

            for sample in sample_fields:
                sample_data = sample.split(':')

                # 防止某些样本列格式不完整
                if gt_index >= len(sample_data):
                    missing_count += 1
                    new_sample_fields.append('./.')
                    continue

                gt = sample_data[gt_index]

                if gt == '1/1':
                    new_sample_fields.append(sample)
                    hom_alt_count += 1
                elif gt == '0/0':
                    new_sample_fields.append(sample)
                else:
                    sample_data[gt_index] = './.'
                    new_sample_fields.append(':'.join(sample_data))
                    missing_count += 1

            missing_rate = missing_count / total_samples if total_samples > 0 else 1.0
            non_missing_samples = total_samples - missing_count
            hom_alt_freq = hom_alt_count / non_missing_samples if non_missing_samples > 0 else 0.0

            if missing_rate < max_missing_rate and hom_alt_freq > min_hom_alt_freq:
                fields[9:] = new_sample_fields
                outfile.write('\t'.join(fields) + '\n')


if __name__ == "__main__":
    args = parse_arguments()
    filter_vcf(args.input, args.output, args.missing, args.maf)

