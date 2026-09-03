#!/usr/bin/env python3
"""
Converte o BED de sORFs (formato gerado por convert_mipepid_coords.py +
filter_sorfs_by_length.py, 11 colunas) para SAF (Simplified Annotation
Format), exigido pelo featureCounts.

Formato de entrada (BED, 0-based, half-open):
    chrom, start, end, sorf_id, probability, strand, classification,
    length_nt, fragment_id, start_at, end_at

Formato de saida (SAF, 1-based, inclusive):
    GeneID  Chr  Start  End  Strand

Uso:
    python3 bed_to_saf.py mipepid_filtered.bed mipepid_filtered.saf
"""
import sys


def main():
    if len(sys.argv) != 3:
        sys.exit("Uso: python3 bed_to_saf.py input.bed output.saf")

    bed_path, saf_path = sys.argv[1], sys.argv[2]

    n = 0
    with open(bed_path) as fin, open(saf_path, "w") as fout:
        fout.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for line in fin:
            fields = line.rstrip("\n").split("\t")
            chrom, start, end, sorf_id, strand = fields[0], fields[1], fields[2], fields[3], fields[5]
            # BED start e 0-based -> SAF start e 1-based
            saf_start = int(start) + 1
            fout.write(f"{sorf_id}\t{chrom}\t{saf_start}\t{end}\t{strand}\n")
            n += 1

    print(f"Convertidas {n} sORFs para SAF")
    print(f"Saida: {saf_path}")


if __name__ == "__main__":
    main()
