#!/usr/bin/env python3
"""
Filtra sORFs (ja em coordenadas genomicas, apos convert_mipepid_coords.py)
por comprimento em aminoacidos, convertendo para nt internamente
(comprimento_nt = (aa + 1) * 3, o "+1" contabiliza o stop codon que o
MiPepid inclui na sequencia).

Formato de entrada esperado (BED gerado por convert_mipepid_coords.py):
    chrom, start, end, sorf_id, probability, strand, classification,
    length_nt, fragment_id, start_at, end_at

Uso:
    python3 filter_sorfs_by_length.py \
        mipepid_genomic.bed \
        mipepid_filtered.bed \
        --min-aa 3 --max-aa 100 \
        --classification coding
"""
import argparse


def main():
    parser = argparse.ArgumentParser(description="Filtra sORFs por comprimento (aa)")
    parser.add_argument("input_bed")
    parser.add_argument("output_bed")
    parser.add_argument("--min-aa", type=int, default=3, help="comprimento minimo em aminoacidos (default: 3)")
    parser.add_argument("--max-aa", type=int, default=100, help="comprimento maximo em aminoacidos (default: 100)")
    parser.add_argument(
        "--classification",
        choices=["coding", "noncoding", "all"],
        default="coding",
        help="mantem so essa classe predita pelo MiPepid (default: coding). "
             "Use 'all' para nao filtrar por classificacao."
    )
    args = parser.parse_args()

    min_nt = (args.min_aa + 1) * 3
    max_nt = (args.max_aa + 1) * 3
    print(f"Filtro de comprimento: {args.min_aa}-{args.max_aa} aa "
          f"=> {min_nt}-{max_nt} nt (incluindo stop codon)")
    print(f"Filtro de classificacao: {args.classification}")

    n_total = 0
    n_kept = 0
    n_dropped_length = 0
    n_dropped_class = 0

    with open(args.input_bed) as fin, open(args.output_bed, "w") as fout:
        for line in fin:
            n_total += 1
            fields = line.rstrip("\n").split("\t")
            length_nt = int(fields[7])
            classification = fields[6]

            if not (min_nt <= length_nt <= max_nt):
                n_dropped_length += 1
                continue

            if args.classification != "all" and classification != args.classification:
                n_dropped_class += 1
                continue

            fout.write(line)
            n_kept += 1

    print(f"\nTotal de sORFs no input: {n_total}")
    print(f"Descartadas por comprimento: {n_dropped_length}")
    print(f"Descartadas por classificacao: {n_dropped_class}")
    print(f"Mantidas: {n_kept}")
    print(f"Saida: {args.output_bed}")


if __name__ == "__main__":
    main()
