#!/usr/bin/env python3
"""
Versao otimizada em memoria de compute_tpm_and_filter.py.

Em vez de carregar as 7+ milhoes de sORFs inteiras em memoria (3 dicionarios
gigantes), faz DUAS PASSADAS pelo arquivo:
  Passada 1: le o arquivo uma vez so para calcular o fator de escala de TPM
             por biblioteca (soma de todos os RPK) -- guarda so 1 numero
             por biblioteca, nao por sORF.
  Passada 2: le o arquivo de novo, calcula o TPM de cada sORF na hora,
             decide se passa o filtro, escreve no output e DESCARTA --
             nunca guarda mais de 1 linha por vez em memoria.

Uso identico a versao anterior:
    python3 compute_tpm_and_filter_streaming.py \
        biotic_counts.txt \
        biotic_tpm_filtered.tsv \
        --tpm-threshold 1.0 \
        --min-libraries 3
"""
import argparse


def get_sample_names(header_line):
    header = header_line.rstrip("\n").split("\t")
    sample_paths = header[6:]

    sample_names = []
    suffix = "_Aligned.sortedByCoord.out.bam"

    for path in sample_paths:
        name = path.rsplit("/", 1)[-1]

        if name.endswith(suffix):
            name = name[:-len(suffix)]
        elif name.endswith(".bam"):
            name = name[:-4]

        sample_names.append(name)

    return sample_names


def pass1_compute_scaling_factors(counts_path, n_samples):
    """Retorna lista de fatores de escala (soma de RPK / 1e6), um por biblioteca."""
    rpk_sums = [0.0] * n_samples

    with open(counts_path) as f:
        next(f)  # linha de comentario do featureCounts
        next(f)  # header
        for line in f:
            fields = line.rstrip("\n").split("\t")
            length = int(fields[5])
            counts = fields[6:]
            length_kb = length / 1000.0
            for i in range(n_samples):
                rpk_sums[i] += float(counts[i]) / length_kb

    return [s / 1e6 for s in rpk_sums]


def pass2_compute_tpm_and_filter(counts_path, output_path, scaling_factors,
                                   sample_names, tpm_threshold, min_libraries):
    n_samples = len(sample_names)
    n_total = 0
    n_validated = 0

    with open(counts_path) as fin, open(output_path, "w") as fout:
        next(fin)  # comentario
        next(fin)  # header

        header = ["sorf_id", "length_nt"] + [f"TPM_{s}" for s in sample_names] + \
                 ["n_libraries_expressed", "libraries_expressed"]
        fout.write("\t".join(header) + "\n")

        for line in fin:
            n_total += 1
            fields = line.rstrip("\n").split("\t")
            geneid = fields[0]
            length = int(fields[5])
            counts = fields[6:]
            length_kb = length / 1000.0

            tpm_values = []
            for i in range(n_samples):
                rpk = float(counts[i]) / length_kb
                tpm = rpk / scaling_factors[i] if scaling_factors[i] > 0 else 0.0
                tpm_values.append(tpm)

            expressed_flags = [v >= tpm_threshold for v in tpm_values]
            n_expressed = sum(expressed_flags)

            if n_expressed >= min_libraries:
                libs_expressed = ",".join(
                    sample_names[i] for i, flag in enumerate(expressed_flags) if flag
                )
                row = [geneid, str(length)] + [f"{v:.4f}" for v in tpm_values] + \
                      [str(n_expressed), libs_expressed]
                fout.write("\t".join(row) + "\n")
                n_validated += 1

            if n_total % 1_000_000 == 0:
                print(f"  processadas {n_total:,} sORFs...")

    return n_total, n_validated


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("counts_file")
    parser.add_argument("output_file")
    parser.add_argument("--tpm-threshold", type=float, default=1.0)
    parser.add_argument("--min-libraries", type=int, default=3)
    args = parser.parse_args()

    with open(args.counts_file) as f:
        next(f)  # comentario
        header_line = f.readline()
    sample_names = get_sample_names(header_line)
    n_samples = len(sample_names)
    print(f"Bibliotecas detectadas ({n_samples}): {sample_names}")

    print("Passada 1/2: calculando fatores de escala de TPM...")
    scaling_factors = pass1_compute_scaling_factors(args.counts_file, n_samples)
    print(f"Fatores de escala: {[f'{s:.4f}' for s in scaling_factors]}")

    print("Passada 2/2: calculando TPM por sORF e aplicando filtro...")
    n_total, n_validated = pass2_compute_tpm_and_filter(
        args.counts_file, args.output_file, scaling_factors,
        sample_names, args.tpm_threshold, args.min_libraries
    )

    print(f"\nTotal de sORFs processadas: {n_total:,}")
    print(f"sORFs validadas (TPM >= {args.tpm_threshold} em >= {args.min_libraries} bibliotecas): {n_validated:,}")
    print(f"Saida: {args.output_file}")


if __name__ == "__main__":
    main()
