#!/usr/bin/env python3
"""
Cruza as sORFs validadas nos grupos biotico e abiotico (por sorf_id),
classificando cada uma em: both / biotic_only / abiotic_only.

Como os dois arquivos de entrada tem no maximo ~200 mil linhas (nao
milhoes), carregar em memoria e seguro aqui -- diferente da etapa de TPM
que processava os 7,27 milhoes de candidatos brutos.

Uso:
    python3 intersect_biotic_abiotic.py \
        biotic_sorfs_validated.tsv \
        abiotic_sorfs_validated.tsv \
        sorfs_final_report.tsv
"""
import sys
from statistics import mean


def load_validated(path):
    """Retorna {sorf_id: {'length': int, 'n_libs': int, 'mean_tpm': float}}"""
    data = {}
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        tpm_cols = [i for i, h in enumerate(header) if h.startswith("TPM_")]
        n_libs_idx = header.index("n_libraries_expressed")
        length_idx = header.index("length_nt")

        for line in f:
            fields = line.rstrip("\n").split("\t")
            sorf_id = fields[0]
            tpm_values = [float(fields[i]) for i in tpm_cols]
            data[sorf_id] = {
                "length": int(fields[length_idx]),
                "n_libs": int(fields[n_libs_idx]),
                "mean_tpm": mean(tpm_values),
            }
    return data


def main():
    if len(sys.argv) != 4:
        sys.exit("Uso: python3 intersect_biotic_abiotic.py biotic.tsv abiotic.tsv output.tsv")

    biotic_path, abiotic_path, output_path = sys.argv[1], sys.argv[2], sys.argv[3]

    print("Carregando dados biotico...")
    biotic = load_validated(biotic_path)
    print(f"  {len(biotic)} sORFs")

    print("Carregando dados abiotico...")
    abiotic = load_validated(abiotic_path)
    print(f"  {len(abiotic)} sORFs")

    all_ids = set(biotic.keys()) | set(abiotic.keys())
    print(f"Total de sORFs unicas (uniao): {len(all_ids)}")

    n_both = n_biotic_only = n_abiotic_only = 0

    with open(output_path, "w") as fout:
        fout.write("sorf_id\tlength_nt\tcategory\t"
                    "n_libraries_biotic\tmean_tpm_biotic\t"
                    "n_libraries_abiotic\tmean_tpm_abiotic\n")

        for sorf_id in sorted(all_ids):
            in_biotic = sorf_id in biotic
            in_abiotic = sorf_id in abiotic

            if in_biotic and in_abiotic:
                category = "both"
                n_both += 1
            elif in_biotic:
                category = "biotic_only"
                n_biotic_only += 1
            else:
                category = "abiotic_only"
                n_abiotic_only += 1

            length = biotic[sorf_id]["length"] if in_biotic else abiotic[sorf_id]["length"]
            n_libs_b = biotic[sorf_id]["n_libs"] if in_biotic else "NA"
            tpm_b = f"{biotic[sorf_id]['mean_tpm']:.4f}" if in_biotic else "NA"
            n_libs_a = abiotic[sorf_id]["n_libs"] if in_abiotic else "NA"
            tpm_a = f"{abiotic[sorf_id]['mean_tpm']:.4f}" if in_abiotic else "NA"

            fout.write(f"{sorf_id}\t{length}\t{category}\t"
                       f"{n_libs_b}\t{tpm_b}\t{n_libs_a}\t{tpm_a}\n")

    print(f"\nAmbos os grupos (both): {n_both}")
    print(f"So biotico (biotic_only): {n_biotic_only}")
    print(f"So abiotico (abiotic_only): {n_abiotic_only}")
    print(f"\nSaida: {output_path}")


if __name__ == "__main__":
    main()
