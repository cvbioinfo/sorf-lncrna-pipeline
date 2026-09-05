#!/usr/bin/env python3
"""
Cruza as sORFs validadas nos grupos biotico e abiotico, preservando
os TPMs individuais de cada biblioteca.

Mantem a classificacao original:
    both / biotic_only / abiotic_only

Adiciona classificacao por padrao de tratamento:

    strict:
        3/3 bibliotecas tratadas + 0/3 controles

    relaxed:
        >=2/3 bibliotecas tratadas + 0/3 controles

Quando o sORF satisfaz o criterio nos dois estresses:
    both_treated_strict
    both_treated_relaxed

Os TPMs individuais das 12 bibliotecas sao preservados.
"""

import sys
from statistics import mean


def load_validated(path):
    """
    Carrega o TSV de TPM filtrado.

    Retorna:
        {
            sorf_id: {
                "length": int,
                "n_libs": int,
                "mean_tpm": float,
                "tpm": {sample: value}
            }
        }
    """
    data = {}

    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")

        tpm_cols = {
            h[4:]: i
            for i, h in enumerate(header)
            if h.startswith("TPM_")
        }

        n_libs_idx = header.index("n_libraries_expressed")
        length_idx = header.index("length_nt")

        for line in f:
            fields = line.rstrip("\n").split("\t")

            sorf_id = fields[0]

            tpm_values = {
                sample: float(fields[idx])
                for sample, idx in tpm_cols.items()
            }

            data[sorf_id] = {
                "length": int(fields[length_idx]),
                "n_libs": int(fields[n_libs_idx]),
                "mean_tpm": mean(tpm_values.values()),
                "tpm": tpm_values,
            }

    return data


def count_expressed(tpm_dict, samples, threshold):
    """Conta quantas bibliotecas atingem o threshold."""
    return sum(
        1
        for sample in samples
        if sample in tpm_dict and tpm_dict[sample] >= threshold
    )


def classify_treatment_pattern(
    biotic_control_n,
    biotic_treated_n,
    abiotic_control_n,
    abiotic_treated_n,
    relaxed_min_treated,
    strict_min_treated,
    max_control,
):
    """
    Classifica o padrao de expressao associado ao tratamento.

    Strict:
        >= strict_min_treated bibliotecas tratadas
        <= max_control bibliotecas controle

    Relaxed:
        >= relaxed_min_treated bibliotecas tratadas
        <= max_control bibliotecas controle

    A categoria strict tem prioridade sobre relaxed.
    """

    biotic_strict = (
        biotic_control_n != "NA"
        and biotic_treated_n != "NA"
        and biotic_control_n <= max_control
        and biotic_treated_n >= strict_min_treated
    )

    abiotic_strict = (
        abiotic_control_n != "NA"
        and abiotic_treated_n != "NA"
        and abiotic_control_n <= max_control
        and abiotic_treated_n >= strict_min_treated
    )

    biotic_relaxed = (
        biotic_control_n != "NA"
        and biotic_treated_n != "NA"
        and biotic_control_n <= max_control
        and biotic_treated_n >= relaxed_min_treated
    )

    abiotic_relaxed = (
        abiotic_control_n != "NA"
        and abiotic_treated_n != "NA"
        and abiotic_control_n <= max_control
        and abiotic_treated_n >= relaxed_min_treated
    )

    # Strict primeiro: evita que um candidato strict
    # tambem seja classificado como relaxed.
    if biotic_strict and abiotic_strict:
        return "both_treated_strict"

    if biotic_strict:
        return "biotic_treated_strict"

    if abiotic_strict:
        return "abiotic_treated_strict"

    if biotic_relaxed and abiotic_relaxed:
        return "both_treated_relaxed"

    if biotic_relaxed:
        return "biotic_treated_relaxed"

    if abiotic_relaxed:
        return "abiotic_treated_relaxed"

    return "other"


def main():
    if len(sys.argv) != 12:
        sys.exit(
            "Uso:\n"
            "  python3 intersect_biotic_abiotic.py "
            "biotic.tsv abiotic.tsv output.tsv "
            "biotic_control_ids biotic_treated_ids "
            "abiotic_control_ids abiotic_treated_ids "
            "tpm_threshold relaxed_min_treated "
            "strict_min_treated max_control"
        )

    biotic_path = sys.argv[1]
    abiotic_path = sys.argv[2]
    output_path = sys.argv[3]

    biotic_control = sys.argv[4].split(",")
    biotic_treated = sys.argv[5].split(",")
    abiotic_control = sys.argv[6].split(",")
    abiotic_treated = sys.argv[7].split(",")

    tpm_threshold = float(sys.argv[8])
    relaxed_min_treated = int(sys.argv[9])
    strict_min_treated = int(sys.argv[10])
    max_control = int(sys.argv[11])

    print("Carregando dados biotico...")
    biotic = load_validated(biotic_path)
    print(f"  {len(biotic):,} sORFs")

    print("Carregando dados abiotico...")
    abiotic = load_validated(abiotic_path)
    print(f"  {len(abiotic):,} sORFs")

    print("\nBibliotecas:")
    print(f"  Biotico controle: {biotic_control}")
    print(f"  Biotico tratado:  {biotic_treated}")
    print(f"  Abiotico controle: {abiotic_control}")
    print(f"  Abiotico tratado:  {abiotic_treated}")

    all_ids = set(biotic.keys()) | set(abiotic.keys())
    print(f"\nTotal de sORFs unicas (uniao): {len(all_ids):,}")

    category_counts = {
        "both": 0,
        "biotic_only": 0,
        "abiotic_only": 0,
    }

    treatment_counts = {
        "both_treated_strict": 0,
        "biotic_treated_strict": 0,
        "abiotic_treated_strict": 0,
        "both_treated_relaxed": 0,
        "biotic_treated_relaxed": 0,
        "abiotic_treated_relaxed": 0,
        "other": 0,
    }

    all_samples = (
        biotic_control
        + biotic_treated
        + abiotic_control
        + abiotic_treated
    )

    with open(output_path, "w") as fout:

        header = [
            "sorf_id",
            "length_nt",

            # Classificacao original
            "category",

            # Nova classificacao biologica
            "treatment_pattern",

            # Metricas gerais
            "n_libraries_biotic",
            "mean_tpm_biotic",
            "n_libraries_abiotic",
            "mean_tpm_abiotic",

            # Contagem por grupo experimental
            "biotic_control_n",
            "biotic_treated_n",
            "abiotic_control_n",
            "abiotic_treated_n",
        ]

        # TPM individual de todas as bibliotecas
        header.extend(
            f"TPM_{sample}"
            for sample in all_samples
        )

        fout.write("\t".join(header) + "\n")

        for sorf_id in sorted(all_ids):

            in_biotic = sorf_id in biotic
            in_abiotic = sorf_id in abiotic

            # --------------------------------------------------
            # Classificacao original
            # --------------------------------------------------

            if in_biotic and in_abiotic:
                category = "both"

            elif in_biotic:
                category = "biotic_only"

            else:
                category = "abiotic_only"

            category_counts[category] += 1

            # --------------------------------------------------
            # Dados bioticos
            # --------------------------------------------------

            if in_biotic:
                bdata = biotic[sorf_id]

                biotic_control_n = count_expressed(
                    bdata["tpm"],
                    biotic_control,
                    tpm_threshold,
                )

                biotic_treated_n = count_expressed(
                    bdata["tpm"],
                    biotic_treated,
                    tpm_threshold,
                )

            else:
                bdata = None
                biotic_control_n = "NA"
                biotic_treated_n = "NA"

            # --------------------------------------------------
            # Dados abioticos
            # --------------------------------------------------

            if in_abiotic:
                adata = abiotic[sorf_id]

                abiotic_control_n = count_expressed(
                    adata["tpm"],
                    abiotic_control,
                    tpm_threshold,
                )

                abiotic_treated_n = count_expressed(
                    adata["tpm"],
                    abiotic_treated,
                    tpm_threshold,
                )

            else:
                adata = None
                abiotic_control_n = "NA"
                abiotic_treated_n = "NA"

            # --------------------------------------------------
            # Classificacao por tratamento
            # --------------------------------------------------

            treatment_pattern = classify_treatment_pattern(
                biotic_control_n,
                biotic_treated_n,
                abiotic_control_n,
                abiotic_treated_n,
                relaxed_min_treated,
                strict_min_treated,
                max_control,
            )

            treatment_counts[treatment_pattern] += 1

            # --------------------------------------------------
            # Metadados
            # --------------------------------------------------

            length = (
                bdata["length"]
                if bdata is not None
                else adata["length"]
            )

            n_libs_b = (
                bdata["n_libs"]
                if bdata is not None
                else "NA"
            )

            mean_tpm_b = (
                f"{bdata['mean_tpm']:.4f}"
                if bdata is not None
                else "NA"
            )

            n_libs_a = (
                adata["n_libs"]
                if adata is not None
                else "NA"
            )

            mean_tpm_a = (
                f"{adata['mean_tpm']:.4f}"
                if adata is not None
                else "NA"
            )

            row = [
                sorf_id,
                str(length),
                category,
                treatment_pattern,

                str(n_libs_b),
                mean_tpm_b,

                str(n_libs_a),
                mean_tpm_a,

                str(biotic_control_n),
                str(biotic_treated_n),
                str(abiotic_control_n),
                str(abiotic_treated_n),
            ]

            # --------------------------------------------------
            # TPMs individuais
            # --------------------------------------------------

            for sample in biotic_control + biotic_treated:
                if bdata is not None:
                    value = bdata["tpm"].get(sample, "NA")

                    row.append(
                        f"{value:.4f}"
                        if isinstance(value, float)
                        else str(value)
                    )
                else:
                    row.append("NA")

            for sample in abiotic_control + abiotic_treated:
                if adata is not None:
                    value = adata["tpm"].get(sample, "NA")

                    row.append(
                        f"{value:.4f}"
                        if isinstance(value, float)
                        else str(value)
                    )
                else:
                    row.append("NA")

            fout.write("\t".join(row) + "\n")

    # ----------------------------------------------------------
    # Resumo
    # ----------------------------------------------------------

    print("\nClassificacao original:")
    print(f"  Ambos os grupos (both):       {category_counts['both']:,}")
    print(f"  So biotico (biotic_only):     {category_counts['biotic_only']:,}")
    print(f"  So abiotico (abiotic_only):   {category_counts['abiotic_only']:,}")

    print("\nPadrao de tratamento:")
    print(
        "  Ambos - strict:               "
        f"{treatment_counts['both_treated_strict']:,}"
    )
    print(
        "  Biotico - strict:             "
        f"{treatment_counts['biotic_treated_strict']:,}"
    )
    print(
        "  Abiotico - strict:            "
        f"{treatment_counts['abiotic_treated_strict']:,}"
    )
    print(
        "  Ambos - relaxed:              "
        f"{treatment_counts['both_treated_relaxed']:,}"
    )
    print(
        "  Biotico - relaxed:            "
        f"{treatment_counts['biotic_treated_relaxed']:,}"
    )
    print(
        "  Abiotico - relaxed:           "
        f"{treatment_counts['abiotic_treated_relaxed']:,}"
    )
    print(
        "  Outros:                        "
        f"{treatment_counts['other']:,}"
    )

    print(f"\nSaida: {output_path}")


if __name__ == "__main__":
    main()
