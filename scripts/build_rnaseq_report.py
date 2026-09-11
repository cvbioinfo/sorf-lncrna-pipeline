#!/usr/bin/env python3

import argparse
import csv
import sys


def main():
    parser = argparse.ArgumentParser(
        description="Adiciona contexto genomico ao relatorio final de RNA-seq."
    )
    parser.add_argument("rnaseq_report")
    parser.add_argument("genomic_context")
    parser.add_argument("output")
    args = parser.parse_args()

    # Primeira passada: IDs que realmente chegaram ao RNA-seq.
    wanted = set()

    with open(args.rnaseq_report) as f:
        reader = csv.DictReader(f, delimiter="\t")

        if not reader.fieldnames or "sorf_id" not in reader.fieldnames:
            sys.exit("Erro: relatorio RNA-seq nao possui coluna 'sorf_id'.")

        rnaseq_fields = reader.fieldnames

        for row in reader:
            wanted.add(row["sorf_id"])

    print(f"sORFs no relatorio RNA-seq: {len(wanted):,}")

    # Percorre o contexto genome-wide e guarda somente os candidatos
    # presentes no relatorio RNA-seq.
    selected_context = {}

    with open(args.genomic_context) as f:
        reader = csv.DictReader(f, delimiter="\t")

        if not reader.fieldnames or "sorf_id" not in reader.fieldnames:
            sys.exit("Erro: arquivo de contexto nao possui coluna 'sorf_id'.")

        context_fields = [
            field for field in reader.fieldnames
            if field != "sorf_id"
        ]

        for row in reader:
            sorf_id = row["sorf_id"]

            if sorf_id not in wanted:
                continue

            if sorf_id in selected_context:
                sys.exit(
                    f"Erro: sorf_id duplicado no contexto genomico: {sorf_id}"
                )

            selected_context[sorf_id] = {
                field: row[field]
                for field in context_fields
            }

    missing = wanted - selected_context.keys()

    if missing:
        example = next(iter(missing))
        sys.exit(
            f"Erro: {len(missing):,} sORFs do RNA-seq nao possuem contexto. "
            f"Exemplo: {example}"
        )

    print(f"sORFs com contexto encontrado: {len(selected_context):,}")

    # Segunda passada pelo relatorio RNA-seq:
    # escreve expressao + contexto, preservando a ordem original.
    with open(args.rnaseq_report) as fin, open(args.output, "w") as fout:
        reader = csv.DictReader(fin, delimiter="\t")

        output_fields = rnaseq_fields + context_fields

        writer = csv.DictWriter(
            fout,
            fieldnames=output_fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()

        n_written = 0

        for row in reader:
            sorf_id = row["sorf_id"]
            row.update(selected_context[sorf_id])
            writer.writerow(row)
            n_written += 1

    print(f"sORFs escritas: {n_written:,}")
    print(f"Saida: {args.output}")


if __name__ == "__main__":
    main()
