#!/usr/bin/env python3

import argparse
import csv
import sys


def yes_no(value):
    return "yes" if value else "no"


def main():
    parser = argparse.ArgumentParser(
        description="Integra RNA-seq, testabilidade e evidencia MS dos sORFs"
    )

    parser.add_argument("upstream_report")
    parser.add_argument("ms_evidence")
    parser.add_argument("genomic_context")
    parser.add_argument("output")

    args = parser.parse_args()

    # ------------------------------------------------------------
    # Carrega contexto genomico
    # ------------------------------------------------------------

    context_records = {}

    with open(args.genomic_context, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if "sorf_id" not in reader.fieldnames:
            sys.exit(
                "Erro: coluna sorf_id ausente na anotacao de contexto genomico"
            )

        context_fields = [
            field
            for field in reader.fieldnames
            if field != "sorf_id"
        ]

        for row in reader:
            sorf_id = row["sorf_id"]

            if sorf_id in context_records:
                sys.exit(
                    f"Erro: sorf_id duplicado no contexto genomico: {sorf_id}"
                )

            context_records[sorf_id] = row
    # ------------------------------------------------------------
    # Carrega evidencia MS
    # ------------------------------------------------------------

    ms_records = {}

    with open(args.ms_evidence, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if "sorf_id" not in reader.fieldnames:
            sys.exit("Erro: coluna sorf_id ausente no relatorio MS")

        ms_fields = [
            field
            for field in reader.fieldnames
            if field != "sorf_id"
        ]

        for row in reader:
            sorf_id = row["sorf_id"]

            if sorf_id in ms_records:
                sys.exit(
                    f"Erro: sorf_id duplicado no relatorio MS: {sorf_id}"
                )

            ms_records[sorf_id] = row

    # ------------------------------------------------------------
    # Le relatorio upstream
    # ------------------------------------------------------------

    with open(args.upstream_report, newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")

        if "sorf_id" not in reader.fieldnames:
            sys.exit(
                "Erro: coluna sorf_id ausente em "
                f"{args.upstream_report}"
            )

        upstream_fields = reader.fieldnames

        derived_fields = [
            "ms_evidence_present_q05",
            "ms_unique_support_q01",
            "ms_unique_support_q05",
        ]

        output_fields = (
            upstream_fields
            + context_fields
            + derived_fields
            + ms_fields
        )

        n_rows = 0
        seen = set()

        class_counts = {}
        n_evidence = 0
        n_unique_q01 = 0
        n_unique_q05 = 0
        n_not_testable = 0

        with open(args.output, "w", newline="") as fout:
            writer = csv.DictWriter(
                fout,
                delimiter="\t",
                fieldnames=output_fields,
                extrasaction="ignore",
            )

            writer.writeheader()

            for row in reader:
                sorf_id = row["sorf_id"]
                if sorf_id not in context_records:
                    sys.exit(
                        f"Erro: sORF sem contexto genomico: {sorf_id}"
                    )
                if sorf_id in seen:
                    sys.exit(
                        f"Erro: sorf_id duplicado no relatorio upstream: "
                        f"{sorf_id}"
                    )

                seen.add(sorf_id)

                if sorf_id not in ms_records:
                    sys.exit(
                        f"Erro: sORF sem registro de evidencia MS: "
                        f"{sorf_id}"
                    )

                ms = ms_records[sorf_id]
                evidence_class = ms["ms_evidence_class"]

                evidence_present = evidence_class not in {
                    "no_ms_evidence",
                    "not_testable",
                }

                unique_q01 = (
                    evidence_class == "rigorous_unique"
                )

                unique_q05 = evidence_class in {
                    "rigorous_unique",
                    "exploratory_unique",
                }

                if evidence_present:
                    n_evidence += 1

                if unique_q01:
                    n_unique_q01 += 1

                if unique_q05:
                    n_unique_q05 += 1

                if evidence_class == "not_testable":
                    n_not_testable += 1

                class_counts[evidence_class] = (
                    class_counts.get(evidence_class, 0) + 1
                )

                combined = dict(row)
                context = context_records[sorf_id]

                for field in context_fields:
                    combined[field] = context[field]
                combined["ms_evidence_present_q05"] = yes_no(
                    evidence_present
                )

                combined["ms_unique_support_q01"] = yes_no(
                    unique_q01
                )

                combined["ms_unique_support_q05"] = yes_no(
                    unique_q05
                )

                for field in ms_fields:
                    combined[field] = ms[field]

                writer.writerow(combined)
                n_rows += 1

    # ------------------------------------------------------------
    # Consistencia entre os dois relatorios
    # ------------------------------------------------------------

    extra_ms = set(ms_records) - seen

    if extra_ms:
        sys.exit(
            f"Erro: {len(extra_ms)} sORFs existem no relatorio MS "
            "mas nao no relatorio upstream"
        )

    print(f"sORFs no relatorio final: {n_rows}")

    print("\nClasses de evidencia MS:")
    for key in [
        "rigorous_unique",
        "rigorous_shared_sorf",
        "exploratory_unique",
        "exploratory_shared_sorf",
        "shared_with_canonical",
        "no_ms_evidence",
        "not_testable",
    ]:
        print(f"  {key}: {class_counts.get(key, 0)}")

    print("\nResumo:")
    print(f"  qualquer evidencia MS q<=0.05: {n_evidence}")
    print(f"  suporte unico rigoroso q<=0.01: {n_unique_q01}")
    print(f"  suporte unico ate q<=0.05: {n_unique_q05}")
    print(f"  nao testaveis por MS: {n_not_testable}")

    print(f"\nSaida: {args.output}")


if __name__ == "__main__":
    main()
