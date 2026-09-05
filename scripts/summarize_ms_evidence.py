#!/usr/bin/env python3

import argparse
import csv
import os
from collections import defaultdict


def normalize_sorf_id(protein_id):
    if protein_id.startswith("sORF_"):
        return protein_id[len("sORF_"):]
    return protein_id


def fraction_from_filename(filename):
    base = os.path.basename(filename)

    if base.endswith(".pep.xml"):
        base = base[:-len(".pep.xml")]

    return base


def parse_proteins(value):
    return [p.strip() for p in value.split(",") if p.strip()]


def classify_mapping(proteins):
    sorfs = [p for p in proteins if p.startswith("sORF_")]
    canonicals = [p for p in proteins if p.startswith("CANONICAL_")]

    if not sorfs:
        return None, []

    if canonicals:
        evidence_class = "shared_with_canonical"
    elif len(sorfs) == 1:
        evidence_class = "unique_sorf"
    else:
        evidence_class = "shared_sorfs"

    return evidence_class, [normalize_sorf_id(p) for p in sorfs]


def load_testability(path):
    records = {}

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            records[row["sorf_id"]] = row

    return records


def new_evidence():
    return {
        "unique_q01_peptides": set(),
        "unique_q05_peptides": set(),
        "shared_sorf_q01_peptides": set(),
        "shared_sorf_q05_peptides": set(),
        "canonical_q01_peptides": set(),
        "canonical_q05_peptides": set(),

        "unique_q01_psms": set(),
        "unique_q05_psms": set(),

        "unique_q01_fractions": set(),
        "unique_q05_fractions": set(),
        "shared_q01_fractions": set(),
        "shared_q05_fractions": set(),

        "best_unique_peptide_q": None,
        "best_shared_sorf_peptide_q": None,
        "best_canonical_peptide_q": None,
        "best_unique_psm_q": None,
    }


def update_best(record, key, value):
    current = record[key]

    if current is None or value < current:
        record[key] = value


def process_peptides(path, evidence):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            qvalue = float(row["q-value"])
            peptide = row["peptide"]
            proteins = parse_proteins(row["proteinIds"])

            mapping_class, sorfs = classify_mapping(proteins)

            if mapping_class is None:
                continue

            fraction = fraction_from_filename(row["filename"])

            for sorf_id in sorfs:
                rec = evidence[sorf_id]

                if mapping_class == "unique_sorf":
                    update_best(
                        rec,
                        "best_unique_peptide_q",
                        qvalue,
                    )

                    if qvalue <= 0.01:
                        rec["unique_q01_peptides"].add(peptide)
                        rec["unique_q01_fractions"].add(fraction)

                    if qvalue <= 0.05:
                        rec["unique_q05_peptides"].add(peptide)
                        rec["unique_q05_fractions"].add(fraction)

                elif mapping_class == "shared_sorfs":
                    update_best(
                        rec,
                        "best_shared_sorf_peptide_q",
                        qvalue,
                    )

                    if qvalue <= 0.01:
                        rec["shared_sorf_q01_peptides"].add(peptide)
                        rec["shared_q01_fractions"].add(fraction)

                    if qvalue <= 0.05:
                        rec["shared_sorf_q05_peptides"].add(peptide)
                        rec["shared_q05_fractions"].add(fraction)

                elif mapping_class == "shared_with_canonical":
                    update_best(
                        rec,
                        "best_canonical_peptide_q",
                        qvalue,
                    )

                    if qvalue <= 0.01:
                        rec["canonical_q01_peptides"].add(peptide)

                    if qvalue <= 0.05:
                        rec["canonical_q05_peptides"].add(peptide)


def process_psms(path, evidence):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            qvalue = float(row["q-value"])
            psm_id = row["PSMId"]
            proteins = parse_proteins(row["proteinIds"])

            mapping_class, sorfs = classify_mapping(proteins)

            if mapping_class != "unique_sorf":
                continue


            for sorf_id in sorfs:
                rec = evidence[sorf_id]

                update_best(
                    rec,
                    "best_unique_psm_q",
                    qvalue,
                )

                if qvalue <= 0.01:
                    rec["unique_q01_psms"].add(psm_id)

                if qvalue <= 0.05:
                    rec["unique_q05_psms"].add(psm_id)


def classify_final(testable, rec):
    if rec["unique_q01_peptides"]:
        return "rigorous_unique"

    if rec["shared_sorf_q01_peptides"]:
        return "rigorous_shared_sorf"

    if rec["unique_q05_peptides"]:
        return "exploratory_unique"

    if rec["shared_sorf_q05_peptides"]:
        return "exploratory_shared_sorf"

    if rec["canonical_q05_peptides"]:
        return "shared_with_canonical"

    if testable == "no":
        return "not_testable"

    return "no_ms_evidence"


def fmt_float(value):
    if value is None:
        return "NA"

    return f"{value:.8g}"


def fmt_set(values):
    if not values:
        return "NA"

    return ",".join(sorted(values))


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("testability")
    parser.add_argument("peptides")
    parser.add_argument("psms")
    parser.add_argument("output")

    args = parser.parse_args()

    testability = load_testability(args.testability)

    evidence = defaultdict(new_evidence)

    process_peptides(args.peptides, evidence)
    process_psms(args.psms, evidence)

    fieldnames = [
        "sorf_id",
        "aa_length",
        "ms_testable",
        "n_testable_peptides",
        "ms_evidence_class",

        "best_unique_peptide_qvalue",
        "best_unique_psm_qvalue",
        "best_shared_sorf_peptide_qvalue",
        "best_shared_canonical_peptide_qvalue",

        "n_unique_peptides_q01",
        "n_unique_peptides_q05",

        "n_shared_sorf_peptides_q01",
        "n_shared_sorf_peptides_q05",

        "n_shared_canonical_peptides_q01",
        "n_shared_canonical_peptides_q05",

        "n_unique_psms_psmq01",
        "n_unique_psms_psmq05",

        "fractions_unique_peptide_q01",
        "fractions_unique_peptide_q05",
        "fractions_shared_sorf_peptide_q01",
        "fractions_shared_sorf_peptide_q05",
    ]

    class_counts = defaultdict(int)
    inconsistencies = []

    with open(args.output, "w", newline="") as out:
        writer = csv.DictWriter(
            out,
            delimiter="\t",
            fieldnames=fieldnames,
        )

        writer.writeheader()

        for sorf_id, test_row in testability.items():
            rec = evidence[sorf_id]

            final_class = classify_final(
                test_row["testable"],
                rec,
            )

            class_counts[final_class] += 1

            has_ms_evidence = (
                rec["unique_q05_peptides"]
                or rec["shared_sorf_q05_peptides"]
                or rec["canonical_q05_peptides"]
            )

            if test_row["testable"] == "no" and has_ms_evidence:
                inconsistencies.append(sorf_id)

            writer.writerow({
                "sorf_id": sorf_id,
                "aa_length": test_row["aa_length"],
                "ms_testable": test_row["testable"],
                "n_testable_peptides": test_row["n_testable_peptides"],

                "ms_evidence_class": final_class,

                "best_unique_peptide_qvalue":
                    fmt_float(rec["best_unique_peptide_q"]),

                "best_unique_psm_qvalue":
                    fmt_float(rec["best_unique_psm_q"]),

                "best_shared_sorf_peptide_qvalue":
                    fmt_float(rec["best_shared_sorf_peptide_q"]),

                "best_shared_canonical_peptide_qvalue":
                    fmt_float(rec["best_canonical_peptide_q"]),

                "n_unique_peptides_q01":
                    len(rec["unique_q01_peptides"]),

                "n_unique_peptides_q05":
                    len(rec["unique_q05_peptides"]),

                "n_shared_sorf_peptides_q01":
                    len(rec["shared_sorf_q01_peptides"]),

                "n_shared_sorf_peptides_q05":
                    len(rec["shared_sorf_q05_peptides"]),

                "n_shared_canonical_peptides_q01":
                    len(rec["canonical_q01_peptides"]),

                "n_shared_canonical_peptides_q05":
                    len(rec["canonical_q05_peptides"]),

                "n_unique_psms_psmq01":
                    len(rec["unique_q01_psms"]),

                "n_unique_psms_psmq05":
                    len(rec["unique_q05_psms"]),

                "fractions_unique_peptide_q01":
                    fmt_set(rec["unique_q01_fractions"]),

                "fractions_unique_peptide_q05":
                    fmt_set(rec["unique_q05_fractions"]),

                "fractions_shared_sorf_peptide_q01":
                    fmt_set(rec["shared_q01_fractions"]),

                "fractions_shared_sorf_peptide_q05":
                    fmt_set(rec["shared_q05_fractions"]),
            })

    print(f"sORFs no relatorio: {len(testability)}")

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
        print(f"  {key}: {class_counts[key]}")

    if inconsistencies:
        print(
            "\nATENCAO: foram encontrados sORFs classificados como "
            "ms_testable=no mas com evidencia MS:"
        )

        for sorf_id in inconsistencies:
            print(f"  {sorf_id}")

        print(
            "Isso indica que a simulacao de testabilidade e os parametros "
            "reais da busca nao estao perfeitamente alinhados."
        )

    print(f"\nSaida: {args.output}")


if __name__ == "__main__":
    main()
