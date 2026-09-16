#!/usr/bin/env python3
import argparse
import csv
import sys


def main():
    ap = argparse.ArgumentParser(
        description="Exporta subconjuntos de sORFs com evidencia MS exclusiva rigorosa ou exploratoria."
    )
    ap.add_argument("input")
    ap.add_argument("rigorous_output")
    ap.add_argument("exploratory_output")
    args = ap.parse_args()

    with open(args.input, newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        required = {"sorf_id", "ms_confidence", "ms_specificity"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            sys.exit("Erro: colunas ausentes em %s: %s" % (args.input, ", ".join(sorted(missing))))

        with open(args.rigorous_output, "w", newline="") as fr, open(
            args.exploratory_output, "w", newline=""
        ) as fe:
            wr = csv.DictWriter(fr, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n")
            we = csv.DictWriter(fe, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n")
            wr.writeheader()
            we.writeheader()

            nr = ne = 0
            for row in reader:
                if row["ms_specificity"] != "unique_sorf":
                    continue
                if row["ms_confidence"] == "rigorous":
                    wr.writerow(row)
                    nr += 1
                elif row["ms_confidence"] == "exploratory":
                    we.writerow(row)
                    ne += 1

    print(f"rigorous_unique: {nr} -> {args.rigorous_output}")
    print(f"exploratory_unique: {ne} -> {args.exploratory_output}")


if __name__ == "__main__":
    main()
