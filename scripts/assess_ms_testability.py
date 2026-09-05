#!/usr/bin/env python3

import sys

AA_MASS = {
    "A": 71.037114,
    "R": 156.101111,
    "N": 114.042927,
    "D": 115.026943,
    "C": 103.009185 + 57.021464,  # carbamidometilacao fixa
    "E": 129.042593,
    "Q": 128.058578,
    "G": 57.021464,
    "H": 137.058912,
    "I": 113.084064,
    "L": 113.084064,
    "K": 128.094963,
    "M": 131.040485,
    "F": 147.068414,
    "P": 97.052764,
    "S": 87.032028,
    "T": 101.047679,
    "W": 186.079313,
    "Y": 163.063329,
    "V": 99.068414,
}

H2O = 18.010565
PROTON = 1.007276

MIN_LENGTH = 5
MAX_LENGTH = 50
MIN_MASS = 600.0
MAX_MASS = 5000.0
MAX_MISSED_CLEAVAGES = 2


def read_fasta(path):
    records = {}
    current_id = None
    seq_parts = []

    with open(path) as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    records[current_id] = "".join(seq_parts)

                current_id = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)

        if current_id is not None:
            records[current_id] = "".join(seq_parts)

    return records


def tryptic_peptides(sequence, max_missed=2):
    """
    Trypsin: cliva depois de K/R, exceto quando o proximo residuo e P.
    Gera tambem peptideos com ate max_missed missed cleavages.
    """
    cuts = [0]

    for i in range(len(sequence) - 1):
        if sequence[i] in {"K", "R"} and sequence[i + 1] != "P":
            cuts.append(i + 1)

    cuts.append(len(sequence))

    peptides = []

    for start_idx in range(len(cuts) - 1):
        for missed in range(max_missed + 1):
            end_idx = start_idx + missed + 1

            if end_idx >= len(cuts):
                break

            peptide = sequence[cuts[start_idx]:cuts[end_idx]]

            if peptide:
                peptides.append(peptide)

    return peptides


def peptide_mh_mass(peptide):
    try:
        return sum(AA_MASS[aa] for aa in peptide) + H2O + PROTON
    except KeyError:
        return None


def candidate_protein_sequences(sequence):
    """
    Considera a sequencia intacta e, quando inicia em M,
    uma versao sem a Met N-terminal.
    """
    sequences = [sequence]

    if sequence.startswith("M") and len(sequence) > 1:
        sequences.append(sequence[1:])

    return sequences


def main():
    if len(sys.argv) != 3:
        sys.exit(
            f"Uso: {sys.argv[0]} sorfs_translated.faa output.tsv"
        )

    fasta_path = sys.argv[1]
    output_path = sys.argv[2]

    records = read_fasta(fasta_path)

    n_testable = 0
    n_not_testable = 0

    with open(output_path, "w") as out:
        out.write(
            "sorf_id\t"
            "aa_length\t"
            "testable\t"
            "n_testable_peptides\t"
            "shortest_testable_peptide_aa\t"
            "longest_testable_peptide_aa\n"
        )

        for sorf_id, sequence in records.items():
            valid_peptides = set()

            for protein_sequence in candidate_protein_sequences(sequence):
                for peptide in tryptic_peptides(
                    protein_sequence,
                    MAX_MISSED_CLEAVAGES,
                ):
                    length = len(peptide)

                    if not MIN_LENGTH <= length <= MAX_LENGTH:
                        continue

                    mass = peptide_mh_mass(peptide)

                    if mass is None:
                        continue

                    if MIN_MASS <= mass <= MAX_MASS:
                        valid_peptides.add(peptide)

            if valid_peptides:
                testable = "yes"
                n_testable += 1

                lengths = [len(p) for p in valid_peptides]
                shortest = min(lengths)
                longest = max(lengths)
            else:
                testable = "no"
                n_not_testable += 1
                shortest = "NA"
                longest = "NA"

            out.write(
                f"{sorf_id}\t"
                f"{len(sequence)}\t"
                f"{testable}\t"
                f"{len(valid_peptides)}\t"
                f"{shortest}\t"
                f"{longest}\n"
            )

    print(f"sORFs analisados: {len(records)}")
    print(f"Testaveis por MS: {n_testable}")
    print(f"Nao testaveis por MS: {n_not_testable}")
    print(f"Saida: {output_path}")


if __name__ == "__main__":
    main()
