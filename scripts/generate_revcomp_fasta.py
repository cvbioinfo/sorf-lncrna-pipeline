#!/usr/bin/env python3
"""
Gera o reverso complementar de cada sequencia em genome_split_no_N.fa,
para rodar o MiPepid uma segunda vez e capturar sORFs da fita '-'
(o MiPepid so varre a fita senso do FASTA que voce fornece).

Cada header recebe o sufixo "_rc" (ex: chr1_frag1 -> chr1_frag1_rc), para
que o script de conversao de coordenadas (convert_mipepid_coords.py)
consiga identificar que aquela predicao veio do reverso e aplicar a
formula de conversao correta (fita '-').

Uso:
    python3 generate_revcomp_fasta.py genome_split_no_N.fa genome_split_no_N_revcomp.fa
"""
import sys

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def main():
    if len(sys.argv) != 3:
        sys.exit("Uso: python3 generate_revcomp_fasta.py input.fa output_revcomp.fa")

    input_fasta = sys.argv[1]
    output_fasta = sys.argv[2]

    n_seqs = 0
    with open(input_fasta) as fin, open(output_fasta, "w") as fout:
        header = None
        seq_chunks = []

        def flush():
            nonlocal n_seqs
            if header is None:
                return
            seq = "".join(seq_chunks)
            rc = revcomp(seq)
            fout.write(f">{header}_rc\n")
            for i in range(0, len(rc), 60):
                fout.write(rc[i:i+60] + "\n")
            n_seqs += 1

        for line in fin:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                header = line[1:].split()[0]  # pega so o ID, sem descricao extra
                seq_chunks = []
            else:
                seq_chunks.append(line)
        flush()  # ultima sequencia do arquivo

    print(f"Sequencias revcomp geradas: {n_seqs}")
    print(f"Saida: {output_fasta}")


if __name__ == "__main__":
    main()
