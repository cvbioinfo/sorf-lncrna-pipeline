#!/usr/bin/env python3
"""
Constroi o banco de dados FASTA para busca proteogenomica, combinando:
  1. Proteoma canonico (proteinas ja anotadas, para servir de "fundo"
     e permitir identificar/descartar peptideos que na verdade pertencem
     a proteinas ja conhecidas, nao as sORFs candidatas)
  2. sORFs candidatas traduzidas (o alvo real da busca)
  3. Sequencias DECOY (reversas) de ambos, necessarias para o motor de
     busca estimar a taxa de falsos positivos (FDR) empiricamente --
     um decoy so pode "bater" por acaso, entao a proporcao de acertos
     em decoys vs. targets calibra o corte de significancia.

Uso:
    python3 build_decoy_database.py \
        sorfs_translated.faa \
        protein.faa \
        proteogenomics_database.fasta
"""
import sys


def read_fasta(path):
    """Retorna lista de (header, sequence)"""
    records = []
    header, seq_chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_chunks)))
                header = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if header is not None:
        records.append((header, "".join(seq_chunks)))
    return records


def write_fasta(fout, header, seq, line_width=60):
    fout.write(f">{header}\n")
    for i in range(0, len(seq), line_width):
        fout.write(seq[i:i+line_width] + "\n")


def main():
    if len(sys.argv) != 4:
        sys.exit("Uso: python3 build_decoy_database.py sorfs_translated.faa protein.faa output.fasta")

    sorf_path, canonical_path, output_path = sys.argv[1:4]

    print("Lendo sORFs traduzidas...")
    sorf_records = read_fasta(sorf_path)
    print(f"  {len(sorf_records)} sequencias")

    print("Lendo proteoma canonico...")
    canonical_records = read_fasta(canonical_path)
    print(f"  {len(canonical_records)} sequencias")

    n_targets = 0
    n_decoys = 0

    with open(output_path, "w") as fout:
        # --- TARGETS ---
        # sORFs candidatas com prefixo identificavel, para facilitar filtragem
        # dos resultados de busca depois (separar hits em sORF vs. canonico)
        for header, seq in sorf_records:
            write_fasta(fout, f"sORF_{header}", seq)
            n_targets += 1

        for header, seq in canonical_records:
            write_fasta(fout, f"CANONICAL_{header}", seq)
            n_targets += 1

        # --- DECOYS (reversos) ---
        # Reverter a sequencia (nao embaralhar) e a convencao mais comum e
        # reprodutivel para geracao de decoys em proteomica (preserva
        # composicao de aminoacidos exata, alterando so a ordem).
        for header, seq in sorf_records:
            write_fasta(fout, f"DECOY_sORF_{header}", seq[::-1])
            n_decoys += 1

        for header, seq in canonical_records:
            write_fasta(fout, f"DECOY_CANONICAL_{header}", seq[::-1])
            n_decoys += 1

    print(f"\nSequencias target: {n_targets}")
    print(f"Sequencias decoy: {n_decoys}")
    print(f"Total no banco: {n_targets + n_decoys}")
    print(f"Saida: {output_path}")


if __name__ == "__main__":
    main()
