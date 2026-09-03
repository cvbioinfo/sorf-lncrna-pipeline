#!/usr/bin/env python3
"""
Constroi o banco de dados FASTA ALVO (sem decoys) para busca no Comet,
que vai gerar os decoys internamente (decoy_search=1, decoy_prefix=DECOY_).

Combina:
  1. sORFs candidatas traduzidas (prefixo sORF_)
  2. Proteoma canonico (prefixo CANONICAL_)

Alem disso, roda uma checagem de colisao decoy-alvo: reverte cada
sequencia (mesma logica que o Comet vai usar internamente) e verifica se
o resultado bate com alguma sequencia real do banco alvo. Isso e
especialmente relevante aqui porque as sORFs sao muito curtas (3-100aa),
o que aumenta a chance de uma sequencia revertida coincidir por acaso com
uma sequencia real -- inflando falsamente o "acerto" de decoys e
distorcendo a estimativa de FDR.

A checagem nao MODIFICA o banco de saida (o Comet ainda decide como
reverter internamente) -- e so um relatorio de risco, para voce decidir
se algumas sequencias precisam de atencao extra na interpretacao dos
resultados finais.

Uso:
    python3 build_target_database.py \
        sorfs_translated.faa \
        protein.faa \
        target_database.fasta \
        collision_report.tsv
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
        fout.write(seq[i:i + line_width] + "\n")


def main():
    if len(sys.argv) != 5:
        sys.exit(
            "Uso: python3 build_target_database.py "
            "sorfs_translated.faa protein.faa target_database.fasta collision_report.tsv"
        )
    sorf_path, canonical_path, output_path, collision_path = sys.argv[1:5]

    print("Lendo sORFs traduzidas...")
    sorf_records = read_fasta(sorf_path)
    print(f"  {len(sorf_records)} sequencias")

    print("Lendo proteoma canonico...")
    canonical_records = read_fasta(canonical_path)
    print(f"  {len(canonical_records)} sequencias")

    # monta banco alvo com prefixos
    all_targets = []
    for header, seq in sorf_records:
        all_targets.append((f"sORF_{header}", seq))
    for header, seq in canonical_records:
        all_targets.append((f"CANONICAL_{header}", seq))

    print(f"\nEscrevendo banco alvo ({len(all_targets)} sequencias)...")
    with open(output_path, "w") as fout:
        for header, seq in all_targets:
            write_fasta(fout, header, seq)

    # checagem de colisao: sequencia revertida bate com alguma sequencia real?
    print("Checando colisoes decoy-alvo (sequencia revertida == sequencia real)...")
    seq_to_headers = {}
    for header, seq in all_targets:
        seq_to_headers.setdefault(seq, []).append(header)

    collisions = []
    for header, seq in all_targets:
        rev_seq = seq[::-1]
        if rev_seq == seq:
            # palindromo -- decoy identico ao proprio alvo, sempre colide
            collisions.append((header, seq, "self_palindrome", ";".join(seq_to_headers[seq])))
        elif rev_seq in seq_to_headers:
            matched = seq_to_headers[rev_seq]
            collisions.append((header, seq, "matches_other_target", ";".join(matched)))

    with open(collision_path, "w") as fout:
        fout.write("header\tsequence\tcollision_type\tmatched_headers\n")
        for header, seq, ctype, matched in collisions:
            fout.write(f"{header}\t{seq}\t{ctype}\t{matched}\n")

    print(f"\nSequencias target: {len(all_targets)}")
    print(f"Colisoes detectadas: {len(collisions)}")
    print(f"Banco alvo salvo em: {output_path}")
    print(f"Relatorio de colisoes salvo em: {collision_path}")

    if collisions:
        print(
            "\nATENCAO: sequencias listadas no relatorio de colisao terao "
            "decoys identicos a alvos reais quando o Comet reverter internamente. "
            "Isso pode inflar falsamente o FDR estimado para essas sequencias "
            "especificas -- considere tratar hits envolvendo essas sequencias "
            "com cautela extra na interpretacao final."
        )


if __name__ == "__main__":
    main()
