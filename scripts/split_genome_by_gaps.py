#!/usr/bin/env python3
"""
Divide um genoma em nivel de cromossomo em sub-sequencias livres de N,
cortando nos gaps (runs de N). Gera:
  1. FASTA de saida, pronto para o MiPepid (so ATCG)
  2. TSV de mapeamento de coordenadas (para converter sORFs de volta
     para coordenadas do cromossomo original)

Uso:
    python3 split_genome_by_gaps.py <input.fa> <output_dir> [min_gap_size] [min_fragment_size]

    min_gap_size: tamanho minimo de run de N para cortar (default: 1, ou seja,
                  corta em QUALQUER ocorrencia de N - e o comportamento
                  recomendado, ja que o MiPepid exige ATCG puro; aumentar
                  esse valor so faz sentido se voce quiser manter N isolados
                  dentro dos fragmentos por algum motivo especifico)
    min_fragment_size:  descarta fragmentos menores que isso apos o corte
                        (default: 100) - fragmentos muito curtos nao
                        comportam sORFs relevantes
"""
import sys
import re
import os

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("Precisa do Biopython instalado: pip install biopython --break-system-packages")


def split_sequence_by_gaps(seq_str, min_gap_size):
    """Retorna lista de (start_0based, end_exclusive, subsequence) sem N"""
    fragments = []
    # Encontra todos os runs de N (ou n) com tamanho >= min_gap_size
    gap_pattern = re.compile(r'[Nn]{%d,}' % min_gap_size)
    gaps = [(m.start(), m.end()) for m in gap_pattern.finditer(seq_str)]

    cursor = 0
    boundaries = []
    for gap_start, gap_end in gaps:
        boundaries.append((cursor, gap_start))
        cursor = gap_end
    boundaries.append((cursor, len(seq_str)))

    for start, end in boundaries:
        if end > start:
            fragments.append((start, end, seq_str[start:end]))

    return fragments


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)

    input_fasta = sys.argv[1]
    output_dir = sys.argv[2]
    min_gap_size = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    min_fragment_size = int(sys.argv[4]) if len(sys.argv) > 4 else 100

    os.makedirs(output_dir, exist_ok=True)
    output_fasta = os.path.join(output_dir, "genome_split_no_N.fa")
    mapping_file = os.path.join(output_dir, "coordinate_mapping.tsv")

    total_fragments = 0
    total_bases_kept = 0
    total_bases_original = 0
    leftover_ambiguous = 0

    with open(output_fasta, "w") as fout, open(mapping_file, "w") as fmap:
        fmap.write("fragment_id\toriginal_chrom\toriginal_start_0based\toriginal_end_exclusive\tfragment_length\n")

        for record in SeqIO.parse(input_fasta, "fasta"):
            chrom_id = record.id
            seq_str = str(record.seq).upper()
            total_bases_original += len(seq_str)

            fragments = split_sequence_by_gaps(seq_str, min_gap_size)

            for frag_idx, (start, end, subseq) in enumerate(fragments, start=1):
                if len(subseq) < min_fragment_size:
                    continue

                # Checagem final: garante que sobrou so ATCG
                non_atcg = set(subseq) - set("ATCG")
                if non_atcg:
                    leftover_ambiguous += 1
                    continue  # pula fragmento com bases ambiguas residuais (ex: N isolado curto)

                fragment_id = f"{chrom_id}_frag{frag_idx}"
                fout.write(f">{fragment_id}\n")
                # Quebra em linhas de 60 caracteres (padrao FASTA)
                for i in range(0, len(subseq), 60):
                    fout.write(subseq[i:i+60] + "\n")

                fmap.write(f"{fragment_id}\t{chrom_id}\t{start}\t{end}\t{len(subseq)}\n")

                total_fragments += 1
                total_bases_kept += len(subseq)

    print(f"Cromossomos processados, fragmentos gerados: {total_fragments}")
    print(f"Bases no genoma original: {total_bases_original:,}")
    print(f"Bases mantidas (livres de N, >= {min_fragment_size}bp): {total_bases_kept:,} "
          f"({100*total_bases_kept/total_bases_original:.1f}%)")
    if leftover_ambiguous:
        print(f"AVISO: {leftover_ambiguous} fragmentos descartados por conter bases "
              f"ambiguas residuais (N isolados menores que min_gap_size={min_gap_size})")
    print(f"\nFASTA de saida: {output_fasta}")
    print(f"Mapeamento de coordenadas: {mapping_file}")


if __name__ == "__main__":
    main()
