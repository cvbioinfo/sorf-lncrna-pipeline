#!/usr/bin/env python3
"""
Extrai a sequencia nucleotidica de cada sORF validada (a partir das
coordenadas genomicas ja calculadas) e traduz para sequencia de
aminoacidos, gerando o FASTA de entrada para a etapa de banco de dados
customizado de proteogenomica.

Assume start codon ATG (unico start considerado pelo MiPepid) e usa a
tabela padrao do codigo genetico. O codon de parada e excluido da
sequencia proteica final (convencao padrao de FASTA de proteina).

Uso:
    python3 translate_validated_sorfs.py \
        sorfs_final_report.tsv \
        mipepid_filtered.bed \
        genoma.fna \
        sorfs_translated.faa
"""
import sys

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("Precisa do Biopython: pip install biopython --break-system-packages")

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate(nt_seq):
    """Traduz nt->aa, para no primeiro stop codon (nao incluido no output)."""
    protein = []
    for i in range(0, len(nt_seq) - 2, 3):
        codon = nt_seq[i:i+3].upper()
        aa = CODON_TABLE.get(codon, "X")  # X para codon invalido/ambiguo
        if aa == "*":
            break
        protein.append(aa)
    return "".join(protein)


def load_validated_ids(report_path):
    ids = set()
    with open(report_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        id_idx = header.index("sorf_id")
        for line in f:
            fields = line.rstrip("\n").split("\t")
            ids.add(fields[id_idx])
    return ids


def load_coordinates(bed_path, wanted_ids):
    """Retorna {sorf_id: (chrom, start_0based, end_exclusive, strand)}"""
    coords = {}
    with open(bed_path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            sorf_id = fields[3]
            if sorf_id in wanted_ids:
                coords[sorf_id] = (fields[0], int(fields[1]), int(fields[2]), fields[5])
    return coords


def main():
    if len(sys.argv) != 5:
        sys.exit("Uso: python3 translate_validated_sorfs.py report.tsv filtered.bed genoma.fna output.faa")

    report_path, bed_path, genome_path, output_path = sys.argv[1:5]

    print("Carregando lista de sORFs validadas...")
    wanted_ids = load_validated_ids(report_path)
    print(f"  {len(wanted_ids)} sORFs")

    print("Carregando coordenadas...")
    coords = load_coordinates(bed_path, wanted_ids)
    print(f"  {len(coords)} coordenadas encontradas ({len(wanted_ids) - len(coords)} sORFs sem coordenada -- confira se o BED bate com o report)")

    print("Indexando genoma...")
    genome_index = SeqIO.index(genome_path, "fasta")

    n_ok, n_fail_chrom, n_fail_len = 0, 0, 0
    with open(output_path, "w") as fout:
        for sorf_id, (chrom, start, end, strand) in coords.items():
            if chrom not in genome_index:
                n_fail_chrom += 1
                continue

            record = genome_index[chrom]
            nt_seq = str(record.seq[start:end])
            if strand == "-":
                nt_seq = revcomp(nt_seq)

            protein = translate(nt_seq)

            if len(protein) < 2:  # sequencia degenerada demais para ser util
                n_fail_len += 1
                continue

            fout.write(f">{sorf_id}\n{protein}\n")
            n_ok += 1

    genome_index.close()

    print(f"\nTraduzidas com sucesso: {n_ok}")
    if n_fail_chrom:
        print(f"AVISO: {n_fail_chrom} descartadas por cromossomo nao encontrado no genoma")
    if n_fail_len:
        print(f"AVISO: {n_fail_len} descartadas por proteina resultante muito curta")
    print(f"Saida: {output_path}")


if __name__ == "__main__":
    main()
