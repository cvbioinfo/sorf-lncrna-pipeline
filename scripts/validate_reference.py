#!/usr/bin/env python3
import argparse
import hashlib
from pathlib import Path


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def fasta_lengths(path):
    lengths = {}
    name = None
    n = 0
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lengths[name] = n
    return lengths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--gff', required=True)
    ap.add_argument('--proteome', default='')
    ap.add_argument('--expected-assembly', default='')
    ap.add_argument('--output', required=True)
    args = ap.parse_args()

    for p in [args.fasta, args.gff]:
        if not Path(p).is_file():
            raise SystemExit(f'ERRO: referencia ausente: {p}')
    if args.proteome and not Path(args.proteome).is_file():
        raise SystemExit(f'ERRO: proteoma ausente: {args.proteome}')

    lens = fasta_lengths(args.fasta)
    if not lens:
        raise SystemExit('ERRO: FASTA sem sequencias')

    gff_seqids = set()
    max_end = {}
    header_lines = []
    with open(args.gff) as f:
        for line in f:
            if line.startswith('#'):
                if len(header_lines) < 300:
                    header_lines.append(line.rstrip())
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 5:
                continue
            seqid = parts[0]
            try:
                end = int(parts[4])
            except ValueError:
                continue
            gff_seqids.add(seqid)
            max_end[seqid] = max(max_end.get(seqid, 0), end)

    missing = sorted(gff_seqids - set(lens))
    if missing:
        raise SystemExit('ERRO: GFF contem seqids ausentes no FASTA. Exemplos: ' + ', '.join(missing[:10]))
    overflow = [(s, e, lens[s]) for s, e in max_end.items() if e > lens[s]]
    if overflow:
        s, e, L = overflow[0]
        raise SystemExit(f'ERRO: coordenada GFF fora do FASTA: {s} end={e} > length={L}')

    if args.expected_assembly:
        header = '\n'.join(header_lines)
        if args.expected_assembly not in header:
            raise SystemExit(
                f"ERRO: assembly esperado '{args.expected_assembly}' nao encontrado no cabecalho do GFF. "
                'Confira se genoma/anotacao pertencem ao organismo e assembly corretos.'
            )

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, 'w') as f:
        f.write('reference_validation\tOK\n')
        f.write(f'fasta\t{args.fasta}\tsha256={sha256(args.fasta)}\tseqs={len(lens)}\n')
        f.write(f'gff\t{args.gff}\tsha256={sha256(args.gff)}\tseqids={len(gff_seqids)}\n')
        if args.proteome:
            f.write(f'proteome\t{args.proteome}\tsha256={sha256(args.proteome)}\n')
        if args.expected_assembly:
            f.write(f'expected_assembly\t{args.expected_assembly}\n')
    print('Referencia validada com sucesso.')
    print(f'Saida: {out}')

if __name__ == '__main__':
    main()
