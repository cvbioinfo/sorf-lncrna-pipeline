#!/usr/bin/env python3
import argparse
import csv
import os


def read_tsv(path, key='sorf_id'):
    rows = {}
    fields = []
    if not path or not os.path.exists(path):
        return rows, fields
    with open(path, newline='') as f:
        r = csv.DictReader(f, delimiter='\t')
        fields = r.fieldnames or []
        if key not in fields:
            raise SystemExit(f'ERRO: coluna {key} ausente em {path}')
        for row in r:
            k = row[key]
            if k in rows:
                raise SystemExit(f'ERRO: {key} duplicado em {path}: {k}')
            rows[k] = row
    return rows, fields


def read_bed(path):
    rows = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            x = line.rstrip('\n').split('\t')
            if len(x) < 8:
                continue
            rows[x[3]] = {
                'chrom': x[0],
                'sorf_start_1based': str(int(x[1]) + 1),
                'sorf_end_1based': x[2],
                'strand': x[5],
                'mipepid_probability': x[4],
                'length_nt': x[7],
                'mipepid_classification': x[6],
                'fragment_id': x[8] if len(x) > 8 else 'NA',
                'fragment_start_at': x[9] if len(x) > 9 else 'NA',
                'fragment_end_at': x[10] if len(x) > 10 else 'NA',
            }
    return rows


def read_fasta(path):
    seqs = {}
    h, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if h is not None:
                    seqs[h] = ''.join(chunks)
                h = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if h is not None:
            seqs[h] = ''.join(chunks)
    return seqs


def main():
    ap = argparse.ArgumentParser(description='Constroi relatorio final enxuto e relatorio completo de auditoria.')
    ap.add_argument('--rnaseq', required=True)
    ap.add_argument('--context', required=True)
    ap.add_argument('--bed', required=True)
    ap.add_argument('--translated', required=True)
    ap.add_argument('--ms-evidence', default='')
    ap.add_argument('--main-output', required=True)
    ap.add_argument('--full-output', required=True)
    args = ap.parse_args()

    rnaseq, rnaseq_fields = read_tsv(args.rnaseq)
    context, context_fields = read_tsv(args.context)
    bed = read_bed(args.bed)
    seqs = read_fasta(args.translated)
    ms, ms_fields = read_tsv(args.ms_evidence) if args.ms_evidence and os.path.exists(args.ms_evidence) else ({}, [])

    main_fields = [
        'sorf_id',
        'chrom','sorf_start_1based','sorf_end_1based','strand',
        'aa_length','micropeptide_sequence','mipepid_probability',
        'genomic_context','overlap_gene_ids',
        'rnaseq_support','n_libraries_biotic','mean_tpm_biotic','n_libraries_abiotic','mean_tpm_abiotic',
        'ms_testable','ms_confidence','ms_specificity',
        'best_ms_peptide_sequence','best_ms_peptide_qvalue','ms_cutoff_met','ms_fractions',
        'peptide_genomic_start_1based','peptide_genomic_end_1based'
    ]

    bed_fields = ['chrom','sorf_start_1based','sorf_end_1based','strand','mipepid_probability',
                  'length_nt','mipepid_classification','fragment_id','fragment_start_at','fragment_end_at']
    derived = ['aa_length','micropeptide_sequence']
    full_fields = []
    for f in ['sorf_id'] + bed_fields + derived + rnaseq_fields + context_fields + ms_fields:
        if f != 'sorf_id' or not full_fields:
            if f not in full_fields:
                full_fields.append(f)

    os.makedirs(os.path.dirname(args.main_output) or '.', exist_ok=True)
    os.makedirs(os.path.dirname(args.full_output) or '.', exist_ok=True)

    missing_bed = missing_seq = 0
    with open(args.main_output, 'w', newline='') as fm, open(args.full_output, 'w', newline='') as ff:
        wm = csv.DictWriter(fm, delimiter='\t', fieldnames=main_fields, extrasaction='ignore')
        wf = csv.DictWriter(ff, delimiter='\t', fieldnames=full_fields, extrasaction='ignore')
        wm.writeheader(); wf.writeheader()
        for sid, rr in rnaseq.items():
            b = bed.get(sid, {})
            c = context.get(sid, {})
            seq = seqs.get(sid, '')
            m = ms.get(sid)
            if not b:
                missing_bed += 1
            if not seq:
                missing_seq += 1
            row = {'sorf_id': sid}
            row.update(b)
            row.update(rr)
            row.update(c)
            row['micropeptide_sequence'] = seq or 'NA'
            row['aa_length'] = str(len(seq)) if seq else 'NA'
            if m:
                row.update(m)
            else:
                row.update({
                    'ms_testable': 'not_run',
                    'ms_confidence': 'not_run',
                    'ms_specificity': 'not_run',
                    'best_ms_peptide_sequence': 'NA',
                    'best_ms_peptide_qvalue': 'NA',
                    'ms_cutoff_met': 'not_run',
                    'ms_fractions': 'NA',
                    'peptide_genomic_start_1based': 'NA',
                    'peptide_genomic_end_1based': 'NA',
                })
            wm.writerow({k: row.get(k, 'NA') for k in main_fields})
            wf.writerow({k: row.get(k, 'NA') for k in full_fields})

    if missing_bed:
        raise SystemExit(f'ERRO: {missing_bed} sORFs RNA-seq sem coordenadas no BED')
    if missing_seq:
        raise SystemExit(f'ERRO: {missing_seq} sORFs RNA-seq sem sequencia traduzida; regenere sorfs_translated.faa')
    if ms and set(ms) != set(rnaseq):
        extra = len(set(ms) - set(rnaseq))
        missing = len(set(rnaseq) - set(ms))
        if extra or missing:
            raise SystemExit(f'ERRO: inconsistencia RNA/MS: {missing} sem MS record; {extra} extras no MS')

    print(f'sORFs no relatorio final: {len(rnaseq)}')
    print(f'Principal: {args.main_output}')
    print(f'Completo: {args.full_output}')

if __name__ == '__main__':
    main()
