#!/usr/bin/env python3
import argparse
import csv
import math
from collections import OrderedDict


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return 0.0


def read_group(path, threshold):
    rows = OrderedDict()
    with open(path, newline='') as fh:
        r = csv.DictReader(fh, delimiter='\t')
        if not r.fieldnames or 'sorf_id' not in r.fieldnames:
            raise SystemExit(f'ERRO: sorf_id ausente em {path}')
        tpm_fields = [x for x in r.fieldnames if x.startswith('TPM_')]
        if not tpm_fields:
            raise SystemExit(f'ERRO: nenhuma coluna TPM_* encontrada em {path}')
        for row in r:
            sid = row['sorf_id']
            vals = [fnum(row.get(c, 0)) for c in tpm_fields]
            n = sum(v >= threshold for v in vals)
            mean = sum(vals) / len(vals) if vals else 0.0
            rows[sid] = {
                'row': row,
                'tpm_fields': tpm_fields,
                'n_libraries': n,
                'mean_tpm': mean,
            }
    return rows


def main():
    ap = argparse.ArgumentParser(description='Une suporte RNA-seq de dois conjuntos sem classificar tratamento.')
    ap.add_argument('biotic')
    ap.add_argument('abiotic')
    ap.add_argument('output')
    ap.add_argument('--tpm-threshold', type=float, default=1.0)
    args = ap.parse_args()

    b = read_group(args.biotic, args.tpm_threshold)
    a = read_group(args.abiotic, args.tpm_threshold)
    ids = list(OrderedDict.fromkeys(list(b) + list(a)))

    b_tpm = next(iter(b.values()))['tpm_fields'] if b else []
    a_tpm = next(iter(a.values()))['tpm_fields'] if a else []
    base_fields = ['sorf_id', 'length_nt', 'rnaseq_support',
                   'n_libraries_biotic', 'mean_tpm_biotic',
                   'n_libraries_abiotic', 'mean_tpm_abiotic']
    out_fields = base_fields + b_tpm + [x for x in a_tpm if x not in b_tpm]

    with open(args.output, 'w', newline='') as out:
        w = csv.DictWriter(out, delimiter='\t', fieldnames=out_fields, extrasaction='ignore')
        w.writeheader()
        for sid in ids:
            br = b.get(sid)
            ar = a.get(sid)
            if br and ar:
                support = 'both'
            elif br:
                support = 'biotic'
            else:
                support = 'abiotic'
            src = br or ar
            raw = src['row']
            length_nt = raw.get('length_nt') or raw.get('Length') or raw.get('length') or 'NA'
            row = {
                'sorf_id': sid,
                'length_nt': length_nt,
                'rnaseq_support': support,
                'n_libraries_biotic': br['n_libraries'] if br else 0,
                'mean_tpm_biotic': f"{br['mean_tpm']:.6g}" if br else '0',
                'n_libraries_abiotic': ar['n_libraries'] if ar else 0,
                'mean_tpm_abiotic': f"{ar['mean_tpm']:.6g}" if ar else '0',
            }
            for c in b_tpm:
                row[c] = br['row'].get(c, '0') if br else '0'
            for c in a_tpm:
                row[c] = ar['row'].get(c, '0') if ar else '0'
            w.writerow(row)

    print(f'sORFs com suporte RNA-seq: {len(ids)}')
    print(f'Saida: {args.output}')

if __name__ == '__main__':
    main()
