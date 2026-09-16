#!/usr/bin/env python3
import argparse
import csv
import re
from collections import defaultdict

Q_RIGOROUS = 0.01
Q_EXPLORATORY = 0.05


def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def truthy(x):
    return str(x).strip().lower() in {'1','true','yes','y','sim'}


def find_col(header, names, required=True):
    lower = {h.lower(): i for i, h in enumerate(header)}
    for n in names:
        if n.lower() in lower:
            return lower[n.lower()]
    if required:
        raise SystemExit(f"ERRO: nenhuma coluna {names} encontrada. Header: {header}")
    return None


def normalize_peptide(raw):
    s = (raw or '').strip()
    # Percolator/Crux frequentemente usa K.PEPTIDE.R
    if s.count('.') >= 2:
        parts = s.split('.')
        s = '.'.join(parts[1:-1])
    # remove marcadores de modificacao, preservando a sequencia AA
    s = re.sub(r'\[[^\]]*\]|\([^)]*\)|\{[^}]*\}', '', s)
    # marcador n/c terminal em minusculo pode sobrar apos remover modificacao
    s = re.sub(r'^[nc](?=[A-Z])', '', s)
    return ''.join(ch for ch in s.upper() if 'A' <= ch <= 'Z')


def split_proteins(fields, pidx, header_len):
    if pidx is None:
        return []
    vals = fields[pidx:] if pidx == header_len - 1 and len(fields) > header_len else [fields[pidx]]
    out = []
    for v in vals:
        for token in re.split(r'[;,\s]+', v.strip()):
            if token:
                out.append(token)
    return list(dict.fromkeys(out))


def protein_class(proteins):
    sorfs = []
    canonical = []
    for p in proteins:
        p2 = re.sub(r'^DECOY_', '', p)
        if p2.startswith('sORF_'):
            sorfs.append(p2[len('sORF_'):])
        elif p2.startswith('CANONICAL_'):
            canonical.append(p2[len('CANONICAL_'):])
    sorfs = list(dict.fromkeys(sorfs))
    canonical = list(dict.fromkeys(canonical))
    if canonical:
        specificity = 'shared_with_canonical'
    elif len(sorfs) == 1:
        specificity = 'unique_sorf'
    elif len(sorfs) > 1:
        specificity = 'shared_sorfs'
    else:
        specificity = 'unresolved'
    return sorfs, canonical, specificity


def read_fasta(path):
    seqs = {}
    h = None
    chunks = []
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


def read_bed(path):
    d = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            x = line.rstrip('\n').split('\t')
            if len(x) < 8:
                continue
            d[x[3]] = {
                'chrom': x[0], 'start0': int(x[1]), 'end0': int(x[2]),
                'strand': x[5], 'probability': x[4], 'length_nt': x[7]
            }
    return d


def peptide_position(sorf_seq, pep):
    starts = []
    pos = sorf_seq.find(pep)
    while pos != -1:
        starts.append(pos)
        pos = sorf_seq.find(pep, pos + 1)
    if len(starts) == 1:
        s0 = starts[0]
        return 'unique_within_sorf', s0 + 1, s0 + len(pep)
    if len(starts) > 1:
        return 'multiple_within_sorf', None, None
    return 'not_found', None, None


def genomic_peptide_coords(bed, aa_start1, aa_end1):
    if aa_start1 is None:
        return None, None
    s0 = aa_start1 - 1
    length = aa_end1 - aa_start1 + 1
    if bed['strand'] == '+':
        gs0 = bed['start0'] + s0 * 3
        ge0 = gs0 + length * 3
    else:
        ge0 = bed['end0'] - s0 * 3
        gs0 = ge0 - length * 3
    return gs0 + 1, ge0


def cutoff(q):
    if q is None:
        return 'none'
    if q <= Q_RIGOROUS:
        return 'q<=0.01'
    if q <= Q_EXPLORATORY:
        return 'q<=0.05'
    return 'none'


def confidence(q):
    if q is None:
        return 'none'
    if q <= Q_RIGOROUS:
        return 'rigorous'
    if q <= Q_EXPLORATORY:
        return 'exploratory'
    return 'none'


def class_rank(rec):
    q = rec['peptide_qvalue']
    sp = rec['specificity']
    if sp == 'unique_sorf' and q <= .01: return 0
    if sp == 'shared_sorfs' and q <= .01: return 1
    if sp == 'unique_sorf' and q <= .05: return 2
    if sp == 'shared_sorfs' and q <= .05: return 3
    if sp == 'shared_with_canonical' and q <= .05: return 4
    return 9


def evidence_class(rec):
    if not rec:
        return None
    q, sp = rec['peptide_qvalue'], rec['specificity']
    if sp == 'unique_sorf' and q <= .01: return 'rigorous_unique'
    if sp == 'shared_sorfs' and q <= .01: return 'rigorous_shared_sorf'
    if sp == 'unique_sorf' and q <= .05: return 'exploratory_unique'
    if sp == 'shared_sorfs' and q <= .05: return 'exploratory_shared_sorf'
    if sp == 'shared_with_canonical' and q <= .05: return 'shared_with_canonical'
    return None


def normalize_fraction_source(value, fractions):
    """Resolve o nome da fração a partir de uma coluna de arquivo ou identificador.

    Prioriza os nomes explicitamente definidos em config.yaml. Se não houver uma
    correspondência inequívoca, retorna NA em vez de inventar um rótulo como
    ``target`` a partir do PSMId do Percolator.
    """
    value = (value or '').strip()
    if not value:
        return 'NA'

    # Nomes do config têm prioridade (fracao_1, fracao_2, etc.).
    for frac in fractions:
        if frac and frac in value:
            return frac

    # Se a coluna já contiver um arquivo de espectro, usa o basename sem extensões
    # proteômicas conhecidas. Isto cobre, por exemplo, fracao_1.mzML.
    base = value.replace('\\', '/').rsplit('/', 1)[-1]
    for ext in ('.mzML.gz', '.mzML', '.mzXML.gz', '.mzXML', '.raw', '.RAW'):
        if base.endswith(ext):
            base = base[:-len(ext)]
            break

    # Só aceita o basename automaticamente quando não temos lista de frações e o
    # valor parece realmente um nome de arquivo, não um PSMId genérico.
    if not fractions and base and base.lower() not in {'target', 'decoy'}:
        return base
    return 'NA'


def read_psm_stats(path, fractions):
    stats = defaultdict(lambda: {'best_q': None, 'n': 0, 'fractions': set()})
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        pep_i = find_col(header, ['peptide'])
        q_i = find_col(header, ['q-value','q_value','qvalue'])
        id_i = find_col(header, ['PSMId','psm_id','psmid'], required=False)
        # Crux/Percolator pode preservar a origem do espectro em uma coluna file.
        # Usamos essa coluna antes do PSMId porque PSMId pode começar simplesmente
        # por "target_...", o que NÃO é uma fração experimental.
        file_i = find_col(
            header,
            ['file','filename','spectrum file','spectrum_file','spectrumfile'],
            required=False,
        )

        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) <= max(pep_i, q_i):
                continue
            pep = normalize_peptide(fields[pep_i])
            q = to_float(fields[q_i])
            if not pep or q is None:
                continue

            st = stats[pep]
            st['n'] += 1
            if st['best_q'] is None or q < st['best_q']:
                st['best_q'] = q

            frac = 'NA'
            if file_i is not None and file_i < len(fields):
                frac = normalize_fraction_source(fields[file_i], fractions)
            if frac == 'NA' and id_i is not None and id_i < len(fields):
                # PSMId é apenas fallback e só é aceito se contiver literalmente
                # um dos nomes de fração configurados.
                frac = normalize_fraction_source(fields[id_i], fractions)
            if frac != 'NA':
                st['fractions'].add(frac)
    return stats

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('testability')
    ap.add_argument('peptides')
    ap.add_argument('psms')
    ap.add_argument('translated_fasta')
    ap.add_argument('bed')
    ap.add_argument('evidence_output')
    ap.add_argument('peptides_output')
    ap.add_argument('--fractions', default='')
    args = ap.parse_args()
    fractions = [x for x in args.fractions.split(',') if x]

    seqs = read_fasta(args.translated_fasta)
    beds = read_bed(args.bed)
    psm_stats = read_psm_stats(args.psms, fractions)

    per_sorf = defaultdict(list)
    detail_rows = []
    with open(args.peptides) as f:
        header = f.readline().rstrip('\n').split('\t')
        pep_i = find_col(header, ['peptide'])
        q_i = find_col(header, ['q-value','q_value','qvalue'])
        pep_prob_i = find_col(header, ['posterior_error_prob','posterior error probability','pep'], required=False)
        prot_i = find_col(header, ['proteinIds','protein_ids','proteinids','proteins'])
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields) <= max(pep_i, q_i, prot_i):
                continue
            rawpep = fields[pep_i]
            pep = normalize_peptide(rawpep)
            q = to_float(fields[q_i])
            if not pep or q is None or q > Q_EXPLORATORY:
                continue
            pep_prob = to_float(fields[pep_prob_i]) if pep_prob_i is not None and pep_prob_i < len(fields) else None
            proteins = split_proteins(fields, prot_i, len(header))
            sorfs, canonical, specificity = protein_class(proteins)
            if not sorfs:
                continue
            ps = psm_stats.get(pep, {'best_q': None, 'n': 0, 'fractions': set()})
            for sid in sorfs:
                rec = {
                    'sorf_id': sid,
                    'peptide_sequence': pep,
                    'modified_peptide': rawpep,
                    'peptide_qvalue': q,
                    'peptide_pep': pep_prob,
                    'specificity': specificity,
                    'protein_ids': ';'.join(proteins),
                    'fractions': ';'.join(sorted(ps['fractions'])) if ps['fractions'] else 'NA',
                    'best_psm_qvalue': ps['best_q'],
                    'n_psms': ps['n'],
                }
                seq = seqs.get(sid, '')
                status, aa_s, aa_e = peptide_position(seq, pep) if seq else ('sorf_sequence_missing', None, None)
                rec['mapping_status'] = status
                rec['peptide_aa_start_1based'] = aa_s
                rec['peptide_aa_end_1based'] = aa_e
                bed = beds.get(sid)
                gs, ge = genomic_peptide_coords(bed, aa_s, aa_e) if bed else (None, None)
                rec['peptide_genomic_start_1based'] = gs
                rec['peptide_genomic_end_1based'] = ge
                per_sorf[sid].append(rec)
                detail_rows.append(rec)

    detail_fields = [
        'sorf_id','peptide_sequence','modified_peptide','peptide_qvalue','peptide_pep',
        'specificity','protein_ids','fractions','best_psm_qvalue','n_psms',
        'mapping_status','peptide_aa_start_1based','peptide_aa_end_1based',
        'peptide_genomic_start_1based','peptide_genomic_end_1based'
    ]
    with open(args.peptides_output, 'w', newline='') as out:
        w = csv.DictWriter(out, delimiter='\t', fieldnames=detail_fields, lineterminator='\n')
        w.writeheader()
        for r in sorted(detail_rows, key=lambda x: (x['sorf_id'], x['peptide_qvalue'], x['peptide_sequence'])):
            w.writerow({k: ('NA' if r.get(k) is None else r.get(k)) for k in detail_fields})

    with open(args.testability, newline='') as fh:
        test_reader = csv.DictReader(fh, delimiter='\t')
        test_rows = list(test_reader)

    ev_fields = [
        'sorf_id','aa_length','ms_testable','n_testable_peptides','ms_evidence_class',
        'ms_confidence','ms_specificity','best_ms_peptide_sequence','best_ms_peptide_modified',
        'best_ms_peptide_qvalue','best_ms_peptide_pep','best_ms_psm_qvalue','ms_cutoff_met',
        'ms_fractions','peptide_mapping_status','peptide_aa_start_1based','peptide_aa_end_1based',
        'peptide_genomic_start_1based','peptide_genomic_end_1based',
        'n_unique_peptides_q01','n_unique_peptides_q05','n_shared_sorf_peptides_q01',
        'n_shared_sorf_peptides_q05','n_shared_canonical_peptides_q01','n_shared_canonical_peptides_q05'
    ]
    counts = defaultdict(int)
    with open(args.evidence_output, 'w', newline='') as out:
        w = csv.DictWriter(out, delimiter='\t', fieldnames=ev_fields, lineterminator='\n')
        w.writeheader()
        for t in test_rows:
            sid = t['sorf_id']
            testable = truthy(t.get('testable', t.get('ms_testable','no')))
            recs = per_sorf.get(sid, [])
            best = min(recs, key=lambda r: (class_rank(r), r['peptide_qvalue'], r['peptide_sequence'])) if recs else None
            cls = evidence_class(best)
            if cls is None:
                cls = 'no_ms_evidence' if testable else 'not_testable'
            counts[cls] += 1
            row = {
                'sorf_id': sid,
                'aa_length': t.get('aa_length', len(seqs.get(sid,''))),
                'ms_testable': 'yes' if testable else 'no',
                'n_testable_peptides': t.get('n_testable_peptides','0'),
                'ms_evidence_class': cls,
                'ms_confidence': confidence(best['peptide_qvalue']) if best else ('none' if testable else 'not_testable'),
                'ms_specificity': best['specificity'] if best else 'none',
                'best_ms_peptide_sequence': best['peptide_sequence'] if best else 'NA',
                'best_ms_peptide_modified': best['modified_peptide'] if best else 'NA',
                'best_ms_peptide_qvalue': best['peptide_qvalue'] if best else 'NA',
                'best_ms_peptide_pep': best['peptide_pep'] if best and best['peptide_pep'] is not None else 'NA',
                'best_ms_psm_qvalue': best['best_psm_qvalue'] if best and best['best_psm_qvalue'] is not None else 'NA',
                'ms_cutoff_met': cutoff(best['peptide_qvalue']) if best else 'none',
                'ms_fractions': best['fractions'] if best else 'NA',
                'peptide_mapping_status': best['mapping_status'] if best else 'NA',
                'peptide_aa_start_1based': best['peptide_aa_start_1based'] if best and best['peptide_aa_start_1based'] is not None else 'NA',
                'peptide_aa_end_1based': best['peptide_aa_end_1based'] if best and best['peptide_aa_end_1based'] is not None else 'NA',
                'peptide_genomic_start_1based': best['peptide_genomic_start_1based'] if best and best['peptide_genomic_start_1based'] is not None else 'NA',
                'peptide_genomic_end_1based': best['peptide_genomic_end_1based'] if best and best['peptide_genomic_end_1based'] is not None else 'NA',
                'n_unique_peptides_q01': sum(r['specificity']=='unique_sorf' and r['peptide_qvalue']<=.01 for r in recs),
                'n_unique_peptides_q05': sum(r['specificity']=='unique_sorf' and r['peptide_qvalue']<=.05 for r in recs),
                'n_shared_sorf_peptides_q01': sum(r['specificity']=='shared_sorfs' and r['peptide_qvalue']<=.01 for r in recs),
                'n_shared_sorf_peptides_q05': sum(r['specificity']=='shared_sorfs' and r['peptide_qvalue']<=.05 for r in recs),
                'n_shared_canonical_peptides_q01': sum(r['specificity']=='shared_with_canonical' and r['peptide_qvalue']<=.01 for r in recs),
                'n_shared_canonical_peptides_q05': sum(r['specificity']=='shared_with_canonical' and r['peptide_qvalue']<=.05 for r in recs),
            }
            w.writerow(row)

    print('Classes de evidencia MS:')
    for k in ['rigorous_unique','rigorous_shared_sorf','exploratory_unique','exploratory_shared_sorf','shared_with_canonical','no_ms_evidence','not_testable']:
        print(f'  {k}: {counts[k]}')
    print(f'Peptideos sORF com q<=0.05: {len(detail_rows)}')
    print(f'Saidas: {args.evidence_output}; {args.peptides_output}')

if __name__ == '__main__':
    main()
