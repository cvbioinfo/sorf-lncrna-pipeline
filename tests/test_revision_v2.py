#!/usr/bin/env python3
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / 'scripts'
PY = sys.executable


def write(p, text):
    p.write_text(text)


def read_tsv(p):
    with open(p, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def main():
    with tempfile.TemporaryDirectory() as td:
        t = Path(td)
        # Reference validation.
        write(t/'g.fa', '>chr1\n' + 'A'*500 + '\n')
        write(t/'a.gff3', '##gff-version 3\n##genome-build TEST_ASM\nchr1\tx\tgene\t10\t100\t.\t+\t.\tID=g1\n')
        subprocess.run([PY, str(S/'validate_reference.py'), '--fasta', str(t/'g.fa'), '--gff', str(t/'a.gff3'),
                        '--expected-assembly', 'TEST_ASM', '--output', str(t/'ok.txt')], check=True)

        write(t/'b.tsv', 'sorf_id\tlength_nt\tTPM_A\tTPM_B\tTPM_C\ns1\t30\t2\t2\t2\ns2\t30\t1\t1\t1\n')
        write(t/'a.tsv', 'sorf_id\tlength_nt\tTPM_D\tTPM_E\tTPM_F\ns1\t30\t3\t3\t3\ns3\t30\t1\t2\t4\n')
        subprocess.run([PY, str(S/'combine_rnaseq_support.py'), str(t/'b.tsv'), str(t/'a.tsv'), str(t/'rna.tsv'), '--tpm-threshold','1'], check=True)
        rr = {r['sorf_id']: r for r in read_tsv(t/'rna.tsv')}
        assert rr['s1']['rnaseq_support'] == 'both'
        assert rr['s2']['n_libraries_biotic'] == '3'
        assert rr['s3']['n_libraries_abiotic'] == '3'

        write(t/'bed.tsv', 'chr1\t99\t129\ts1\t0.99\t+\tcoding\t30\tfrag1\t1\t30\nchr1\t199\t229\ts2\t0.95\t-\tcoding\t30\tfrag2\t1\t30\nchr1\t299\t329\ts3\t0.90\t+\tcoding\t30\tfrag3\t1\t30\n')
        write(t/'ctx.tsv', 'sorf_id\tgenomic_context\tsame_strand_contexts\toverlap_feature_types\toverlap_gene_ids\tantisense_overlap\tantisense_contexts\ns1\tintergenic\tNA\tNA\tNA\tno\tNA\ns2\tlncRNA\tlncRNA\tgene;lnc_RNA\tgene-lnc1\tno\tNA\ns3\tprotein_coding\tprotein_coding\tgene;mRNA\tgene-pc1\tno\tNA\n')
        write(t/'tr.fa', '>s1\nMABCDEFGH\n>s2\nMQRSTUVWX\n>s3\nMPEPTIDER\n')
        write(t/'test.tsv', 'sorf_id\taa_length\ttestable\tn_testable_peptides\ns1\t9\tyes\t2\ns2\t9\tyes\t1\ns3\t9\tno\t0\n')
        write(t/'pep.txt', 'PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\nx\t1\t0.005\t0.001\tK.ABCDE.R\tsORF_s1\nx\t1\t0.02\t0.01\tK.QRSTU.R\tsORF_s2\tCANONICAL_X\n')
        write(t/'psm.txt', 'PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\nfracao_1_scan100\t1\t0.004\t0.001\tK.ABCDE.R\tsORF_s1\nfracao_2_scan200\t1\t0.015\t0.01\tK.QRSTU.R\tsORF_s2\tCANONICAL_X\n')
        subprocess.run([PY, str(S/'summarize_ms_evidence.py'), str(t/'test.tsv'), str(t/'pep.txt'), str(t/'psm.txt'), str(t/'tr.fa'), str(t/'bed.tsv'), str(t/'ev.tsv'), str(t/'msp.tsv'), '--fractions','fracao_1,fracao_2'], check=True)
        ev = {r['sorf_id']: r for r in read_tsv(t/'ev.tsv')}
        assert ev['s1']['ms_evidence_class'] == 'rigorous_unique'
        assert ev['s1']['best_ms_peptide_sequence'] == 'ABCDE'
        assert ev['s1']['peptide_genomic_start_1based'] == '103'
        assert ev['s2']['ms_specificity'] == 'shared_with_canonical'
        assert ev['s2']['peptide_genomic_start_1based'] == '212'
        assert ev['s3']['ms_evidence_class'] == 'not_testable'

        subprocess.run([PY, str(S/'build_final_report.py'), '--rnaseq', str(t/'rna.tsv'), '--context', str(t/'ctx.tsv'), '--bed', str(t/'bed.tsv'), '--translated', str(t/'tr.fa'), '--ms-evidence', str(t/'ev.tsv'), '--main-output', str(t/'final.tsv'), '--full-output', str(t/'full.tsv')], check=True)
        final = {r['sorf_id']: r for r in read_tsv(t/'final.tsv')}
        assert len(next(iter(final.values()))) == 24
        assert final['s1']['best_ms_peptide_qvalue'] == '0.005'
        assert final['s2']['strand'] == '-'

    print('revision_v2 tests: OK')

if __name__ == '__main__':
    main()
