import os
import math
from snakemake.exceptions import WorkflowError

configfile: "config.yaml"

# Listas de bibliotecas a partir do config
BIOTIC_SAMPLES = config["rnaseq"]["biotic"]
ABIOTIC_SAMPLES = config["rnaseq"]["abiotic"]
ALL_SAMPLES = BIOTIC_SAMPLES + ABIOTIC_SAMPLES
ENABLE_MS = config.get("enable_ms", False)

if ENABLE_MS:
    MS_FRACTIONS = config.get("ms_fractions", [])

    if not MS_FRACTIONS:
        raise WorkflowError(
            'enable_ms: true, mas "ms_fractions" nao foi configurado.'
        )

    if not config.get("ms_raw_files"):
        raise WorkflowError(
            'enable_ms: true, mas "ms_raw_files" nao foi configurado.'
        )
else:
    MS_FRACTIONS = []

ANALYSIS_SCOPE = config.get("analysis_scope", "lncrna")

if ANALYSIS_SCOPE not in {"lncrna", "genome"}:
    raise WorkflowError(
        f'analysis_scope invalido: "{ANALYSIS_SCOPE}". '
        'Use "lncrna" ou "genome".'
    )


def validate_required_references():
    """Falha cedo, com mensagem legivel, quando referencias obrigatorias faltam."""
    required = [
        ("genome_fasta", "genoma FASTA"),
        ("annotation_gff", "anotacao GFF/GFF3"),
    ]

    if ENABLE_MS:
        required.append(
            ("proteome_fasta", "proteoma FASTA")
        )

    missing = []

    for key, label in required:
        path = config.get(key)

        if not path:
            missing.append((key, label, "<nao configurado>"))
        elif not os.path.isfile(path):
            missing.append((key, label, path))

    if missing:
        details = "\n".join(
            f"  - {label} [{key}]: {path}"
            for key, label, path in missing
        )

        raise WorkflowError(
            "\nArquivos de referencia obrigatorios nao encontrados:\n"
            f"{details}\n\n"
            "Adicione/corrija esses caminhos no config.yaml.\n"
            "Para validar apenas a estrutura de um clone limpo, execute:\n"
            "  bash tests/run_smoke_test.sh\n"
        )


validate_required_references()

# ==========================================
# genomeSAindexNbases calculado dinamicamente
# ==========================================
# O default do STAR (14) so e adequado para genomas grandes (tipo humano).
# Para generalizar entre especies com genomas de tamanhos muito diferentes,
# calculamos o valor recomendado pela formula do proprio STAR:
#   min(14, log2(tamanho_genoma)/2 - 1)
# O genome_fasta e um input externo (fornecido pelo usuario via config),
# entao ja existe em disco no momento em que o Snakefile e parseado --
# por isso e seguro ler o arquivo aqui fora de qualquer regra.
def compute_genome_sa_index_nbases(fasta_path):
    total_len = 0
    with open(fasta_path) as f:
        for line in f:
            if not line.startswith(">"):
                total_len += len(line.strip())
    if total_len == 0:
        return 11  # fallback conservador, nao deveria acontecer
    return min(14, int(math.log2(total_len) / 2 - 1))

GENOME_SA_INDEX_NBASES = compute_genome_sa_index_nbases(config["genome_fasta"])
SJDB_OVERHANG = config["read_length"] - 1

# ==========================================
# REGRA ALVO (TARGET)
# ==========================================
if ENABLE_MS:
    FINAL_TARGET = "results/08_final/sorfs_final_report.tsv"
else:
    FINAL_TARGET = "results/06_results/sorfs_rnaseq_report.tsv"
FINAL_TARGETS_V2 = [
    "results/08_final/sorfs_final.tsv",
    "results/08_final/sorfs_final_full.tsv",
]
if ENABLE_MS:
    FINAL_TARGETS_V2.extend([
        "results/08_final/ms_peptides.tsv",
        "results/08_final/rigorous_unique.tsv",
        "results/08_final/exploratory_unique.tsv",
    ])

rule all:
    input:
        FINAL_TARGETS_V2
rule validate_reference_v2:
    input:
        fasta=config["genome_fasta"],
        gff=config["annotation_gff"]
    output:
        ok="results/00_reference/reference_validation.ok"
    params:
        expected=config.get("expected_assembly", ""),
        proteome=(config.get("proteome_fasta", "") if ENABLE_MS else "")
    shell:
        r"""
        python3 scripts/validate_reference.py \
            --fasta {input.fasta} \
            --gff {input.gff} \
            --proteome "{params.proteome}" \
            --expected-assembly "{params.expected}" \
            --output {output.ok}
        """

rule split_genome:
    input:
        fasta=config["genome_fasta"],
        validation=ancient(rules.validate_reference_v2.output.ok)
    output:
        fasta="results/00_reference/split_no_N/genome_split_no_N.fa",
        mapping="results/00_reference/split_no_N/coordinate_mapping.tsv"
    conda:
        "envs/bioinfo.yaml"
    params:
        out_dir="results/00_reference/split_no_N"
    shell:
        "python3 scripts/split_genome_by_gaps.py {input.fasta} {params.out_dir}"

rule revcomp_genome:
    input:
        fasta=rules.split_genome.output.fasta
    output:
        revcomp="results/00_reference/split_no_N/genome_split_no_N_revcomp.fa"
    shell:
        "python3 scripts/generate_revcomp_fasta.py {input.fasta} {output.revcomp}"

# ==========================================
# MODULO 2: PREDICAO E FILTRAGEM
# ==========================================
rule validate_mipepid_environment_v2:
    output:
        ok="results/00_reference/mipepid_environment_sklearn_0.19.1.ok"
    conda: "envs/mipepid.yaml"
    shell:
        r"""
        python3 scripts/check_mipepid_environment.py
        mkdir -p results/00_reference
        printf 'scikit-learn\t0.19.1\n' > {output.ok}
        """

rule run_mipepid_sense:
    input:
        fasta=rules.split_genome.output.fasta,
        envcheck=rules.validate_mipepid_environment_v2.output.ok,
    output:
        csv="results/01_prediction/mipepid/mipepid_sense.csv"
    conda: "envs/mipepid.yaml"
    shell:
        # ATENCAO 1: mipepid.py NAO usa flags -i/-o, e posicional puro
        # (sys.argv[1] = input, sys.argv[2] = output).
        # ATENCAO 2: internamente, ML.py carrega o modelo via caminho
        # relativo ("./src/model/model.pkl"), relativo ao DIRETORIO DE
        # TRABALHO no momento da execucao -- nao ao local do script. Por
        # isso e obrigatorio dar "cd" para tools/MiPepid/ antes de rodar;
        # sem isso o script procura o modelo a partir da raiz do projeto
        # e falha com FileNotFoundError. Os caminhos de entrada/saida
        # precisam virar absolutos ANTES do cd, senao quebram depois.
        """
        python3 scripts/check_mipepid_environment.py
        IN_ABS=$(readlink -f {input.fasta})
        OUT_ABS=$(readlink -f {output.csv})
        cd tools/MiPepid
        python3 src/mipepid.py "$IN_ABS" "$OUT_ABS"
        """

rule run_mipepid_revcomp:
    input:
        fasta=rules.revcomp_genome.output.revcomp,
        envcheck=rules.validate_mipepid_environment_v2.output.ok,
    output:
        csv="results/01_prediction/mipepid/mipepid_revcomp.csv"
    conda: "envs/mipepid.yaml"
    shell:
        """
        python3 scripts/check_mipepid_environment.py
        IN_ABS=$(readlink -f {input.fasta})
        OUT_ABS=$(readlink -f {output.csv})
        cd tools/MiPepid
        python3 src/mipepid.py "$IN_ABS" "$OUT_ABS"
        """

rule convert_mipepid_coords:
    input:
        sense=rules.run_mipepid_sense.output.csv,
        revcomp=rules.run_mipepid_revcomp.output.csv,
        mapping=rules.split_genome.output.mapping
    output:
        bed="results/02_coordinates/mipepid_genomic.bed"
    shell:
        """
        python3 scripts/convert_mipepid_coords.py \
            --sense-csv {input.sense} \
            --revcomp-csv {input.revcomp} \
            --mapping {input.mapping} \
            --output {output.bed}
        """

rule filter_sorfs_length:
    input:
        bed=rules.convert_mipepid_coords.output.bed
    output:
        bed="results/03_consensus/mipepid_filtered_length.bed"
    params:
        min_aa=config["min_aa_length"],
        max_aa=config["max_aa_length"]
    shell:
        """
        python3 scripts/filter_sorfs_by_length.py {input.bed} {output.bed} \
            --min-aa {params.min_aa} --max-aa {params.max_aa} \
            --classification coding
        """

rule select_analysis_scope:
    input:
        bed=rules.filter_sorfs_length.output.bed,
        gff=config["annotation_gff"]
    output:
        bed="results/03_consensus/sorfs_candidates.bed"
    conda: "envs/bioinfo.yaml"
    params:
        scope=ANALYSIS_SCOPE,
        temp_gff=temp("results/03_consensus/temp_lncrna.gff3")
    shell:
        """
        if [ "{params.scope}" = "lncrna" ]; then
            echo "Analysis scope: lncRNA"

            awk -F'\t' '
                $0 !~ /^#/ && (
                    $3 == "lnc_RNA" ||
                    $3 == "lncRNA" ||
                    $9 ~ /(^|;)gene_biotype=lncRNA(;|$)/ ||
                    $9 ~ /(^|;)transcript_biotype=lncRNA(;|$)/
                )
            ' {input.gff} > {params.temp_gff}

            bedtools intersect                 -a {input.bed}                 -b {params.temp_gff}                 -s -wa -u                 > {output.bed}

        elif [ "{params.scope}" = "genome" ]; then
            echo "Analysis scope: genome-wide"

            cp {input.bed} {output.bed}

        else
            echo "ERRO: analysis_scope invalido: {params.scope}" >&2
            exit 1
        fi

        rm -f {params.temp_gff}
        """
rule annotate_genomic_context:
    input:
        bed=rules.select_analysis_scope.output.bed,
        gff=config["annotation_gff"]
    output:
        tsv="results/03_consensus/sorfs_genomic_context.tsv"
    conda:
        "envs/bioinfo.yaml"
    shell:
        """
        python3 scripts/annotate_genomic_context.py \
            --bed {input.bed} \
            --gff {input.gff} \
            --output {output.tsv}
        """
# ==========================================
# MODULO 3: TRANSCRIPTOMICA
# ==========================================
rule star_index:
    input:
        fasta=config["genome_fasta"],
        gff=config["annotation_gff"],
        validation=ancient(rules.validate_reference_v2.output.ok)
    output:
        directory("results/00_reference/star_index")
    conda: "envs/bioinfo.yaml"
    params:
        sa_index=GENOME_SA_INDEX_NBASES,
        overhang=SJDB_OVERHANG,
        threads=config.get("threads", 4)
    shell:
        """
        mkdir -p {output}
        STAR --runMode genomeGenerate --genomeDir {output} \
             --genomeFastaFiles {input.fasta} --sjdbGTFfile {input.gff} \
             --sjdbGTFtagExonParentTranscript Parent \
             --sjdbGTFtagExonParentGene gene \
             --sjdbOverhang {params.overhang} \
             --genomeSAindexNbases {params.sa_index} \
             --runThreadN {params.threads}
        """

rule download_and_align_rnaseq:
    input:
        index=rules.star_index.output
    output:
        bam="results/04_rnaseq/alignment/{sample}_Aligned.sortedByCoord.out.bam",
        # marcador de layout (paired/single), escrito na fonte da verdade
        # (aqui, onde sabemos com certeza o que foi baixado) -- consumido
        # depois pela regra featurecounts_single_sample para decidir se
        # usa -p --countReadPairs ou nao.
        layout="results/04_rnaseq/alignment/{sample}.layout"
    conda: "envs/bioinfo.yaml"
    resources:
        # limita a 1 download simultaneo, independente de --cores. O
        # sra-tools/fasterq-dump pode falhar com "Failed to call external
        # services" quando varias instancias tentam resolver/baixar ao
        # mesmo tempo (contencao no servico de resolucao do NCBI) --
        # serializar so essa etapa evita o problema sem sacrificar
        # paralelismo nas demais regras (STAR, MiPepid, etc. continuam
        # livres para rodar em paralelo normalmente).
        sra_download=1
    threads: config.get("threads", 4)
    params:
        prefix="results/04_rnaseq/alignment/{sample}_",
        fastq_dir="results/04_rnaseq/fastq/",
        sra_cache_dir=config["sra_cache_dir"],
        cleanup_sra=config["cleanup_sra"]
    shell:
        """
        # Passo 1: prefetch primeiro, SEMPRE. O fasterq-dump sozinho tenta
        # negociar streaming remoto direto contra o servidor, caminho de
        # codigo que se mostrou instavel (erro generico "Failed to call
        # external services" mesmo com rede/DNS/config OK). O prefetch usa
        # um caminho mais robusto para buscar o .sra e cacheia localmente;
        # depois disso, o fasterq-dump so processa o arquivo already-local,
        # que e trivial e confiavel. Essa e a mesma sequencia usada com
        # sucesso na configuracao manual original do pipeline -- nunca
        # rodamos fasterq-dump sozinho, sempre precedido de prefetch.
        prefetch {wildcards.sample} -O {params.sra_cache_dir}

        # split-3 (default do fasterq-dump), segundo a documentacao oficial:
        #   - spots com 2 reads (paired-end) -> SAMPLE_1.fastq + SAMPLE_2.fastq
        #   - reads sem par (single-end)      -> SAMPLE.fastq (SEM sufixo)
        # Deteccao automatica: roda o download, depois checa qual dos dois
        # padroes de arquivo foi realmente gerado, e monta o comando do
        # STAR de acordo -- evita ter que declarar de antemao, no config,
        # se cada biblioteca e paired ou single, e funciona mesmo com
        # datasets mistos.
        # NOTA: fasterq-dump nao suporta -X/-N (confirmado pela doc oficial
        # do sra-tools) -- baixa sempre o accession completo, sem opcao de
        # subsample nativo.
        fasterq-dump {params.sra_cache_dir}/{wildcards.sample}/{wildcards.sample}.sra \
            -O {params.fastq_dir}

        R1={params.fastq_dir}{wildcards.sample}_1.fastq
        R2={params.fastq_dir}{wildcards.sample}_2.fastq
        SE={params.fastq_dir}{wildcards.sample}.fastq

        if [ -f "$R2" ]; then
            echo "Biblioteca {wildcards.sample}: paired-end detectado."
            echo "paired" > {output.layout}
            STAR --genomeDir {input.index} \
                 --readFilesIn "$R1" "$R2" \
                 --outFileNamePrefix {params.prefix} \
                 --outSAMtype BAM SortedByCoordinate \
                 --twopassMode Basic \
                 --runThreadN {threads}
        elif [ -f "$SE" ]; then
            echo "Biblioteca {wildcards.sample}: single-end detectado."
            echo "single" > {output.layout}
            STAR --genomeDir {input.index} \
                 --readFilesIn "$SE" \
                 --outFileNamePrefix {params.prefix} \
                 --outSAMtype BAM SortedByCoordinate \
                 --twopassMode Basic \
                 --runThreadN {threads}
        else
            echo "ERRO: nenhum FASTQ reconhecido para {wildcards.sample} (nem paired, nem single-end)." >&2
            exit 1
        fi

        rm -f "$R1" "$R2" "$SE"

        if [ "{params.cleanup_sra}" = "True" ]; then
            rm -f "{params.sra_cache_dir}/{wildcards.sample}/{wildcards.sample}.sra"
            rmdir "{params.sra_cache_dir}/{wildcards.sample}" 2>/dev/null || true
        fi
        """

rule bed_to_saf:
    input:
        bed=rules.select_analysis_scope.output.bed
    output:
        saf="results/05_quantification/sorfs.saf"
    shell:
        "python3 scripts/bed_to_saf.py {input.bed} {output.saf}"

rule featurecounts_sample:
    input:
        bam="results/04_rnaseq/alignment/{sample}_Aligned.sortedByCoord.out.bam",
        layout="results/04_rnaseq/alignment/{sample}.layout",
        saf=rules.bed_to_saf.output.saf
    output:
        counts="results/05_quantification/per_sample/{sample}_counts.txt"
    conda:
        "envs/bioinfo.yaml"
    params:
        threads=config.get("threads", 4),
        strandedness=config["featurecounts_strandedness"],
        overlap_flags="-O --fraction" if ANALYSIS_SCOPE == "genome" else "-O"
    shell:
        """
        LAYOUT=$(cat {input.layout})

        if [ "$LAYOUT" = "paired" ]; then
            PFLAG="-p --countReadPairs"
        else
            PFLAG=""
        fi

        # strandedness:
        # 0 = unstranded
        # 1 = stranded
        # 2 = reversely stranded
        #
        # genome:
        #   -O --fraction
        #   reads sobrepostos a multiplas sORFs sao divididos entre elas.
        #
        # lncrna:
        #   -O
        #   preserva o comportamento historico do pipeline.
        featureCounts \
            -F SAF \
            -a {input.saf} \
            -o {output.counts} \
            -s {params.strandedness} \
            {params.overlap_flags} \
            $PFLAG \
            -T {params.threads} \
            {input.bam}
        """

rule featurecounts_biotic:
    input:
        counts=expand("results/05_quantification/per_sample/{sample}_counts.txt", sample=BIOTIC_SAMPLES)
    output:
        counts="results/05_quantification/biotic_counts.txt"
    params:
        entries=lambda wc, input: [f"{s}:{f}" for s, f in zip(BIOTIC_SAMPLES, input.counts)]
    shell:
        "python3 scripts/merge_counts.py {output.counts} {params.entries}"

rule featurecounts_abiotic:
    input:
        counts=expand("results/05_quantification/per_sample/{sample}_counts.txt", sample=ABIOTIC_SAMPLES)
    output:
        counts="results/05_quantification/abiotic_counts.txt"
    params:
        entries=lambda wc, input: [f"{s}:{f}" for s, f in zip(ABIOTIC_SAMPLES, input.counts)]
    shell:
        "python3 scripts/merge_counts.py {output.counts} {params.entries}"

rule compute_tpm_biotic:
    input:
        counts=rules.featurecounts_biotic.output.counts
    output:
        tsv="results/05_quantification/biotic_tpm_filtered.tsv"
    params:
        tpm=config["tpm_threshold"],
        libs=config["min_libraries"]
    shell:
        "python3 scripts/compute_tpm_and_filter_streaming.py {input.counts} {output.tsv} "
        "--tpm-threshold {params.tpm} --min-libraries {params.libs}"

rule compute_tpm_abiotic:
    input:
        counts=rules.featurecounts_abiotic.output.counts
    output:
        tsv="results/05_quantification/abiotic_tpm_filtered.tsv"
    params:
        tpm=config["tpm_threshold"],
        libs=config["min_libraries"]
    shell:
        "python3 scripts/compute_tpm_and_filter_streaming.py {input.counts} {output.tsv} "
        "--tpm-threshold {params.tpm} --min-libraries {params.libs}"

rule combine_rnaseq_support:
    input:
        biotic=rules.compute_tpm_biotic.output.tsv,
        abiotic=rules.compute_tpm_abiotic.output.tsv
    output:
        report="results/06_results/sorfs_rnaseq_support.tsv"
    params:
        tpm=config["tpm_threshold"]
    shell:
        "python3 scripts/combine_rnaseq_support.py {input.biotic} {input.abiotic} {output.report} "
        "--tpm-threshold {params.tpm}"

rule translate_sorfs:
    input:
        report=rules.combine_rnaseq_support.output.report,
        # usa o BED de candidatos definido pelo analysis_scope,
        # nao o BED bruto de convert_mipepid_coords -- os sorf_id sao os
        # mesmos, entao o resultado e identico, mas ler 55 mil linhas em
        # vez de 12,7 milhoes evita trabalho desnecessario.
        bed=rules.select_analysis_scope.output.bed,
        fasta=config["genome_fasta"]
    output:
        faa="results/07_ms_validation/sorfs_translated.faa"
    conda: "envs/bioinfo.yaml"
    shell:
        "python3 scripts/translate_validated_sorfs.py {input.report} {input.bed} {input.fasta} {output.faa}"

rule assess_ms_testability:
    input:
        faa="results/07_ms_validation/sorfs_translated.faa"
    output:
        tsv="results/07_ms_validation/sorfs_ms_testability.tsv"
    conda:
        "envs/bioinfo.yaml"
    shell:
        """
        python3 scripts/assess_ms_testability.py \
            {input.faa} \
            {output.tsv}
        """
rule build_target_db:
    input:
        sorfs=rules.translate_sorfs.output.faa,
        canonical=lambda wc: config["proteome_fasta"]
    output:
        db="results/07_ms_validation/target_database.fasta",
        report="results/07_ms_validation/collision_report.tsv"
    shell:
        # Gera so o banco ALVO (sORF_ + CANONICAL_), sem decoys -- o Comet
        # gera os decoys internamente (decoy_search=1), evitando reinventar
        # a geracao de decoy e mantendo consistencia com o decoy_prefix
        # usado depois no crux make-pin.
        "python3 scripts/build_target_database.py {input.sorfs} {input.canonical} {output.db} {output.report}"

rule generate_comet_params:
    input:
        db=rules.build_target_db.output.db
    output:
        params="results/07_ms_validation/comet.params"
    conda:
        "envs/ms.yaml"
    shell:
        """
        DB_ABS=$(readlink -f "{input.db}")
        mkdir -p results/07_ms_validation
        cd results/07_ms_validation

        # Remove arquivos de uma tentativa anterior.
        rm -f comet.params.new comet.params

        # Gera o template correspondente a versao instalada do Comet.
        comet.exe -p

        # Diferentes versoes do Comet podem usar nomes diferentes.
        if [ -f comet.params.new ]; then
            mv comet.params.new comet.params
        elif [ ! -f comet.params ]; then
            echo "ERRO: Comet nao gerou comet.params.new nem comet.params" >&2
            exit 1
        fi

        sed -i "s|^database_name = .*|database_name = $DB_ABS|" comet.params
        sed -i "s|^decoy_search = 0.*|decoy_search = 1                       # decoy nativo, gerado pelo pipeline|" comet.params
        sed -i "s|^clip_nterm_methionine = 0.*|clip_nterm_methionine = 1              # considera perda de Met N-terminal|" comet.params

		# Dados Orbitrap Fusion high-low:
		# MS1 no Orbitrap (FTMS) e MS2 no ion trap (ITMS).
		sed -i "s|^fragment_bin_tol = .*|fragment_bin_tol = 1.0005|" comet.params
		sed -i "s|^fragment_bin_offset = .*|fragment_bin_offset = 0.4|" comet.params
		sed -i "s|^theoretical_fragment_ions = .*|theoretical_fragment_ions = 1|" comet.params
		# Verificacoes para evitar que um sed que nao encontrou o parametro
        # passe silenciosamente.
        grep -q "^database_name = $DB_ABS" comet.params
        grep -q "^decoy_search = 1" comet.params
        grep -q "^clip_nterm_methionine = 1" comet.params
		grep -q "^fragment_bin_tol = 1.0005" comet.params
		grep -q "^fragment_bin_offset = 0.4" comet.params
		grep -q "^theoretical_fragment_ions = 1" comet.params
        """

rule convert_raw_to_mzml:
    input:
        raw=lambda wc: config["ms_raw_files"][wc.frac]
    output:
        mzml="results/07_ms_validation/mzml/{frac}.mzML"
    conda: "envs/ms.yaml"  # precisa do mono instalado no sistema (fora do conda)
    shell:
        """
        TMPDIR="results/07_ms_validation/mzml/.tmp_{wildcards.frac}"
        mkdir -p "$TMPDIR"

        mono tools/ThermoRawFileParser/ThermoRawFileParser.exe \
            -i={input.raw} \
            -o="$TMPDIR" \
            -f=2

        GENERATED="$TMPDIR/$(basename "{input.raw}" .raw).mzML"

        if [ ! -f "$GENERATED" ]; then
            echo "ERRO: ThermoRawFileParser não gerou o arquivo esperado:" >&2
            echo "$GENERATED" >&2
            exit 1
        fi

        mv "$GENERATED" "{output.mzml}"
        rmdir "$TMPDIR"
        """
rule comet_search:
    input:
        mzml="results/07_ms_validation/mzml/{frac}.mzML",
        params_file=rules.generate_comet_params.output.params
    output:
        pepxml="results/07_ms_validation/mzml/{frac}.pep.xml"
    conda:
        "envs/ms.yaml"
    shell:
        "comet.exe -P{input.params_file} {input.mzml}"

rule make_pin:
    input:
        pepxmls=expand(
            "results/07_ms_validation/mzml/{frac}.pep.xml",
            frac=MS_FRACTIONS
        )
    output:
        pin="results/07_ms_validation/percolator/make-pin.pin"
    conda: "envs/ms.yaml"
    params:
        outdir="results/07_ms_validation/percolator"
    shell:
        "crux make-pin --overwrite T --decoy-prefix DECOY_ "
        "--output-dir {params.outdir} {input.pepxmls}"

rule run_percolator:
    input:
        pin=rules.make_pin.output.pin
    output:
        targets="results/07_ms_validation/percolator/percolator.target.peptides.txt",
        psms="results/07_ms_validation/percolator/percolator.target.psms.txt"
    conda: "envs/ms.yaml"
    params:
        outdir="results/07_ms_validation/percolator"
    shell:
        "crux percolator --overwrite T --decoy-prefix DECOY_ "
        "--output-dir {params.outdir} {input.pin}"

# >>> PIPELINE_REVISION_V2 >>>
# Relatorios finais v2. O produto principal e sempre sorfs_final.tsv.
# Com MS habilitado, o workflow tambem exporta a tabela peptidica completa e
# os subconjuntos unique rigoroso/exploratorio.

if ENABLE_MS:
    rule summarize_ms_evidence_v2:
        input:
            testability="results/07_ms_validation/sorfs_ms_testability.tsv",
            peptides="results/07_ms_validation/percolator/percolator.target.peptides.txt",
            psms="results/07_ms_validation/percolator/percolator.target.psms.txt",
            translated="results/07_ms_validation/sorfs_translated.faa",
            bed="results/03_consensus/sorfs_candidates.bed"
        output:
            evidence="results/07_ms_validation/sorfs_ms_evidence_v2.tsv",
            peptides="results/08_final/ms_peptides.tsv"
        params:
            fractions=",".join(config.get("ms_fractions", []))
        shell:
            r"""
            mkdir -p results/08_final
            python3 scripts/summarize_ms_evidence.py \
                {input.testability} {input.peptides} {input.psms} \
                {input.translated} {input.bed} \
                {output.evidence} {output.peptides} \
                --fractions "{params.fractions}"
            """

    rule build_final_report_v2:
        input:
            rnaseq="results/06_results/sorfs_rnaseq_support.tsv",
            context="results/03_consensus/sorfs_genomic_context.tsv",
            bed="results/03_consensus/sorfs_candidates.bed",
            translated="results/07_ms_validation/sorfs_translated.faa",
            ms="results/07_ms_validation/sorfs_ms_evidence_v2.tsv"
        output:
            main="results/08_final/sorfs_final.tsv",
            full="results/08_final/sorfs_final_full.tsv"
        shell:
            r"""
            mkdir -p results/08_final
            python3 scripts/build_final_report.py \
                --rnaseq {input.rnaseq} --context {input.context} \
                --bed {input.bed} --translated {input.translated} \
                --ms-evidence {input.ms} \
                --main-output {output.main} --full-output {output.full}
            """

    rule export_ms_priority_sets_v2:
        input:
            main=rules.build_final_report_v2.output.main
        output:
            rigorous="results/08_final/rigorous_unique.tsv",
            exploratory="results/08_final/exploratory_unique.tsv"
        shell:
            r"""
            python3 scripts/export_ms_priority_sets.py \
                {input.main} {output.rigorous} {output.exploratory}
            """
else:
    rule translate_sorfs_for_final_v2:
        input:
            report="results/06_results/sorfs_rnaseq_support.tsv",
            bed="results/03_consensus/sorfs_candidates.bed",
            fasta=config["genome_fasta"]
        output:
            faa="results/06_results/sorfs_translated.faa"
        conda: "envs/bioinfo.yaml"
        shell:
            "python3 scripts/translate_validated_sorfs.py {input.report} {input.bed} {input.fasta} {output.faa}"

    rule build_final_report_v2:
        input:
            rnaseq="results/06_results/sorfs_rnaseq_support.tsv",
            context="results/03_consensus/sorfs_genomic_context.tsv",
            bed="results/03_consensus/sorfs_candidates.bed",
            translated="results/06_results/sorfs_translated.faa"
        output:
            main="results/08_final/sorfs_final.tsv",
            full="results/08_final/sorfs_final_full.tsv"
        shell:
            r"""
            mkdir -p results/08_final
            python3 scripts/build_final_report.py \
                --rnaseq {input.rnaseq} --context {input.context} \
                --bed {input.bed} --translated {input.translated} \
                --main-output {output.main} --full-output {output.full}
            """

# <<< PIPELINE_REVISION_V2 <<<
