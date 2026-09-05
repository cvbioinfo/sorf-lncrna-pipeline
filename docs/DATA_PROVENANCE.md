# Data provenance

Este documento registra a proveniência dos dados utilizados no piloto do pipeline de identificação e validação de sORFs em lncRNAs de *Theobroma cacao*.

Os arquivos biológicos de entrada não são versionados neste repositório. A reprodução da análise depende dos identificadores e fontes registrados abaixo.

## 1. Genoma, anotação e proteoma de referência

A análise utiliza como referência:

- espécie: *Theobroma cacao*;
- cultivar de referência: Criollo B97-61/B2;
- assembly: `Criollo_cocoa_genome_V2`;
- RefSeq assembly: `GCF_000208745.1`;
- GenBank assembly: `GCA_000208745.2`.

Publicação associada:

Argout X. et al. (2017). *The cacao Criollo genome v2.0: an improved version of the genome for genetic and functional genomic studies*. BMC Genomics 18, 730.

DOI: `10.1186/s12864-017-4120-9`

No `config.yaml`, os arquivos correspondentes são definidos por:

```yaml
genome_fasta: "data/input/reference/genoma.fna"
annotation_gff: "data/input/reference/annotation.gff3"
proteome_fasta: "data/input/reference/protein.faa"
```

Genoma, anotação e proteoma devem corresponder à mesma referência/versão.

Os arquivos reais não são distribuídos com o repositório.

### Observação

O assembly usado como referência é o Criollo B97-61/B2, enquanto os datasets de RNA-seq utilizados no piloto incluem outros genótipos de *T. cacao*. Portanto, o alinhamento envolve comparação contra uma referência de genótipo diferente.

---

## 2. RNA-seq: condição biótica

O conjunto classificado pelo pipeline como `biotic` pertence ao projeto:

- BioProject: `PRJNA785999`;
- SRA Study: `SRP354707`;
- estratégia: RNA-Seq;
- layout: paired-end;
- plataforma/instrumento: HiSeq X Ten;
- primeira disponibilização registrada: 2022-01-13;
- genótipo nas amostras utilizadas: CCN51.

Foram utilizadas seis bibliotecas.

| Run | BioSample/secondary sample | Metadata original | Classificação no pipeline |
|---|---|---|---|
| `SRR17587548` | `SRS11633770` | CCN51: Control | `biotic / control` |
| `SRR17587547` | `SRS11633771` | CCN51: Control | `biotic / control` |
| `SRR17587546` | `SRS11633772` | CCN51: Control | `biotic / control` |
| `SRR17587545` | `SRS11633773` | CCN51: *Phytophthora palmivora* | `biotic / treated` |
| `SRR17587555` | `SRS11637414` | CCN51: *Phytophthora palmivora* | `biotic / treated` |
| `SRR17587554` | `SRS11637415` | CCN51: *Phytophthora palmivora* | `biotic / treated` |

Neste pipeline, `treated` representa as amostras submetidas à condição envolvendo *Phytophthora palmivora*. A classificação `biotic` é uma categoria analítica do pipeline; os labels originais permanecem registrados acima.

---

## 3. RNA-seq: condição abiótica

O conjunto classificado pelo pipeline como `abiotic` pertence ao projeto:

- BioProject/ENA Project: `PRJEB35419`;
- ENA Study: `ERP118455`;
- estratégia: RNA-Seq;
- layout: paired-end;
- instrumento: Illumina HiSeq 2500;
- primeira disponibilização registrada para os runs utilizados: 2023-01-31;
- genótipo utilizado neste subconjunto: TSH565.

O metadata depositado informa que as bibliotecas são **unstranded** e paired-end.

Foram utilizadas seis bibliotecas.

| Run | Sample | Metadata original | Classificação no pipeline |
|---|---|---|---|
| `ERR3665549` | `ERS4029199` | TSH565_R1_C | `abiotic / control` |
| `ERR3665550` | `ERS4029200` | TSH565_R2_C | `abiotic / control` |
| `ERR3665551` | `ERS4029201` | TSH565_R3_C | `abiotic / control` |
| `ERR3665555` | `ERS4029205` | TSH565_R1_D | `abiotic / treated` |
| `ERR3665556` | `ERS4029206` | TSH565_R2_D | `abiotic / treated` |
| `ERR3665557` | `ERS4029207` | TSH565_R3_D | `abiotic / treated` |

No metadata original:

- `C` corresponde à condição controle/field capacity;
- `D` corresponde à condição de déficit hídrico/drought.

O experimento descreve suspensão da irrigação para geração de estresse hídrico e coleta de folhas.

No pipeline, as amostras `D` foram classificadas como `treated`.

---

## 4. Snapshot dos metadados RNA-seq

Os metadados consultados programaticamente no ENA em 2026-09-05 são preservados em:

```text
docs/rnaseq_provenance.tsv
```

Esse arquivo contém os accessions e campos retornados pelo ENA para os 12 runs usados no piloto.

O `config.yaml` continua sendo a fonte operacional usada pelo workflow para definir quais runs pertencem a cada grupo e sua classificação `control`/`treated`.

---

## 5. Espectrometria de massas

A validação proteômica do piloto utiliza dados públicos do ProteomeXchange:

- ProteomeXchange accession: `PXD005586`;
- espécie: *Theobroma cacao*;
- estudo: *Characterization of the proteome of Theobroma cacao beans by nanoUHPLC-ESI MS/MS*;
- material experimental: grãos de cacau;
- instrumento: Orbitrap Fusion;
- preparação descrita: digestos trípticos;
- modificação reportada: derivatização com iodoacetamida.

Publicação associada:

Scollo E., Neville D., Oruna-Concha M.J., Trotin M., Cramer R. (2018). *Characterization of the Proteome of Theobroma cacao Beans by Nano-UHPLC-ESI MS/MS*. Proteomics.

DOI: `10.1002/pmic.201700339`

No piloto, os dois arquivos RAW configurados são:

```text
Watersolublefraction.raw
Saltsolublefraction.raw
```

e são associados no `config.yaml` a identificadores lógicos de fração:

```yaml
ms_fractions:
  - "fracao_1"
  - "fracao_2"

ms_raw_files:
  fracao_1: "data/input/ms_raw/Watersolublefraction.raw"
  fracao_2: "data/input/ms_raw/Saltsolublefraction.raw"
```

Os arquivos RAW não são versionados no Git.

---

## 6. Relação entre transcriptômica e proteômica

Os datasets de RNA-seq e MS não representam necessariamente o mesmo tecido, genótipo ou condição experimental.

Eles são usados como fontes complementares de evidência:

- RNA-seq: evidência de expressão das regiões candidatas;
- MS: evidência da presença de peptídeos compatíveis com os sORFs traduzidos.

Consequentemente, uma identificação por MS não deve ser interpretada automaticamente como validação específica de resposta ao tratamento observado no RNA-seq.

Esse é também o motivo pelo qual todos os sORFs que passam pela etapa transcriptômica final são incluídos no banco de busca de MS, independentemente da categoria `treatment_pattern`.

A classificação transcriptômica é preservada no relatório final para interpretação posterior.

---

## 7. Strandedness do piloto

O parâmetro operacional está definido no `config.yaml`:

```yaml
featurecounts_strandedness: 0
```

onde, para `featureCounts`:

- `0` = unstranded;
- `1` = stranded;
- `2` = reversely stranded.

O valor `0` foi utilizado no piloto.

Para datasets novos, a strandedness deve ser determinada a partir do metadata ou validada experimentalmente antes da quantificação.

---

## 8. Reprodutibilidade

Os seguintes elementos são versionados no repositório:

- `config.yaml`;
- accessions RNA-seq;
- agrupamento das bibliotecas;
- parâmetros de análise;
- ambientes Conda;
- scripts;
- `Snakefile`;
- documentação de proveniência;
- snapshot de metadata RNA-seq;
- referência sintética usada pelo smoke test.

Os seguintes elementos permanecem externos:

- genoma real;
- GFF/GFF3 real;
- proteoma real;
- arquivos SRA/FASTQ;
- arquivos RAW de MS;
- MiPepid;
- ThermoRawFileParser.

Para uma reprodução rigorosa do piloto, recomenda-se também registrar checksums dos arquivos de referência e RAW efetivamente utilizados sempre que esses arquivos forem obtidos novamente.

---

## 9. Resumo dos identificadores

| Tipo | Identificador |
|---|---|
| Reference RefSeq | `GCF_000208745.1` |
| Reference GenBank | `GCA_000208745.2` |
| RNA-seq biótico | `PRJNA785999` / `SRP354707` |
| RNA-seq abiótico | `PRJEB35419` / `ERP118455` |
| ProteomeXchange | `PXD005586` |
| Genome paper DOI | `10.1186/s12864-017-4120-9` |
| Proteomics paper DOI | `10.1002/pmic.201700339` |