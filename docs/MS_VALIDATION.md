# Validação por Espectrometria de Massas

Este documento descreve em detalhe a etapa proteômica do `sorf-lncrna-pipeline`, que atualmente suporta análise restrita a lncRNAs ou genome-wide, incluindo conversão RAW → mzML, parâmetros do Comet, testabilidade dos sORFs, Percolator e interpretação das classes de evidência.

---

## 1. Princípio geral

A etapa de MS não recebe apenas sORFs classificadas como específicas de tratamento.

Todas as sORFs presentes no relatório transcriptômico são traduzidas e incluídas no banco de busca.

No conjunto piloto:

```text
22.462 sORFs
```

foram traduzidas e pesquisadas.

Essa decisão é importante porque os dois candidatos com evidência `rigorous_unique` foram classificados como:

```text
treatment_pattern = other
```

Uma filtragem anterior baseada em `strict` ou `relaxed` teria removido os dois melhores candidatos proteômicos atuais.

---

## Escopo dos candidatos usados na validação por MS

A validação por espectrometria de massas usa os candidatos que chegam ao conjunto final definido pelo workflow. O BED operacional é:

```text
results/03_consensus/sorfs_candidates.bed
```

O conteúdo desse arquivo depende de `analysis_scope`:

- `lncrna`: restringe os candidatos a regiões associadas a lncRNAs;
- `genome`: mantém os candidatos genome-wide após os filtros básicos do MiPepid.

No modo genome-wide, os sORFs podem ocorrer em genes `protein_coding`, lncRNAs, outros RNAs, pseudogenes ou regiões intergênicas. O contexto é registrado em:

```text
results/03_consensus/sorfs_genomic_context.tsv
```

e é propagado para o relatório final.

Essa ampliação de escopo aumenta a importância da distinção entre peptídeos exclusivos de um sORF, peptídeos compartilhados entre sORFs e peptídeos compartilhados com proteínas canônicas. Essas situações continuam separadas pelas classes de evidência MS do pipeline.

---

## 2. Tradução das sORFs

Script:

```text
scripts/translate_validated_sorfs.py
```

Inputs principais:

```text
results/06_results/sorfs_final_report.tsv
results/03_consensus/sorfs_candidates.bed
genoma de referência
```

Output:

```text
results/07_ms_validation/sorfs_translated.faa
```

Resultado no conjunto piloto:

```text
22.462 sORFs solicitadas
22.462 coordenadas encontradas
22.462 sequências traduzidas
```

---

## 3. Banco target

Script:

```text
scripts/build_target_database.py
```

O banco combina:

```text
sORFs traduzidas
+
proteoma canônico
```

Prefixos:

```text
sORF_<id>
CANONICAL_<id>
```

No conjunto piloto:

```text
22.462 sORFs
30.854 proteínas canônicas
53.316 targets
```

Output:

```text
results/07_ms_validation/target_database.fasta
```

---

## 4. Decoys

O FASTA contém apenas targets.

O Comet produz decoys nativamente:

```text
decoy_search = 1
decoy_prefix = DECOY_
```

O mesmo prefixo é fornecido ao Crux:

```text
--decoy-prefix DECOY_
```

O arquivo:

```text
collision_report.tsv
```

é mantido como diagnóstico auxiliar.

Ele não deve ser interpretado como reprodução exata do mecanismo interno de geração de decoys do Comet.

---

## 5. Frações de MS

Configuração:

```yaml
ms_fractions:
  - "fracao_1"
  - "fracao_2"

ms_raw_files:
  fracao_1: "data/input/ms_raw/Watersolublefraction.raw"
  fracao_2: "data/input/ms_raw/Saltsolublefraction.raw"
```

A arquitetura suporta número arbitrário de frações.

Cada fração vira um job independente:

```text
fracao_1.mzML → comet_search(fracao_1)
fracao_2.mzML → comet_search(fracao_2)
fracao_N.mzML → comet_search(fracao_N)
```

Isso evita que adicionar uma nova fração force uma única busca monolítica.

---

## 6. Conversão RAW → indexed mzML

Ferramenta:

```text
ThermoRawFileParser 1.4.4
```

Execução:

```bash
mono tools/ThermoRawFileParser/ThermoRawFileParser.exe     -i=<arquivo.raw>     -o=<diretorio>     -f=2
```

`-f=2` corresponde a indexed mzML.

A regra atual usa um diretório temporário por fração e só move o arquivo para o destino final após verificar que a conversão foi concluída.

Isso reduz o risco de um arquivo parcial ser interpretado como output válido pelo Snakemake.

---

## 7. Validação do índice mzML

Um indexed mzML saudável contém:

```text
<indexedmzML>
<index name="spectrum">
<indexListOffset>...</indexListOffset>
```

Durante os testes, uma das frações continha os espectros, mas não tinha índice válido no final.

Isso causou erros do tipo:

```text
ERROR: controllerType=0 controllerNumber=1 scan=... is not indexed.
```

A fração foi reconvertida e passou a apresentar:

```text
indexedmzML: 1
index spectrum: 1
indexListOffset: presente
```

A busca com Comet então foi concluída normalmente.

---

## 8. Perfil instrumental observado

Os próprios mzML foram usados para identificar o analisador de MS1 e MS2.

MS1:

```text
FTMS + p NSI Full ms
```

MS2:

```text
ITMS + c NSI ... Full ms2 ... @hcd32.00
```

Interpretação:

```text
MS1 = Orbitrap / alta resolução
MS2 = ion trap / baixa resolução
fragmentação = HCD
```

Portanto, o conjunto piloto é tratado como:

```text
high-low
```

---

## 9. Parâmetros do Comet

O arquivo é gerado automaticamente:

```text
results/07_ms_validation/comet.params
```

A partir do template da versão instalada:

```text
Comet 2026.01 rev. 1
```

Parâmetros principais:

```text
decoy_search = 1
decoy_prefix = DECOY_

peptide_mass_tolerance_upper = 20.0
peptide_mass_tolerance_lower = -20.0
peptide_mass_units = 2

isotope_error = 2

search_enzyme_number = 1
num_enzyme_termini = 2
allowed_missed_cleavage = 2

variable_mod01 = 15.9949 M
add_C_cysteine = 57.021464

clip_nterm_methionine = 1
```

Para o perfil high-low:

```text
fragment_bin_tol = 1.0005
fragment_bin_offset = 0.4
theoretical_fragment_ions = 1
```

Esses parâmetros devem ser reavaliados em qualquer novo experimento.

---

## 10. Comprimento da sORF e comprimento do peptídeo

As sORFs candidatas têm:

```text
3–100 aa
```

O Comet pesquisa peptídeos produzidos após digestão.

Na busca atual:

```text
peptide_length_range = 5 50
digest_mass_range = 600 5000
```

Isso não exclui automaticamente sORFs de 51–100 aa.

Uma sORF de 90 aa pode produzir vários peptídeos trípticos abaixo de 50 aa e continuar completamente pesquisável.

---

## 11. Testabilidade por MS

Script:

```text
scripts/assess_ms_testability.py
```

A análise considera:

```text
tripsina
até 2 missed cleavages
5–50 aa
600–5000 Da
carbamidometilação fixa de Cys
possível remoção da Met N-terminal
```

Output:

```text
results/07_ms_validation/sorfs_ms_testability.tsv
```

Colunas:

```text
sorf_id
aa_length
testable
n_testable_peptides
shortest_testable_peptide_aa
longest_testable_peptide_aa
```

Resultado:

```text
22.462 analisadas
19.319 testáveis
3.143 não testáveis
```

Distribuição:

```text
faixa      total   testáveis   não testáveis
3–10       8.694     5.591        3.103
11–20      5.948     5.947            1
21–50      6.251     6.233           18
51–100     1.569     1.548           21
```

A maioria dos casos não testáveis está nas sORFs muito curtas.

---

## 12. Interpretação de `ms_testable`

`ms_testable=yes`:

```text
existe pelo menos um peptídeo teoricamente pesquisável
```

`ms_testable=no`:

```text
não existe peptídeo compatível com as restrições da busca atual
```

`ms_testable=no` não significa ausência biológica de tradução.

É uma limitação operacional da estratégia proteômica.

---

## 13. Comet por fração

Cada mzML gera um pepXML independente:

```text
results/07_ms_validation/mzml/<fracao>.pep.xml
```

No conjunto atual:

```text
fracao_1.pep.xml
fracao_2.pep.xml
```

Isso preserva a origem de cada espectro e permite rastrear a fração no relatório final.

---

## 14. Crux make-pin

Os pepXML são combinados:

```bash
crux make-pin     --overwrite T     --decoy-prefix DECOY_     --output-dir results/07_ms_validation/percolator     <pepXMLs>
```

Output:

```text
results/07_ms_validation/percolator/make-pin.pin
```

---

## 15. Percolator

Execução:

```bash
crux percolator     --overwrite T     --decoy-prefix DECOY_     --output-dir results/07_ms_validation/percolator     make-pin.pin
```

Outputs importantes:

```text
percolator.target.peptides.txt
percolator.target.psms.txt
```

---

## 16. Níveis estatísticos

Os dois arquivos não usam o mesmo nível de FDR.

```text
target.peptides.txt
→ peptide-level q-value

target.psms.txt
→ PSM-level q-value
```

Por isso o mesmo peptídeo pode apresentar:

```text
peptide q-value > 0.01
PSM q-value <= 0.01
```

sem inconsistência.

A classificação final de evidência de sORF usa o q-value no nível de peptídeo.

Os PSMs são usados como informação complementar, contagem e rastreamento de frações.

---

## 17. Thresholds

Critério rigoroso:

```text
peptide q-value <= 0.01
```

Critério exploratório:

```text
peptide q-value <= 0.05
```

Resultados entre 0,01 e 0,05 devem ser explicitamente tratados como exploratórios.

---

## 18. Exclusividade do peptídeo

O banco contém sORFs e proteínas canônicas.

Um peptídeo pode mapear para:

### Uma única sORF

```text
unique_sorf
```

É a evidência mais específica.

### Várias sORFs

```text
shared_sorfs
```

Há evidência para o grupo, mas não é possível resolver a origem entre as candidatas.

### sORF + proteína canônica

```text
shared_with_canonical
```

Não é evidência específica de uma nova microproteína.

---

## 19. Sumarização da evidência

Script:

```text
scripts/summarize_ms_evidence.py
```

Inputs:

```text
sorfs_ms_testability.tsv
percolator.target.peptides.txt
percolator.target.psms.txt
```

Output:

```text
results/07_ms_validation/sorfs_ms_evidence.tsv
```

Cada sORF recebe uma classe.

---

## 20. Classes finais

### `rigorous_unique`

```text
peptide q <= 0.01
peptídeo exclusivo de uma única sORF
nenhuma proteína canônica
```

### `rigorous_shared_sorf`

```text
peptide q <= 0.01
peptídeo compartilhado entre sORFs
```

### `exploratory_unique`

```text
0.01 < peptide q <= 0.05
peptídeo exclusivo de uma única sORF
```

### `exploratory_shared_sorf`

```text
evidência exploratória compartilhada entre sORFs
```

### `shared_with_canonical`

```text
peptídeo também presente em proteína canônica
```

### `no_ms_evidence`

```text
sORF testável sem evidência de MS até q <= 0.05
```

### `not_testable`

```text
nenhum peptídeo teoricamente pesquisável
```

---

## 21. Colunas importantes

```text
ms_testable
n_testable_peptides
ms_evidence_class

best_unique_peptide_qvalue
best_unique_psm_qvalue

best_shared_sorf_peptide_qvalue
best_shared_canonical_peptide_qvalue

n_unique_peptides_q01
n_unique_peptides_q05

n_shared_sorf_peptides_q01
n_shared_sorf_peptides_q05

n_shared_canonical_peptides_q01
n_shared_canonical_peptides_q05

n_unique_psms_psmq01
n_unique_psms_psmq05

fractions_unique_peptide_q01
fractions_unique_peptide_q05

fractions_shared_sorf_peptide_q01
fractions_shared_sorf_peptide_q05
```

As colunas de frações baseadas em peptídeo usam peptide-level q-value, não PSM-level q-value.

---

## 22. Resultado atual

```text
rigorous_unique:             2
rigorous_shared_sorf:        0
exploratory_unique:          4
exploratory_shared_sorf:     9
shared_with_canonical:       1
no_ms_evidence:         19.303
not_testable:             3.143
```

Total:

```text
22.462
```

Assim:

```text
2 candidatos têm suporte exclusivo rigoroso
6 candidatos têm suporte exclusivo até q <= 0.05
```

---

## 23. Candidatos rigorosos

Os dois casos `rigorous_unique` atuais são:

```text
NC_030854.1_frag1301_rc_ORF53
NC_030856.1_frag479_ORF358
```

Ambos:

```text
treatment_pattern = other
```

Esse resultado demonstra que a busca de MS deve receber todas as candidatas, e não apenas as categorias transcriptômicas específicas de tratamento.

---

## 24. Relatório final

Script:

```text
scripts/build_final_report.py
```

Integra:

```text
results/06_results/sorfs_final_report.tsv
results/07_ms_validation/sorfs_ms_evidence.tsv
```

Output:

```text
results/08_final/sorfs_final_report.tsv
```

O relatório contém todas as 22.462 sORFs.

---

## 25. Interpretação recomendada

As categorias devem ser interpretadas de forma hierárquica.

Mais forte:

```text
rigorous_unique
```

Depois:

```text
exploratory_unique
```

Evidência ambígua:

```text
rigorous_shared_sorf
exploratory_shared_sorf
shared_with_canonical
```

Ausência operacional:

```text
no_ms_evidence
```

Limitação metodológica:

```text
not_testable
```

`not_testable` nunca deve ser agrupado automaticamente com `no_ms_evidence`.

---

## 26. Limitações

### Detectabilidade

A simulação de testabilidade considera apenas regras explícitas da busca.

Ela não modela completamente:

- ionização;
- hidrofobicidade;
- abundância;
- perdas durante preparo;
- eficiência de digestão;
- supressão iônica;
- estabilidade peptídica.

Portanto, `ms_testable=yes` não garante detectabilidade experimental.

### Peptídeos curtos

A maior parte das sORFs não testáveis pertence à faixa de 3–10 aa.

Esses candidatos são particularmente difíceis de avaliar por proteômica shotgun convencional.

### Compartilhamento

Peptídeos compartilhados não resolvem inequivocamente uma proteína.

### FDR

q-values de PSM e de peptídeo não devem ser misturados.

### Compatibilidade experimental

A ausência de evidência MS pode refletir diferenças de:

- tecido;
- condição;
- estágio;
- preparo;
- abundância;
- cobertura experimental.

---

## 27. Adaptação para novos dados

Para outro conjunto de MS, revisar obrigatoriamente:

```text
instrumento
MS1 analyzer
MS2 analyzer
fragmentação
enzima
missed cleavages
modificações fixas
modificações variáveis
precursor tolerance
fragment tolerance
peptide length range
digest mass range
```

Não assumir automaticamente:

```text
fragment_bin_tol = 1.0005
fragment_bin_offset = 0.4
theoretical_fragment_ions = 1
```

Esses valores são específicos do perfil high-low observado nos dados atuais.

---

## 28. Resumo

A etapa de MS foi estruturada para distinguir:

```text
candidata testável
candidata não testável

evidência exclusiva
evidência compartilhada

evidência rigorosa
evidência exploratória

peptide-level FDR
PSM-level FDR
```

Essa separação é essencial para evitar que ausência de detectabilidade, compartilhamento de sequência ou diferença de nível estatístico sejam interpretados como validação ou rejeição biológica definitiva.
