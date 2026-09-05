# Dados de espectrometria de massas

Os arquivos de MS reais não são versionados no repositório.

As frações são configuradas em `config.yaml`, por exemplo:

```yaml
ms_fractions:
  - "fracao_1"
  - "fracao_2"

ms_raw_files:
  fracao_1: "data/input/ms_raw/arquivo_1.raw"
  fracao_2: "data/input/ms_raw/arquivo_2.raw"
```

O número de frações não é fixo.

Para arquivos Thermo `.raw`, o workflow atual espera o ThermoRawFileParser instalado manualmente em:

```text
tools/ThermoRawFileParser/
```

Os arquivos RAW podem ser grandes e permanecem fora do controle de versão.

Detalhes da validação proteômica estão em:

```text
docs/MS_VALIDATION.md
```
