# Ferramentas de terceiros

Algumas ferramentas não são redistribuídas neste repositório e precisam ser obtidas pelo usuário a partir dos respectivos projetos upstream e usadas de acordo com suas licenças.

O workflow atual espera:

## MiPepid

Diretório:

```text
tools/MiPepid/
```

O `Snakefile` executa:

```text
tools/MiPepid/src/mipepid.py
```

e o modelo/arquivos internos esperados pelo próprio MiPepid devem permanecer na estrutura original do software.

## ThermoRawFileParser

Diretório:

```text
tools/ThermoRawFileParser/
```

Executável esperado:

```text
tools/ThermoRawFileParser/ThermoRawFileParser.exe
```

A execução atual é feita via Mono.

## Smoke test

O smoke test incluído em `tests/` não depende dessas duas ferramentas.

Assim, um clone limpo pode validar a configuração e o pré-processamento básico da referência antes de instalar as dependências manuais.
