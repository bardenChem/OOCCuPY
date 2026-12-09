# Preparação de inputs xTB

O exemplo 01 carrega o ciclohexano de 18 átomos em `data/`, com carga zero, zero elétrons desemparelhados e um thread. O teste de preparação usa a CLI e API em ambiente sem xTB. Uma consulta de versão requer um executável disponível.

```bash
ooccupy xTB --input Examples/xTBWrapper/Example_01_cyclohexane_prepare.input --dry-run
ooccupy xTB --input Examples/xTBWrapper/Example_01_cyclohexane_prepare.input --prepare --project ciclohexano
ooccupy xTB --test 1
```

A preparação valida caminhos, estado eletrônico explícito e geometria PDB ou XYZ com um único frame. `--prepare` preserva uma cópia do input de alto nível, da geometria e do xcontrol fornecido sob `prepare-*/input/`, com diagnósticos no log. `--dry-run` mostra os argumentos. Os argumentos são um plano para o futuro desenvolvimento, já que rodar manualmente xTB com esses argumentos pode iniciar um cálculo pela configuração padrão do próprio xTB.

| Diretiva | Argumentos |
|---|---|
| `#INPUT_TYPE` | `geometry XYZ_OU_PDB` |
| `#CHARGE` | Carga inteira |
| `#UNPAIRED_ELECTRONS` | Número inteiro não negativo de elétrons desemparelhados |
| `#PROJECT` | Diretório de projeto, com override `--project` |
| `#EXECUTABLE` | Nome no PATH ou caminho |
| `#THREADS` | Número de threads positivo |
| `#TIMEOUT` | Segundos, positivo |
| `#XCONTROL` | Arquivo de controle nativo e autocontido, copiado como fornecido |

Os caminhos relativos aos arquivos resolvem-se a partir do input. `@OOCCUPY_ROOT@` aponta para os recursos instalados. O projeto padrão é `<nome>_xtb` no diretório atual. Comentários e aspas seguem a mesma convenção do PackmolWrapper.

Na API, `Wrapper.Set_System()` e `Set_Parameters()` aceitam dicionários. `Prepare()` retorna um dataclass com argumentos, ambiente e o diretório se houver escrita. `Discover()` localiza o binário. `Probe_Version()` roda apenas `--version` via `ProcessRunner` em tentativa própria com logs nativos. `Run_Simulation()`, `Run_Analysis()` e `SaveSystem()` retornam erro explícito neste ciclo. [Documentação do xTB](https://xtb-docs.readthedocs.io/en/latest/commandline.html)
