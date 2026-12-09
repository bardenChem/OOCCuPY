# Relatório do ciclo de estabilização

O ciclo introduziu a suíte pytest, a CLI independente de backends, o runner compartilhado, logging e exceções. A instalação mínima e a instalação completa do pDynamo3 oficial foram verificadas em ambientes separados. O PackmolWrapper executa as quatro receitas com validação geométrica e proveniência. O xTBWrapper prepara inputs e consulta a versão, deixando os protocolos científicos para o próximo ciclo.

## Estado inicial e final

| Área | Estado inicial | Entrega |
|---|---|---|
| CLI | Importava pDynamo ao iniciar. Tee substituía stdout e o executor era um placeholder. | Help e versão independentes, roteamento pDynamo/Packmol/xTB, execução dos scripts via runner, erros com códigos e modo DEBUG. |
| Testes | 21 scripts históricos, sem coleta pytest configurada. | 74 casos pytest coletados, com verificações unitárias, de CLI, integração, instalação e regressão. Scripts históricos preservados e corrigidos operacionalmente. |
| Instalação | Hooks de setuptools escreviam na home e metadados estavam duplicados. | Metadados em `pyproject.toml`, entry point, extras, arquivos distribuídos, instalação normal e editável e bootstrap explícito. |
| Packmol | As receitas estavam no projeto de origem. | Cinco exemplos e quatro receitas sob a mesma API Python e CLI. |
| xTB | Sem módulo de wrapper. | Configuração, geometria, argumentos, xcontrol fornecido pelo usuário, preparação e consulta de versão. |
| CI | Sem workflow no checkout. | Workflow em `master`, pull requests e execução manual, com permissões de leitura. |

A [auditoria inicial](stabilization_audit.md) registra a branch, a revisão de origem, as falhas e as alterações locais encontradas.

## Arquitetura

- `core.execution.ProcessRunner` e `ExecutionResult` implementam execução, timeout, stdin, streaming, logs nativos e códigos de retorno. `core.logging.LogManager` administra os handlers e seus ciclos de vida. `core.exceptions` concentra os erros de configuração, execução, parsing e validação. `core.paths` e `core.input` cuidam de caminhos, tentativas e diretivas.
- `Structure.geometry.Geometry` representa um frame PDB ou XYZ mantendo ordem e identidade. `Structure.xyz_class` e `pdb_class` mantêm suas APIs históricas.
- `PackmolWrapper.Wrapper` coordena `PackingSystem`, `PackingInput` e `PackingValidation`. Dataclasses representam templates, blocos, restrições, configurações e resultados.
- `xTBWrapper.Wrapper` coordena `SimulationSystem`, `XTBInput` e o `ProcessRunner`. `Preparation` expõe argumentos, ambiente e caminho de preparação.
- `OOCCuPY.Interface` encaminha para as APIs. `config.OOCCuPYConfig` lê configurações sem criação implícita de arquivos pessoais. Os projetos novos usam tentativas independentes com diretório de projeto configurável. Os arquivos de entrada podem vir de qualquer caminho acessível e os nomes nativos são preservados sob a tentativa.

## Verificação

| Comando ou execução | Resultado real |
|---|---|
| `python -m pytest --collect-only` sem backends | 74 casos coletados na suíte automatizada. |
| `python -m pytest -m 'not requires_pdynamo and not requires_xtb and not requires_packmol and not slow'` em instalação editável limpa | 62 passaram e 12 ficaram fora da seleção. |
| `python -m pytest Tests/automated/regression/pdynamo -q` no fork e na revisão oficial | 6 passaram e 1 foi ignorado em cada backend. |
| `python -m pytest -m requires_xtb -q` com xTB 6.5.1 | A consulta real de versão passou. |
| `python -m pytest -q --tb=short` com pDynamo oficial, Packmol 20.14.0 e xTB 6.5.1 | 73 passaram, 1 ignorado, zero falhas. |
| Instalação regular e editável | `pip install '.[dev]'` e `pip install -e '.[dev]'` passaram em dois venvs limpos usando cópias do checkout. Fora do checkout, o wheel passou em `ooccupy --version`, importação da API, descoberta de dados e renderização de inputs. `pip check` aprovou o ambiente. |
| Bootstrap real oficial | `python install_ooccupy.py --prefix /tmp/ooccupy-official-verification` compilou 98 extensões e confirmou imports. A repetição reutilizou a instalação. |
| CLI pDynamo oficial | `ooccupy pDynamo --input Examples/pDynamoWrapper/Example_1_load_geometry.input --proj_folder /tmp/ooccupy-official-cli-project` completou e gerou PDB e PKL do ciclohexano. |
| GitHub Actions | YAML interpretado localmente. Os comandos da suíte rápida foram reproduzidos localmente. A execução remota ainda não foi acionada. |

A única omissão na suíte combinada é a referência AM1 fixa, que aguarda aprovação humana. Sem backends, os 12 testes opcionais emitem motivos de skip. Os scripts históricos longos permanecem disponíveis para execuções separadas.

## Revisões 1 e 2. Ciência, logs e erros

REG-01 valida o arquivo do ciclohexano e seu round-trip. REG-02 compara AM1 com a API direta e registra a verificação dos Hamiltonianos semiempíricos históricos. REG-03 compara topologia, estrutura e energia do 7TIM com API direta. REG-04 verifica seleção e mapeamento de átomos após pruning. REG-05 compara uma otimização de cinco passos com a API direta. Candidatas, parâmetros e tolerâncias propostas estão documentados no [guia de testes](testing.md).

O logging operacional foi introduzido na CLI, configuração, novos wrappers e runner, com etapas de migração na busca geométrica e em componentes legados de estrutura, AMBER e ORCA. O inventário das chamadas restantes e a tabela de status estão no [guia de execução](execution.md). A validação de produtos Packmol é independente do status do processo. Os logs nativos, formatos de resultados e escritores eletrônicos continuam com seus consumidores existentes. A migração do restante das mensagens operacionais, exceções amplas e chamadas a shell depende dos testes específicos dos respectivos workflows.

O layout pDynamo de produção permanece o histórico. A CLI de testes numerados oferece uma raiz de trabalho isolada. Uma variante do layout de produção precisa caracterizar dependências de restart, leitores de trajetórias e caminhos usados entre etapas. O código de `UmbrellaSampling.py`, `PotentialOfMeanForce.py` e `Simulation.py` ficou fora das alterações deste ciclo.

## Revisão 3. Instalação

O bootstrap foi validado em Debian Linux x86_64, Python 3.11.2, com pDynamo oficial `6b28dd8958e1a705fcdca130f4ab862a8af8de82`, compilação C/Cython e ativação isolada. A seleção de instalação alternativa e falhas do compilador têm testes simulados. O fork `7c872c9fa1298e9d0981888f5c3d9f08c0276ad1` foi usado para as regressões científicas iniciais. A matriz de divergências de PDB, PySCF e Molden está no [guia de instalação](installation.md). A geração Molden com PySCF permanece dependente do fork e fora das execuções deste ciclo.

## Revisão 4. PackmolWrapper

A geração de input usa blocos fixos, esferas internas e externas, caixas, ordinais locais de átomos, contagens, seeds e nomes de arquivos explícitos. As receitas cobrem gota com quantidade explícita ou densidade-alvo, mistura com composição definida, inserção em casca, inserção dirigida com alvo e fundo e substituição com fragmento selecionado. Há logs nativos, hash dos templates, registro de transformações e reuso de resultados validados.

Os exemplos sintéticos passaram em Packmol 20.14.0, com 32, 29, 8, 8 e 5 átomos. A precisão do otimizador foi ajustada para `1e-10` nos novos inputs. Nas primeiras execuções com a precisão padrão do Packmol, dois casos escreveram `Success!` e apresentaram violações espaciais de cerca de 0,22 Å. A validação estrita identificou ambas. O [guia Packmol](../../Examples/PackmolWrapper/README.md) documenta a diferença entre controle do otimizador e tolerância de serialização, seleções e formatos.

Foi possível recuperar do repositório de origem a entrada de 702 átomos e o template de CO₂. A preparação verificou que HOH88 na cadeia A contém os ordinais 301–303, preservou 699 átomos fixos e previu 702 na saída com uma inserção. As distâncias históricas Zn–C de 5,875170 Å e 8,061980 Å e C–cavidade de 0,836311 Å permanecem registradas no handoff. Os produtos originais da execução histórica não foram recuperados. A regressão negativa local rejeita uma estrutura sintética que excede a casca de 8 Å.

## Revisão 5. xTBWrapper

`Set_System`, `Set_Parameters`, `From_Input`, `Prepare`, `Discover` e `Probe_Version` são operacionais e aceitam as configurações documentadas. A API e a CLI compartilham normalização do estado eletrônico, cópia dos inputs e construção dos argumentos. O xcontrol é um arquivo de controle nativo fornecido explicitamente. O [guia xTB](../../Examples/xTBWrapper/README.md) documenta a gramática e o exemplo validado. O único comando emitido ao executável real durante a verificação foi `--version`.

## Histórico Git

Branch `development/stabilization-infrastructure`, criada localmente a partir de `594da459082113fce6832674d3cc9dffd1b8afb2`. As quatro modificações rastreadas e os resultados não rastreados já existentes foram preservados e ficaram fora dos commits do ciclo.

| Commit | Escopo |
|---|---|
| `57e303a` | Auditoria |
| `8e708d2` e `f03160f` | Infraestrutura compartilhada e migração operacional |
| `cbbb059` e `28ccdc8` | Packmol, validação, exemplos e reforço de reuso |
| `418a9cc` | Infraestrutura xTB |
| `1c18f8a` | Regressões pDynamo e candidatas |
| `d02f6ff` | CLI, configuração e execução histórica |
| `63154ee` | Empacotamento e pytest |
| `fe3c236` | Bootstrap oficial e dependência PySCF tardia |
| `3d8c973` | GitHub Actions |

O commit documental que contém este relatório atualiza também o README, os exemplos e o AGENTS.md. `git diff --stat 594da45..HEAD` lista os arquivos do ciclo. A branch e os commits ficaram locais.

## Próximo ciclo científico

1. Revisar os candidatos AM1, AMBER e minimização, aprovar tolerâncias e registrar baselines por versão de backend.
2. Definir protocolos xTB para single point e otimização, seguido por GFN-FF, dinâmica, checkpoints e extração de frames.
3. Definir seleção e mapeamento de regiões QM para ONIOM GFN2-xTB:GFN-FF. Integrar propriedades eletrônicas e Molden com unidades, parâmetros e regressões de consumidores.
4. Evoluir scans relaxados e dinâmica restrita. Incorporar umbrella sampling, metadinâmica e transferência de prótons após a definição dos protocolos pelo pesquisador.
