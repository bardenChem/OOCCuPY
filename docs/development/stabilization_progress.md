# Checkpoint da estabilização

A branch `development/stabilization-infrastructure` está publicada em `d554dcc`. A base comum com `origin/master` é `594da45`. Após o fetch, `origin/master` está em `6d64cb1` e a divergência é **um commit na master e 13 na branch de desenvolvimento**. Os 12 commits de estabilização encerrados em `dca7a3f` e o commit adicional do pesquisador permanecem no histórico. A simulação de merge mostrou uma única alteração proveniente da master, o padrão DCD de `MolecularDynamics.py`, sem conflito textual. O plano incorpora essa alteração na branch de desenvolvimento após a revisão. [Plano de integração e CI](integration_review.md)

A recuperação anterior encontrou 74 casos pytest e verificou os 21 scripts históricos numerados do pDynamoWrapper. Os ambientes temporários de instalação já não estavam disponíveis. Esta revisão reaproveitou um ambiente existente com Python 3.11.2, pytest 9.1.1 e PyYAML 6.0.3 para a suíte independente de backends, e o fork pDynamo3 `7c872c9` instalado localmente para os testes curtos de AM1. O checkpoint anterior não identificou um processo interrompido. O último artefato confirmado daquela sessão foi o build de wheel e sdist.

## Progresso por fase

| Fase | Objetivo | Estado atual e evidência | Próximo passo |
|---|---|---|---|
| 0 | Auditoria e recuperação | Git e inventário de ambientes reconciliados. A base, a divergência e os commits publicados foram verificados. | Usar este checkpoint e o diff publicado na revisão. |
| 1 | Pytest e scripts históricos | Coleta e suíte rápida passaram. Os scripts históricos continuam separados da coleta. | Manter a seleção rápida independente de backends. |
| 2 | Regressões | AM1 e otimização curta passaram novamente no fork. Os candidatos mantêm `pending_approval`. | Aprovar valores e tolerâncias. Repetir o teste de relatório da otimização no oficial. |
| 3 | Logging | Roteamento contextual corrigido e testado para módulos, CLI, runner, pDynamo, Packmol e xTB. Parte dos diagnósticos legados resta no inventário. | Migrar por fluxo preservando saídas científicas. |
| 4 | Exceções e códigos de saída | Cobertos pela suíte rápida, incluindo falha Packmol com emissão única no console. | Revisar caminhos legados quando houver cobertura por workflow. |
| 5 | Runner compartilhado | Subprocessos, streaming, timeout e log de projeto testados. | Avaliar separadamente chamadas legadas, incluindo MOPAC. |
| 6 | CLI | Help, versão, roteamento e dry-run testados. Com projeto explícito, o log padrão segue o diretório do projeto. | Acompanhar o resultado da CI do PR. |
| 7 | Instalação | Instalações regular e editável, wheel e pDynamo oficial verificados no ciclo anterior. Smoke e bootstrap simulado passaram agora. | Subir novamente o ambiente oficial quando necessário à validação curta. |
| 8 | GitHub Actions | Arquivo publicado conferido. Suíte equivalente passou localmente. A consulta ao GitHub não encontrou execução `pull_request` para o HEAD analisado. | Abrir draft após autorização e observar o job. |
| 9 | PackmolWrapper | Cinco exemplos sintéticos com Packmol 20.14.0 documentados no ciclo anterior. Agora, testes rápidos e inspeção em memória de um input real confirmaram preparação, ordem, mapeamento e referencial. | Validar a matriz real em área autorizada e medir custo de `precision` antes de discutir o padrão. |
| 10 | xTBWrapper | Preparação, estado eletrônico, argumentos e logs testados. Consulta real de versão registrada no ciclo anterior. | Preservar o escopo de infraestrutura nesta rodada. |
| 11 | Layout de resultados | Isolamento dos novos wrappers e logs de projeto verificados. | Avaliar colidência de PDB/PKL no pDynamo e conversão de DCD em teste isolado. |
| 12 | Documentação | AGENTS, execução, planos de validação, auditoria de conteúdo do README e este checkpoint atualizados. | Recuperar tutoriais verificados nos guias propostos. |

## Resultados desta revisão

| Verificação | Resultado |
|---|---|
| `python -m pytest --collect-only -q` | **82 coletados**. |
| `python -m pytest -q -m 'not requires_pdynamo and not requires_xtb and not requires_packmol and not slow'` | **70 aprovados**, zero falhas, zero skips e 12 casos excluídos pelo filtro. |
| `python -m pytest -q Tests/automated/regression/pdynamo/test_pdynamo_regressions.py -k 'reg02_am1_matches or reg05'` | **2 aprovados** no fork, cinco desmarcados. A otimização agora compara convergência e iterações no relatório nativo usado pelo wrapper e na API direta. |
| Packmol em memória | Geração de input com uma estrutura real de referência e um template. Foram checados fonte original, identidade dos átomos retidos, mapa e coerência da transformação. |
| Validação de backend | Os testes extensos de Packmol, MD e xTB ficam para etapas aprovadas separadamente. |
| Distribuição | Build local do sdist com as duas cópias do handoff presentes na árvore de teste. O checkpoint foi incluído e as duas cópias foram excluídas do pacote. |

Os doze itens fora da suíte rápida são seis casos pDynamo, cinco Packmol e uma consulta de versão xTB. A execução anterior com backends reais registrou 73 passes e um skip por referência AM1 pendente, em uma revisão anterior a `d554dcc`.

## Decisões para revisão

- **Saídas de pDynamo.** Aprovar a política para colisão de nomes e manter o par PDB/PKL consistente. Definir como testar e adotar o padrão DCD proveniente da master.
- **Varreduras e entradas externas.** Confirmar a necessidade de `DINCREMENT` e sua semântica em dois eixos. Definir como o caminho MOPAC será encaminhado e validado. Decidir se o exemplo AMBER 1c representa carregamento ou pruning e qual o papel do `output.txt` histórico. [Consequências e testes propostos](integration_review.md)
- **Referências científicas.** Aprovar valores e tolerâncias com backend, unidade e versão identificados. [Tabela de aprovação](regression_approval.md)
- **Packmol.** Aprovar os casos reais, o orçamento de execução e, quando houver resultados, a política de precisão e referenciais geométricos. [Plano de validação real](packmol_validation_plan.md)
- **Integração.** Revisar e registrar os arquivos aprovados, integrar a revisão da master na branch de desenvolvimento por merge e abrir o draft quando autorizado. [Comandos e verificação da CI](integration_review.md)

O handoff técnico restrito continua disponível localmente para orientar a validação real. Este checkpoint registra somente contratos, evidências publicáveis e decisões. Os arquivos locais do handoff estão fora do Git e do sdist.
