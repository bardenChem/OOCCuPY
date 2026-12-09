# Execução, logging e erros

`core.execution.ProcessRunner` recebe uma sequência de argumentos e um diretório de trabalho já existente. A busca pelo executável usa o PATH efetivo do filho, com sobreposições opcionais no ambiente. O stdin aceita texto UTF-8 ou bytes. Logs nativos independentes podem ser salvos, inclusive em timeout ou retorno diferente de zero. Os caminhos de log são exclusivos para preservar execuções anteriores. `ExecutionResult` traz argumentos, diretório, retorno, caminhos, horários UTC e duração em segundos. Os campos `stdout` e `stderr` retornam até os últimos 64 KiB de cada fluxo. Em Linux, a interrupção de um processo em execução encerra também seu grupo.

```python
from core.execution import ProcessRunner

runner = ProcessRunner("work", timeout=60)
result = runner.Run(
    ["program", "--version"],
    stdout_path="program.out",
    stderr_path="program.err",
)
```

O `LogManager` roteia registros dos módulos do projeto para o contexto ativo, que identifica backend, projeto e tarefa ou réplica. Contextos aninhados e execuções em threads separadas encaminham para seus próprios destinos. O encaminhamento usa os namespaces do OOCCuPY. A configuração do logger raiz e os streams do processo permanecem sob controle da aplicação hospedeira. Os níveis dos namespaces são restaurados ao fechar o último contexto, e handlers de arquivo e console são fechados com a tentativa.

O log operacional recebe INFO ou mais. `--debug-log` grava DEBUG em arquivo separado e se propaga às tentativas de Packmol e xTB iniciadas pela CLI para o mesmo projeto. `-v` mostra DEBUG no console. Os logs nativos do executável permanecem separados.

A CLI retirou o `Tee` e mantém a opção `-o` para o arquivo operacional. Os scripts filhos têm stdout e stderr nativos separados. O pDynamo mantém o formato dos próprios logs, a saída nativa no console e seus arquivos de cálculos. `pDynamoWrapper.logging_config` conserva os nomes públicos legados e encaminha os diagnósticos da busca geométrica para os logs operacionais compartilhados. Também foram migradas mensagens de depuração em `Structure/pdb_class.py`, `MD_tools/amber_module.py` e `QM_inputs/OrcaScripts.py`.

| Código | Significado |
|---|---|
| 0 | Sucesso |
| 1 | Erro interno inesperado |
| 2 | Argumento, configuração, geração de input ou operação indisponível |
| 3 | Backend ou executável indisponível |
| 4 | Falha de execução |
| 5 | Falha de leitura ou parsing |
| 6 | Falha de validação geométrica |
| 130 | Interrupção pelo usuário |

O retorno zero do processo é uma etapa da execução. O PackmolWrapper verifica os produtos e só registra sucesso depois da validação. `-v` inclui o traceback e a cadeia de causas. As falhas de convergência científicas continuam seguindo a semântica do workflow pDynamo existente.

A migração operacional introduz pontos claros de integração. Chamadas a shell em `MD_tools`, `QM_inputs` e `MopacQCMMinput.Execute` ainda dependem de redirecionamentos, interfaces antigas ou convenções de caminho. Permanecem no inventário para migração com testes de contrato. `LogFile` contém placeholders exportados e `WriteQMLog` escreve resultados eletrônicos. Ambos permanecem disponíveis.
