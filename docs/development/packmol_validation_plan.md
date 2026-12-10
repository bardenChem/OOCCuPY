# Plano de validação geométrica do PackmolWrapper

Esta revisão usa o handoff técnico local e o comportamento do wrapper já implementado. A validação se refere à preparação geométrica de condições iniciais. Energias, equilíbrios e mecanismos de reação exigem outros métodos.

## Pontos verificados e limites

| Tema | Comportamento atual | Critério antes de ampliar o suporte |
|---|---|---|
| Seleção | `Geometry.Select` distingue índice 0-based, ordinal 1-based, serial PDB e tupla de resíduo, incluindo cadeia e código de inserção. Serial duplicado é rejeitado. | Usar geometria real com serial e ordinal diferentes. Cobrir resíduos homônimos em cadeias diferentes e seletores incompatíveis. Listas explícitas selecionam os átomos indicados. Para exigir uma molécula inteira, validar a composição ou adotar um seletor com identidade molecular explícita. |
| Fonte fixa e ordem | `PackingValidation` verifica contagem, sequência de elementos e nomes e deslocamento máximo do bloco fixo. Os limites de comparação são 0,002 Å para PDB e 0,0001 Å para XYZ. O PDB final pode ter seriais ou resíduos renumerados. | Conferir mapa ordinal do original ao bloco efetivo e preservar metadados no original arquivado. Para átomos com nomes e elementos idênticos, conferir se a geometria distingue as permutações relevantes para a análise posterior. |
| Referenciais | `Replace_Molecule` lê a cavidade no original e aplica a translação registrada aos átomos retidos e ao alvo. O código usa centroide geométrico quando o centramento é pedido. Na origem, há cenários com centro de massa e transformação na saída. | Comparar translação, cavidade e invariância de distâncias com a referência de origem. Caracterizar arredondamento PDB ou usar XYZ onde for apropriado. Um modo por massa deverá especificar tabela de massas, unidade e convenção. |
| Substituição | Uma chamada de `Replace_Molecule` exige fonte original única, rejeita seleções vazias, repetidas ou uma âncora removida e guarda ordinais retidos/removidos. Os templates mantêm a ordem relativa. | Exercitar uma substituição aprovada e uma impossibilidade geométrica. Confirmar que o wrapper informa o erro e preserva a tentativa. O volume, o limite da casca e a molécula escolhida devem continuar explícitos. |
| Proveniência e reuso | O manifesto inclui assinatura do plano, hashes, paths, seed, restrições e dados de execução e validação. O reuso requer estado validado, retorno 0, hashes e geometria. | Repetir em prefixo isolado e rejeitar reuso após alteração de template, restrição, seed ou saída. Avaliar antes de ampliar portabilidade de manifestos, pois o plano atual inclui caminhos. A revisão do executável disponível e a versão registrada são aspectos distintos. |
| Seeds | Uma mesma configuração usa seed base mais índice de réplica. A origem usa um esquema separado para combinações de contagem e réplica. | Definir e testar a política para matrizes futuras de várias composições. Alterar a política atual mudaria a reprodução de execuções anteriores. |

## Precisão do otimizador

`precision 1e-10` é o limiar de convergência do otimizador configurado pelo wrapper. A verificação de geometria após serialização é independente. O Packmol Fortran compara penalidades de distância e de restrições com `precision`. O código upstream consultado define `1e-2` como valor nativo. Apertar esse limiar pode exigir mais ciclos ou atingir o limite de iterações em casos densos ou com restrições difíceis. Um valor mais baixo também pode evitar saídas que o binário aceita mas que o wrapper rejeita. O ciclo anterior observou esse tipo de diferença em dois dos cinco exemplos sintéticos. O custo em sistemas maiores segue sem medição. [Convergência no Packmol](https://github.com/m3g/packmol/blob/master/app/packmol.f90) · [Leitura de precision e padrão nativo](https://github.com/m3g/packmol/blob/master/src/getinp.f90)

A comparação futura deve variar apenas `precision` por caso e seed entre `1e-2`, `1e-6`, `1e-8` e `1e-10`. Fixar versão do binário, threads, composição, restrições, formato, timeout e limites de iteração. Medir duração, ciclos, retorno, timeout, estado do manifesto, fração de saídas aceitas pelo validador e maiores violações observadas. Fases posteriores devem testar um conjunto conhecido de seeds e reportar a dispersão, inclusive tentativas que não passaram. Alterar o default requer evidência de custo e validade e decisão do pesquisador. O valor atual permanece configurável.

## Matriz de testes reais para execução posterior

Os cinco exemplos sintéticos já aceitos com Packmol 20.14.0 cobrem geração e validação básica. Os materiais reais devem ficar em área autorizada, com hashes e manifests de acesso restrito. Os casos abaixo usam rótulos operacionais sem expor dados, seleções ou resultados restritos.

| Grupo | Caso real | Critério de aceitação | Estado |
|---|---|---|---|
| R1 | Soluto original fixo e gota monocomponente. Contagem explícita e contagem derivada da densidade em tentativas separadas. | Contagem correta, fonte fixa, solvente dentro da esfera, hashes e declaração de massa e unidades. | A executar |
| R2 | Distribuição de várias cópias em casca com âncora aprovada. | Cada átomo-alvo obedece aos limites da casca. Registrar distribuição de distâncias por seed e detecção de superposição. | A executar |
| R3 | Uma cavidade/alvo dirigido com moléculas adicionais em casca. | Primeiro bloco móvel satisfaz alvo e casca, demais blocos satisfazem casca. Testar vetor bem definido e o erro para âncoras coincidentes. | A executar |
| R4 | Substituição real com seleção explícita e transformação conhecida. | Composição, mapa de índices, preservação da fonte e distância ao centro de cavidade no referencial de saída. Comparar antes e depois da translação. | Preparação inspecionada. Execução e comparação real pendentes |
| R5 | Resultado histórico rejeitado por violar limite de casca, se o artefato for autorizado. | Validador rejeita com diagnóstico e preserva tentativa e proveniência. | Depende do artefato original |
| R6 | Corrupção controlada de cópia de resultado validado, mudança de configuração e replay em outra tentativa. | Reuso aceita apenas configuração, hashes e geometria compatíveis. Preservar a tentativa anterior. | A executar com cópias em área temporária |
| R7 | R1–R4 com tamanho e densidade representativos, seguidos de um caso maior aprovado. | Medições de custo e validade por precisão e seed, sob orçamento e limites aprovados. | Depende de autorização para execução extensa |
