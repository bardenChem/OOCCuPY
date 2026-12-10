# Revisão pós-estabilização para integração

## Reconciliação Git e CI

O fetch de `master` e da branch publicada confirmou a base comum `594da45`, `origin/master` em `6d64cb1` e a branch de desenvolvimento publicada em `d554dcc`. `git rev-list --left-right --count origin/master...HEAD` retornou `1 13`. A simulação em três vias com `git merge-tree` mostrou uma única alteração proveniente da master e sem conflito textual.

No commit `6d64cb1`, `MD.__init__` muda `saveFormat` de `None` para `".dcd"`. `MD.Finalize` passa a pedir a conversão da trajetória produzida para DCD. O efeito observável é um arquivo adicional e uma etapa adicional de I/O, incluindo a possibilidade de colisão de nomes e de falha quando a trajetória de origem não existe. A inicialização, o integrador, o passo de tempo e as coordenadas permanecem definidos pelo código existente. O construtor de MD lê esse padrão diretamente. O teste proposto usa uma trajetória mínima ou um `Duplicate` simulado, checa caminho de fonte/destino e verifica o comportamento com trajetória ausente e com DCD preexistente.

Para incorporar o commit após a revisão, salvar os arquivos aprovados em commits locais na branch publicada, conferir o índice e só então integrar `origin/master` nessa branch por merge preservando a ancestralidade. A branch de destino do merge local é a de desenvolvimento.

```bash
git fetch origin master development/stabilization-infrastructure
git switch development/stabilization-infrastructure
git status --short
git merge --no-ff origin/master
python -m pytest -m 'not requires_pdynamo and not requires_xtb and not requires_packmol and not slow'
```

O workflow em `origin/development/stabilization-infrastructure` tem o mesmo blob do arquivo local. Ele usa Ubuntu hospedado, Python 3.11, permissões somente de leitura, instalação normal e editável, smoke do wheel, coleta e suíte rápida. O gatilho de push é restrito a `master`. Um PR draft com destino a `master` gera o evento `pull_request`; a consulta ao GitHub não retornou PR com esse par de branches nem execução `pull_request` para o HEAD publicado consultado. O workflow também não estava presente em `origin/master` no momento da verificação, então o caminho preparado é o evento do PR. [Workflow publicado](https://github.com/bardenChem/OOCCuPY/blob/d554dcc58ea8b89c1637e1a59ff7cd55a595cbe1/.github/workflows/tests.yml)

Após autorização para publicar, confira o conteúdo dos commits, envie a atualização por fast-forward e abra o draft pela interface do GitHub ou pelo CLI autenticado.

```bash
git log --oneline origin/development/stabilization-infrastructure..HEAD
git diff --stat origin/development/stabilization-infrastructure..HEAD
git push origin development/stabilization-infrastructure
gh pr create --repo bardenChem/OOCCuPY --draft --base master \
  --head development/stabilization-infrastructure --title 'Estabilização da infraestrutura OOCCuPY' \
  --body 'Revisão do runner, logging, regressões e wrappers. Evidências e decisões pendentes em docs/development/stabilization_progress.md.'
gh pr checks --repo bardenChem/OOCCuPY --watch
```

## Alterações em d554dcc para decisão do pesquisador

| Alteração | Consequência observada no código | Decisão e teste proposto |
|---|---|---|
| `Wrapper.SaveSystem` | Sem nome explícito, agora usa sempre os caminhos do nome-base. O código anterior tentava encontrar sufixos distintos quando existiam saídas, com um contador que podia deixar o PDB e PKL com sufixos diferentes. O ramo que recebe nome explicitamente já usava os nomes diretos. Ambos passam o destino a `ExportSystem`. | Escolher política padrão para colisões e se um nome explícito autoriza substituição. Com exportador simulado e `tmp_path`, testar dois saves, colisão em apenas uma extensão, alinhamento do par PDB/PKL e falha do segundo exportador sem afetar o par já existente. Qualquer sobrescrita intencional deve ser opt-in. |
| `RelaxedScan.SetReactionCoord` | Guarda o incremento da última coordenada adicionada em `SCAN.DINCREMENT` e imprime a coordenada. A busca no código não encontrou consumidor da propriedade. Os caminhos 1D/2D leem `self.RCs[i].increment`. Em 2D o valor escalar torna-se o da segunda coordenada. | Confirmar se o escalar e a impressão são desejados. Testar registro de dois eixos com passos de magnitude e sinal distintos, incluindo reversão e unidades apropriadas (Å para distância, graus para ângulo, conforme os parâmetros de entrada). Espionar a construção dos alvos no caminho de scan para verificar sequência de passos nos dois eixos. |
| Diretiva `#MOPAC_PATH` | O parser transporta o primeiro token para `software_path`. `Simulation` lê o parâmetro no ramo de refinamento MOPAC e encaminha para `RunMopacSMO`. Caminhos com espaços são truncados pela tokenização e o executor legado concatena argumentos em uma chamada a `os.system`, com fallback fixo para caminho inexistente. | Confirmar o contrato de executável, incluindo PATH, espaços e falha explícita. Testar com caminho e backend simulado, cobrindo encaminhamento e fallback. Migrar a execução em mudança isolada, preservando cwd e formatos do MOPAC. |
| Exemplo AMBER 1c | Retirar `#SPHERICAL_PRUNNING` e `#FIXED_ATOMS` transforma o caso em carregamento do sistema completo. A contagem de átomos, a seleção móvel, a saída e o custo podem diferir do exemplo de pruning. | Confirmar qual demonstração o exemplo deve representar. Se ambas forem úteis, mantê-las como exemplos independentes e testar contagem e seleção em cada caso. |
| `Examples/pDynamoWrapper/output.txt` | O diff remove a maior parte da saída anterior. Trata-se de artefato do launcher antigo. A suíte atual usa fixtures separadas. | Decidir entre manter o artefato como registro histórico e aposentar o arquivo em mudança futura. Se servir como referência, registrar comando, versão, sistema e política de atualização. |

A revisão deixou esses cinco itens em seu estado publicado. [Regressões para aprovação](regression_approval.md)

## Inventário de diagnósticos operacionais

O roteamento nesta rodada cobre os loggers padrão dos namespaces OOCCuPY no contexto ativo e mantém os handlers do aplicativo hospedeiro. A lista abaixo identifica pontos ainda legados por inspeção estática. Cada migração deve distinguir diagnóstico de saída usada por scripts ou parsers.

| Área | Chamadas operacionais a revisar | Tratar à parte |
|---|---|---|
| pDynamo | `print` de configuração e progresso em `Simulation.py`, `SimulationSystem.py`, `MolecularDynamics.py`, `GeometrySearcher.py`, `RelaxedScan.py`, `ReactionCoordinate.py`, `UmbrellaSampling.py`, `EnergyRefinement.py` e `TrajectoryAnalysis.py`. `MopacQCMMinput.Execute` usa `os.system`. | Tabelas de termos de energia, superfícies, Molden, `WriteQMLog`, registros nativos do backend, resumos usados externamente. |
| Estruturas | `Structure/pdb_class.py` e `xyz_class.py` ainda têm exibições de estatísticas e utilitários legados. | API que imprime informações por solicitação e serializadores de estrutura. |
| Preparação e análise MD | `MD_tools/md_prep.py`, `amber_module.py`, `gmx_module.py` e `md_analysis.py` têm comandos externos, progresso e alertas. | Entrada, redirecionamentos, nomes de artefatos e dependências dos programas legados. |
| Entradas e análise QM | `OrcaModule.py`, `OrcaScripts.py`, `gamessmodule.py`, `runmops.py`, `mopac_out.py` e `fmo_out.py` têm diagnósticos impressos e chamadas externas. | Geradores, parsers, logs científicos e processos cujo cwd/redirecionamento faz parte do contrato. |
| CLI e novos wrappers | Help, versão, dry-run e caminhos de resultado são saídas de interface. ProcessRunner preserva stdout e stderr nativos. | Scripts que consomem stdout da CLI. |

## Conteúdo a recuperar do README anterior

A comparação com `git show 594da45:README.md` encontrou tutoriais, mapa de módulos, catálogo de exemplos e diagnósticos que saíram da página inicial. A recuperação deve partir das implementações e dos exemplos atuais. Alguns snippets históricos citavam símbolos diferentes dos existentes, como `MDSimulation`, `PDB` e `ORCA_input`. O código atual contém `md_prep`, `protein` e componentes ORCA especializados.

| Conteúdo útil do README histórico | Documento proposto | Como recuperar |
|---|---|---|
| Primeiros passos Python, carregamento de estruturas, setup AM1, otimização MM e parâmetros de MD | `docs/guides/pdynamo_workflows.md` | Começar por `Wrapper.From_Input` e `Set_System`. Usar exemplos 1–3 com o código verificável e especificar entradas, diretórios e outputs. |
| Umbrella existente, scans, refinamento, reação e análise de trajetórias | `docs/guides/pdynamo_advanced.md` | Catalogar exemplos históricos, requisitos, unidades e duração esperada. Registrar versões e lacunas de teste de cada etapa. |
| Geração e parsing para MOPAC, GAMESS, ORCA e FMO | `docs/legacy/qm_inputs.md` | Mapear símbolos reais, dependências, comandos e formatos. Validar exemplos pequenos antes de publicar. |
| Preparação AMBER/GROMACS e análise estrutural com PDB/XYZ | `docs/legacy/md_tools.md` e `docs/guides/structures.md` | Documentar `amber_mod`, `min_prot`, `md_prep`, `Geometry` e os leitores legados. Rotular separadamente rotinas validadas e utilitários dependentes do ambiente. |
| Mapa de módulos, dados de exemplo, problemas comuns, configuração e bibliografia | `docs/guides/example_index.md` e guias existentes de instalação e testes | Mapear dados, módulos, exemplos, compatibilidade de backends e erros atuais. Preservar a citação e a licença no README curto. |
