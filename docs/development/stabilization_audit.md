# Auditoria inicial do ciclo de estabilização

Checkout inicial em `master`, commit `594da459082113fce6832674d3cc9dffd1b8afb2`. O rastreamento local aponta `origin/HEAD` para `origin/master`. A branch dedicada foi criada a partir desse estado.

`git status --short --branch` retornou 0 e mostrou alterações do pesquisador em `Example_1c_load_amber_prune_fix.input`, `Examples/pDynamoWrapper/output.txt`, `RelaxedScan.py` e `pDynamoWrapper.py`, além de configurações do editor, READMEs, caches e resultados científicos sem rastreamento. `git log -5 --oneline` retornou 0 e exibiu 594da45, 88c9823, 4308499, e2833b7 e daf1725.

| Comando ou inspeção | Resultado observado |
|---|---|
| `python --version` e `python -m pip --version` | 0, Python 3.11.2 e pip 23.0.1 |
| `python -m pip list` | 0, NumPy 2.4.4, SciPy 1.17.1, Matplotlib 3.10.9, pandas 3.0.2, PyYAML 6.0.3, PySCF 2.13.0, Cython 0.29.32, pymp-pypi 0.5.0 |
| Importação de pCore, pBabel, pMolecule e pSimulation | Sucesso usando o fork em `/home/usuario/pDynamo3`, HEAD 7c872c9 |
| Descoberta de executáveis | gcc, gfortran e git disponíveis. xTB e Packmol ausentes do PATH |
| `python OOCCuPY.py --help` | 0. Carregou Matplotlib, emitiu mensagem de CuPy e criou cache temporário |
| `python -m pytest --collect-only` | 1. pytest ausente |
| `git ls-remote` das duas referências | DNS negado no sandbox. Com acesso autorizado, HEAD oficial 6b28dd8958e1a705fcdca130f4ab862a8af8de82 e origem Packmol 268e16cdcf2cd0f9206144a4cdfcc32dad70029c |

## Inventário observado

- `OOCCuPY.Interface` instancia `Tee`, abre `output.txt` em modo de truncamento e troca stdout globalmente. `_run_subprocess_real_time`, `MD_prep_handler` e `QM_input_handler` não executam trabalho. O import de `Wrapper` no topo impede a independência da CLI. A seleção numérica já conhece os nomes descritivos.
- `OOCCuPYConfig` lê YAML e cria configuração pessoal na primeira consulta. Alguns getters tratam chaves aninhadas como chaves literais. `setup.py` tem hooks que escrevem na home e copia diretórios. `pyproject.toml` só contém o build system, e `requirements.txt` inclui argparse.
- `Wrapper.From_Input` interpreta diretivas iniciadas por `#`, expande `@OOCCUPY_ROOT@` e encaminha para `Set_System`, `Run_Simulation`, `Run_Analysis` e `SaveSystem`. Diretivas truncadas podem gerar IndexError. Há alterações locais nesse arquivo.
- `SimulationSystem` carrega estruturas, topologias e coordenadas, aplica modelos e seleções. `Simulation`, `GeometrySearcher`, `RelaxedScan`, `UmbrellaSampling`, `PotentialOfMeanForce` e `EnergyRefinement` controlam protocolos. `Analysis`, `EnergyAnalysis` e `TrajectoryAnalysis` consomem energias, trajetórias e logs de cálculo. Há fallbacks amplos cujo efeito científico requer caracterização.
- `DebugLogger` guarda um logger por nome, reutiliza diretórios de forma incorreta e pode bloquear DEBUG no nível do logger. `FunctionLogger` formata argumentos mesmo sem DEBUG. `GeometrySearcher` é consumidor operacional. `WriteQMLog` escreve resultados eletrônicos. Os construtores de `LogFile` são placeholders, e a classe está exportada. Os logs de otimização, scan, PMF, trajetória e resultados eletrônicos possuem consumidores próprios.
- `Structure.xyz_class.xyz_parser` e `Structure.pdb_class` mantêm APIs históricas de estrutura. Os novos wrappers precisam de leitura estrita de frame único, ordem atômica e seleção explícita, pois as APIS históricas abrangem trajetórias e têm suposições de formato diferentes.
- `MD_tools` contém componentes AMBER/GROMACS e análise, com comandos de shell, redirecionamentos e caminhos fixos. `QM_inputs` contém geradores e parsers ORCA/GAMESS/MOPAC, com chamadas de shell e efeitos de importação em módulos históricos. `MopacQCMMinput` executa comandos nativos. Esses fluxos precisam de testes específicos antes da migração.
- `Tests/pDynamoWrapper/Run_All.py` enumera os 21 scripts primários e verifica o retorno, mas assume o cwd do chamador. O teste 11 acessa `sys.argv[1]` sem guarda. Há dependências de estágios e erros ocultados por scripts 03 e 04. O teste 02 atualiza Hamiltoniano em cada iteração e chama `Set_System`, seguido por ORCA, PySCF e ab initio. A inspeção estática não confirma quais cálculos terminaram.
- O handoff `packmol_zn_his2_ooccupy_handoff.md` foi localizado em Downloads. Os casos de 702 átomos e as distâncias citadas nele são históricos. A validação local usará estruturas sintéticas enquanto os resultados originais não forem recuperados.

## Revisão 0

Sequência de mudanças proposta para os commits locais: auditoria, suíte e regressões, infraestrutura compartilhada, CLI e empacotamento, bootstrap e CI, Packmol, xTB, documentação. Os testes de contrato serão executados antes do lote completo.

O maior risco científico está em alterar seleção ou ordenação atômica, coordenadas, unidades, formatos consumidos por parsers ou resultados usados como referência. O código legado de simulação e os escritores científicos ficam fora da migração operacional direta. A compatibilidade de recursos PySCF/PDB depende da inspeção do oficial e do fork. As baselines numéricas exigem aprovação do pesquisador. O layout isolado será adotado nos wrappers novos e avaliado separadamente no pDynamo.

### Verificações posteriores à abertura da branch

Foi possível consultar cópias das duas revisões de referência em diretórios temporários. Os blobs de `xtb_md_pipeline.py` e `README.md` do ZnHis2-xTB-MD são `c412d2f37fea930de7d5beb78a040afb9fccaf0f` e `41d805c4f41a38d6cbb76fed91334869a90700eb`, iguais aos do handoff. A origem contém o PDB de entrada `T4_IV_open_medoid_full.pdb` e o template `co2.pdb`. Os produtos e logs específicos da substituição HOH88 citados no handoff ficaram sem verificação. Foi adotada uma fixture sintética para essa família de testes.

A primeira coleta em ambiente virtual expôs imports nos `__init__.py` da raiz e de `Tests`. A execução também mostrou colisão do nome `OOCCuPY` entre o módulo da CLI e o diretório do checkout. Imports de inicialização foram ajustados e pytest usa o modo `importlib`. O smoke test adicional identificou o exemplo em nível de módulo em `Structure/pdb_class.py`, que tentava ler um PDB fictício por import. Ele passou para a execução direta do módulo.

O conteúdo de `QM_inputs/OrcaModule.py` inclui um comando histórico comentado para instalação. A execução ativa usa imports absolutos em utilitários como `QM_inputs/OrcaScripts.py` e `MD_tools/md_prep.py`, que ainda dependem de organização local e, para preparação MD, ParmEd e binários externos. Foram migradas mensagens operacionais sem alterar essa semântica. Uma reformulação dos utilitários requer testes por workflow.
