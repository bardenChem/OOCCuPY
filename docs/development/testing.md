# Testes e regressões científicas

```bash
python -m pip install -e '.[dev]'
python -m pytest --collect-only
python -m pytest -m 'not requires_pdynamo and not requires_xtb and not requires_packmol and not slow'
python -m pytest -m requires_packmol
python -m pytest Tests/automated/regression/pdynamo
```

A coleta padrão usa `Tests/automated/`. Os arquivos em `data/` são reutilizados e as saídas dos testes são gravadas em `tmp_path`. As fixtures cobrem caminhos, estruturas, arquivos AMBER, referências e executáveis simulados. Dependências de backends são avaliadas nos testes opcionais. Erros de importação de backends instalados e falhas de execução continuam visíveis.

`.github/workflows/tests.yml` instala o pacote, verifica a CLI e um dado distribuído fora do checkout, instala em modo editável, coleta os testes e executa a seleção rápida. Os jobs usam runner Linux hospedado pelo GitHub e permissão de leitura do conteúdo.

## Scripts históricos

`ooccupy pDynamo --test N` executa um script numerado, e `--tests` executa a série em ordem. O diretório padrão é `ooccupy-tests/pDynamoWrapper` sob o cwd. Use `--project` para definir uma raiz de trabalho que já contenha os estágios requeridos em `Tests/pDynamoWrapper/`. A CLI copia os arquivos de `data/` para essa raiz na primeira execução. Cada subprocesso guarda os logs nativos em uma pasta própria.

O script 11 aceita `-print` quando executado diretamente e requer as geometrias do teste 05 para executar o workflow. Os scripts 03 e 04 propagam falhas nas dependências, e o 02 inclui testes com ORCA e PySCF depois dos semiempíricos. Scripts de otimização, MD, scans, NEB e umbrella podem ser custosos. O launcher histórico `Run_All.py` também usa o runner compartilhado e respeita `OOCCUPY_WORK_ROOT`. Com lançamento direto sem a variável ele mantém o layout histórico na raiz instalada.

## Revisão 1

| Caso | Evidência e verificação |
|---|---|
| REG-01 | 18 átomos, 6 C e 12 H. Ordem e coordenadas verificadas com fixture extraída do XYZ existente e via API pDynamo. |
| REG-02 | AM1, carga 0, multiplicidade 1, convergência SCF padrão. No fork, wrapper −155,3624743535 kJ/mol e API direta −155,3624743521 kJ/mol. O diagnóstico repetiu `Set_System` para os seis Hamiltonianos do script 02 e confirmou o valor configurado e uma energia para cada um. |
| REG-03 | 7TIM AMBER com 26.110 átomos e 7.687 resíduos. Ordem, coordenadas, identidades e energia comparadas com a API direta. Energia no fork −247.891,7731062788 kJ/mol. |
| REG-04 | Pruning a 25 Å em torno de `*:LIG.248:C02`, com inclusão dos componentes inteiros. O fork preservou 6.191 átomos e a seleção `*:LIG.248:*` contém 15 átomos. O teste compara a correspondência antes e depois. Esse estágio faz seleção geométrica. Carga e multiplicidade são verificadas separadamente na configuração eletrônica AM1. |
| REG-05 | Configuração de teste reduzida de cinco iterações de gradiente conjugado para o ciclohexano AM1. Critério RMS 0,1 kJ/(mol Å). O fork registrou 5 iterações, 11 avaliações, estado não convergido e energia final −161,2140803069 kJ/mol. Coordenadas e relatório estão no JSON candidato. |

As medições candidatas estão em [pdynamo_candidates.json](../../Tests/automated/fixtures/pdynamo_candidates.json), com hash dos inputs, parâmetros, backend, energia e unidade. A configuração do fork foi medida com um thread OpenMP e OpenBLAS. A correlação ao vivo usa o mesmo backend para o wrapper e a API direta. A tolerância inicial de 10⁻⁴ kJ/mol cobre a diferença observada, da ordem de 10⁻⁹ kJ/mol em AM1, e a tolerância de 10⁻⁵ Å cobre discrepâncias de ponto flutuante no trajeto curto. Para comparações entre builds, valide a dispersão antes de promover tolerâncias. A energia AMBER ainda exige uma tolerância proposta a partir de múltiplos builds.

Referências numéricas continuam `pending_approval`. O teste que exigiria uma referência AM1 fixa é ignorado explicitamente até aprovação. Os testes de comparação ao vivo e de preservação estrutural já funcionam como verificações automatizadas. Logs de MD longa, NEB, trajetórias extensas, refinamento, umbrella e o futuro sequencial 1D ficam para uma expansão da suíte.
