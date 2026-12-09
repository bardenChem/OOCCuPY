# OOCCuPY

OOCCuPY é uma biblioteca Python orientada a objetos e uma CLI para preparar, executar e analisar cálculos de química computacional. O pDynamoWrapper reúne os workflows históricos de MM, QM/MM, minimização, dinâmica, scans, umbrella sampling, refinamento e análise. O PackmolWrapper prepara e valida geometrias iniciais. O xTBWrapper valida entradas, prepara argumentos e consulta a versão do executável.

## Instalação

Em um checkout, com Python 3.11 ou mais recente:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install .
ooccupy --version
ooccupy --help
```

Para desenvolvimento, use `python -m pip install -e '.[dev]'`. A instalação mínima usa PyYAML e distribui dados, exemplos, scripts numerados e a CLI. `.[pdynamo]` instala os auxiliares Python do pDynamoWrapper. `.[pyscf]` adiciona PySCF para instalações compatíveis e `.[analysis]` adiciona dependências de análise legada.

A instalação completa verificada em Linux com Python 3.11 usa um ambiente separado e compila uma revisão identificada do pDynamo3 oficial. Execute o bootstrap a partir do checkout e ative o caminho informado na última linha.

```bash
python install_ooccupy.py --prefix "$PWD/.ooccupy-full"
```

Uma instalação alternativa compilada pode ser selecionada com `--pdynamo-path /caminho/para/pDynamo3`. Também é possível ativar previamente uma instalação própria e instalar `.[pdynamo]` em seu ambiente. Consulte as diferenças de PDB e PySCF no [guia de instalação](docs/development/installation.md).

## CLI

```bash
ooccupy config --paths
ooccupy pDynamo --input Examples/pDynamoWrapper/Example_1_load_geometry.input --proj_folder geometria
ooccupy Packmol --input Examples/PackmolWrapper/Example_01_spherical_droplet.input --dry-run
ooccupy Packmol --input Examples/PackmolWrapper/Example_01_spherical_droplet.input --project gota
ooccupy xTB --input Examples/xTBWrapper/Example_01_cyclohexane_prepare.input --prepare
```

- Help e versão funcionam sem instalar pDynamo3, Packmol ou xTB. `mdtools` e `QM_inputs` são comandos reservados.
- `--dry-run` mostra o input nativo Packmol ou os argumentos xTB após validação. `--prepare` arquiva os inputs em uma nova tentativa. A execução efetiva do Packmol requer `packmol` no PATH ou um caminho no input. Protocolos científicos xTB produzem erro explícito.
- `ooccupy pDynamo --test 11`, `ooccupy Packmol --test 1` e `ooccupy xTB --test 1` executam os scripts numerados correspondentes. `--tests` executa a série de cada wrapper e para na primeira falha. Os exemplos pDynamo avançados exigem dados de estágios anteriores e alguns exigem backends externos. Veja [testes e regressões](docs/development/testing.md).
- `ooccupy -v --debug-log …` habilita diagnósticos. O log operacional é `ooccupy.log` no projeto indicado por `--project` ou no diretório atual quando nenhum projeto é informado. `-o arquivo` escolhe outro destino. Uma consulta sem escrita com `--dry-run` só cria log se solicitado explicitamente. `config --setup` inicializa a configuração pessoal quando solicitado. Veja [execução, logging e códigos de saída](docs/development/execution.md).

## API Python

```python
from PackmolWrapper import Wrapper

packing = Wrapper("gota")
packing.Set_System({"Input_Type": "geometry", "pdb_file": "solute.pdb"})
packing.Add_Droplet({"template": "water.pdb", "radius": 12.0, "number": 40})
packing.Set_Parameters({"filetype": "pdb", "seed": 271828})
result = packing.Run()
print(result.output_path, result.validation.atom_count)
```

O PackmolWrapper também prepara misturas com composição explícita, inserções em casca, inserções direcionadas e substituições com seleção explícita de fragmentos. São condições iniciais geométricas. Veja a [gramática, os exemplos e as limitações de Packmol](Examples/PackmolWrapper/README.md).

```python
from xTBWrapper import Wrapper

project = Wrapper.From_Input("Examples/xTBWrapper/Example_01_cyclohexane_prepare.input")
plan = project.Prepare()
print(plan.command)
```

Veja a [gramática e os limites da preparação xTB](Examples/xTBWrapper/README.md). A arquitetura dos wrappers e os próximos protocolos estão descritos no [relatório do ciclo](docs/development/stabilization_report.md).

## Testes

```bash
python -m pytest --collect-only
python -m pytest -m 'not requires_pdynamo and not requires_xtb and not requires_packmol and not slow'
```

O workflow GitHub Actions usa essa seleção em Linux para push em `master`, pull requests e execução manual. Os testes opcionais validam backends reais quando disponíveis. Os scripts em `Tests/pDynamoWrapper/` são workflows históricos e executam separadamente.

Veja o [checkpoint de estabilização](docs/development/stabilization_progress.md) para o estado da integração e as verificações pendentes.

## Licença e citação

OOCCuPY é distribuído sob a [Mozilla Public License 2.0](LICENSE).

```bibtex
@software{ooccupy2024,
  title = {OOCCuPY: Object-Oriented Computational Chemistry in Python},
  author = {Grillo, Igor Barden},
  year = {2024},
  url = {https://github.com/bardenChem/OOCCuPY}
}
```

[Repositório e contribuições](https://github.com/bardenChem/OOCCuPY) · [Relatar problemas](https://github.com/bardenChem/OOCCuPY/issues)
