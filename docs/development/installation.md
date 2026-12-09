# Instalação e compatibilidade

`pyproject.toml` define metadados, dependências, entry point, descoberta de módulos e dados. A versão é lida de `core.__version__`. Use Python 3.11 ou mais recente para a instalação mínima. A CI deste ciclo utiliza Python 3.11. O bootstrap completo foi validado com CPython 3.11.2 em Debian Linux x86_64.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
```

A distribuição mínima inclui PyYAML. Os extras `pdynamo` e `analysis` instalam dependências científicas Python. O extra `pyscf` instala PySCF. Packmol, xTB e outros programas externos são disponibilizados pelo ambiente do usuário.

## Instalação completa

```bash
python install_ooccupy.py --prefix /caminho/ooccupy-completo
```

Use um checkout do OOCCuPY, Git, compilador C, cabeçalhos da versão de Python selecionada, suporte a `venv` e acesso ao PyPI e ao GitHub. O bootstrap cria seu próprio ambiente virtual, instala OOCCuPY com `[pdynamo]` e instala Cython 0.29.x para a compilação oficial. A revisão fixada é `6b28dd8958e1a705fcdca130f4ab862a8af8de82`. A compilação chama `installation/Install.py -f`, conforme o upstream. O bootstrap confirma a origem dos imports em processo independente, importa o wrapper e publica `installation.json`. A ativação usa o comando `source` impresso pelo instalador e define `PDYNAMO3_HOME`, `PDYNAMO3_PARAMETERS`, `PDYNAMO3_SCRATCH`, `PDYNAMO3_PYTHONCOMMAND`, `PDYNAMO3_STYLE`, `PYTHONPATH` e `PATH` no shell atual. [Instalação oficial](https://github.com/pdynamo/pDynamo3/blob/6b28dd8958e1a705fcdca130f4ab862a8af8de82/README.md#installation-instructions)

Um prefixo com instalação verificável é reutilizado. Tentativas malsucedidas ficam no prefixo, com logs completos em `install-*/logs/`. O bootstrap usa o código de retorno e os imports porque o instalador oficial trata internamente alguns `ValueError`. Cada tentativa de compilação tem uma árvore própria. A home e os arquivos de inicialização do shell ficam fora do fluxo.

Para selecionar uma instalação própria já compilada no mesmo ABI Python:

```bash
python install_ooccupy.py --prefix /caminho/ooccupy-completo --pdynamo-path /caminho/pDynamo3
```

A alternativa precisa dos mesmos recursos de pDynamo3 e mantém sua árvore de origem. Para workflows PySCF com Molden, instale o extra `pyscf` no ambiente do usuário que executará o wrapper.

## Oficial e fork

O exame comparou os arquivos fonte do oficial fixado e do fork local no commit `7c872c9fa1298e9d0981888f5c3d9f08c0276ad1`.

| Funcionalidade | Oficial | Fork | Impacto no OOCCuPY |
|---|---|---|---|
| PDB e números de série do átomo | O leitor usa cinco colunas de serial e distingue as opções de campo de código de inserção. | Mesmo layout nesse ponto. | Seriais decimais com cinco dígitos não justificam por si só instalar o fork. |
| Numeração de resíduos PDB | O escritor tem layout alternativo que usa até cinco posições para resSeq com supressão do código de inserção. | O escritor inspecionado é idêntico. | O recurso depende da opção de formato e difere de aumentar o campo do serial atômico. |
| Nomes duplicados no mesmo componente | A leitura procura o átomo pelo rótulo na hierarquia e trata dados alternativos. | `ParseAtom` acrescenta contadores para renomear nomes repetidos no mesmo componente. | Estruturas dependentes dessa renomeação exigem o fork e uma checagem da seleção atômica. |
| PySCF | Inclui classes PySCF e QC/MM no add-on. | Modifica a construção de modelos, adiciona caminhos GPU e `molden_name`. | OOCCuPY carrega o add-on só ao solicitar PySCF. O fluxo histórico com Molden exige a capacidade específica do fork. |
| Molden e pós-processamento eletrônico | O add-on examinado não consome `molden_name` em `_CheckOptions`. | Consome `molden_name` e chama `molden.dump_scf`, com conversão CPU no caminho GPU. | O wrapper diagnostica explicitamente a ausência durante a chamada do fluxo PySCF. O escritor `WriteQMLog` é preservado. |

[Leitor PDB oficial](https://github.com/pdynamo/pDynamo3/blob/6b28dd8958e1a705fcdca130f4ab862a8af8de82/pBabel/PDBFileReader.py) · [Leitor PDB do fork](https://github.com/bardenChem/pDynamo3/blob/7c872c9fa1298e9d0981888f5c3d9f08c0276ad1/pBabel/PDBFileReader.py) · [Add-on PySCF oficial](https://github.com/pdynamo/pDynamo3/blob/6b28dd8958e1a705fcdca130f4ab862a8af8de82/addOns/pySCF/QCModelPySCF.py) · [Add-on PySCF do fork](https://github.com/bardenChem/pDynamo3/blob/7c872c9fa1298e9d0981888f5c3d9f08c0276ad1/addOns/pySCF/QCModelPySCF.py)
