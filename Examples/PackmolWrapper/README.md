# Exemplos PackmolWrapper

Os templates PDB deste diretório são sintéticos e seguem formato fixo, com símbolos explícitos nas colunas de elemento. Os exemplos usam Packmol 20.14.0 no teste de integração local. Cada caso usa uma seed distinta. Pode-se executar apenas a preparação sem instalar o executável.

```bash
ooccupy Packmol --input Examples/PackmolWrapper/Example_01_spherical_droplet.input --dry-run
ooccupy Packmol --input Examples/PackmolWrapper/Example_01_spherical_droplet.input --prepare --project gota
ooccupy Packmol --input Examples/PackmolWrapper/Example_01_spherical_droplet.input --project gota
ooccupy Packmol --test 1
```

Troque o arquivo ou número para executar outro exemplo. Os cinco casos são independentes. Todos usaram tolerância de separação de 2 Å e terminaram em menos de 0,1 s de processo por caso na execução local.

| Nº | Caso | Geometria e composição | Seed | Validação real |
|---|---|---|---|---|
| 01 | Gota esférica | Soluto fixo de 2 átomos, 10 águas em esfera de raio 8 Å. | 271828 | 32 átomos |
| 02 | Mistura | Mesmo soluto, 6 águas e 3 CO₂ na esfera de raio 8 Å. | 271829 | 29 átomos |
| 03 | Casca | Mesmo soluto, 2 CO₂. Carbonos a 4–8 Å do átomo de serial 10. | 271830 | 8 átomos |
| 04 | Inserção dirigida | Primeiro CO₂ em alvo de raio 1 Å a 6 Å na direção do serial 15, além de um CO₂ de fundo. Ambos em casca de 4–8 Å. | 271831 | 8 átomos |
| 05 | Substituição | Remove a água HOH, cadeia A, resíduo 8. Insere um CO₂ em alvo de raio 1 Å no local do oxigênio removido, com casca de 4–8 Å. | 271832 | 5 átomos |

A validação verifica composição por bloco, sequência de elementos e nomes PDB, geometria interna, coordenadas fixas, restrições e separação intermolecular. PDB usa tolerância de serialização de 0,002 Å e XYZ usa 0,0001 Å. O Packmol Fortran aceita `precision`, com valor padrão de OOCCuPY igual a `1e-10` para a função objetivo do otimizador. Esse controle é independente da separação e da tolerância da validação. [Sintaxe nativa Packmol](https://github.com/m3g/packmol/blob/master/testing/input_files/spherical.inp)

## Gramática de alto nível

Caminhos de arquivos de estruturas são relativos ao input, e `@OOCCUPY_ROOT@` referencia os recursos instalados. Entre aspas, caminhos podem conter espaços. Comentários começam por `# `, `##` ou `;`. O diretório padrão do projeto é `<nome>_packing` no diretório atual. `#PROJECT` resolve caminhos relativos ao input e `--project` pode substituí-lo.

| Diretiva | Argumentos |
|---|---|
| `#INPUT_TYPE` | `geometry ARQUIVO [CX CY CZ]`. Define a primeira estrutura fixa. Centro opcional translada o centroide geométrico. |
| `#FILETYPE` | `pdb` (padrão) ou `xyz`. Todos os arquivos do mesmo packing usam o mesmo formato. |
| `#SEED`, `#REPLICAS` | Inteiros positivos. A réplica de índice zero-based `r` usa `seed + r`. |
| `#TOLERANCE`, `#PRECISION`, `#TIMEOUT` | Separação em Å, precisão da função objetivo e limite em segundos. |
| `#EXECUTABLE`, `#OUTPUT`, `#PROJECT` | Caminho ou nome do executável, nome simples do resultado e diretório de projeto. |
| `#FIXED` | `ARQUIVO`. Acrescenta um bloco fixo preservando coordenadas. Os blocos fixos precedem os móveis. |
| `#MOLECULE` | `ARQUIVO N`, seguido por uma ou mais diretivas `#CONSTRAINT`. |
| `#CONSTRAINT` | `inside box XMIN YMIN ZMIN XMAX YMAX ZMAX [atoms ORDINAL ...]` ou `inside sphere X Y Z R [atoms ORDINAL ...]` ou `outside sphere X Y Z R [atoms ORDINAL ...]`. |
| `#DROPLET` | `ARQUIVO number N RAIO [CX CY CZ]` ou `ARQUIVO density DENSIDADE RAIO [CX CY CZ]`. A densidade inicial tem unidade g/cm³. |
| `#SHELL` | `ARQUIVO N ORDINAL INTERNO EXTERNO atom TIPO VALOR` ou `ARQUIVO N ORDINAL INTERNO EXTERNO point X Y Z`. |
| `#DIRECTED` | `ARQUIVO N ORDINAL DISTÂNCIA RAIO_ALVO TIPO_ÂNCORA VALOR_ÂNCORA atom TIPO_DIREÇÃO VALOR_DIREÇÃO [INTERNO EXTERNO]`. Também aceita `vector X Y Z` no lugar do átomo de direção. |
| `#REPLACE` | `ARQUIVO N ORDINAL RAIO_ALVO TIPO_CAVIDADE VALOR_CAVIDADE TIPO_REMOÇÃO VALORES... [shell TIPO_ÂNCORA VALOR_ÂNCORA INTERNO EXTERNO] [center X Y Z]`. |

Uso de seleção:

- `index` é zero-based. `ordinal` é one-based em relação aos registros atômicos. `serial` é o número presente no campo PDB e deve ser inequívoco.
- A remoção por `residue` recebe `CADEIA NÚMERO INSERÇÃO NOME`; use `""` para uma cadeia ou código de inserção em branco. Pelos demais tipos, passe uma lista de átomos. O átomo da cavidade deve pertencer à remoção. A âncora da casca deve permanecer. O ordinal da molécula inserida sempre usa o template.
- O átomo alvo recebe a casca e, quando presente, a esfera de inserção. Moléculas de fundo requerem uma casca explícita. Misturas requerem quantidades explícitas por espécie.
- Para a estimativa com um único solvente, a API aceita massas molares explícitas em g/mol. A regra subtrai a massa molar do soluto da massa-alvo da esfera, usando 10⁻²⁴ cm³/Å³ e o número de Avogadro.

## API e resultados

`Wrapper.From_Input()` chama os mesmos métodos usados diretamente. `Set_System`, `Add_Molecule`, `Set_Parameters`, `Add_Droplet`, `Add_Shell`, `Add_Directed` e `Replace_Molecule` aceitam dicionários. `Render_Input()` só renderiza. `Write_Input()` prepara uma tentativa e `Run()` executa e valida. `Run_Replicas()` executa as réplicas configuradas. `Run(reuse=tentativa)` verifica assinatura, hashes e geometria antes de devolver um resultado anterior. Uma nova execução cria uma nova tentativa. `Validate(path)` permite verificar um resultado separado contra os critérios do plano em memória.

Cada tentativa tem `input/` com templates e input nativo, `results/` com o PDB ou XYZ e `logs/` com `ooccupy.log`, `packmol.out` e `packmol.err`. `packing_manifest.json` registra a origem dos templates, hashes, composição, transformações, seed, versão quando identificada, comando, estado e validações. Na substituição, o arquivo original é arquivado byte a byte e a lista de ordinais mantém a correspondência com o fragmento removido. Metadados completos de PDB permanecem no original. Packmol pode renumerar seriais e resíduos no arquivo de saída.

A leitura exige um frame PDB ou XYZ simples. PDB com ocupações alternativas exige resolução explícita antes da preparação. Uma sequência de elementos ou nomes idênticos em geometrias simétricas pode tornar algumas permutações indistinguíveis. A inserção dirigida controla a posição de um átomo. A geometria obtida representa condições iniciais para simulação. Questões de equilíbrio, captura e reatividade exigem cálculos posteriores.

Os casos de Zn(His)₂ descritos no handoff foram usados para orientar a generalização. As fixtures locais exercitam os mesmos contratos de aceitação e rejeição com estruturas pequenas. [Implementação de origem](https://github.com/bardenChem/ZnHis2-xTB-MD/blob/268e16cdcf2cd0f9206144a4cdfcc32dad70029c/xtb_md_pipeline.py) · [README de origem](https://github.com/bardenChem/ZnHis2-xTB-MD/blob/268e16cdcf2cd0f9206144a4cdfcc32dad70029c/README.md)
