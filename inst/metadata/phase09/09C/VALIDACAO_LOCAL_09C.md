# Validação local | canonDiscrim 0.8.0.9003

## 1. Conferência dos arquivos

No PowerShell do Windows 11, em uma pasta que contenha os arquivos da entrega:

```powershell
Get-FileHash .\canonDiscrim_0.8.0.9003_09C_source.tar.gz -Algorithm SHA256
Get-FileHash .\canonDiscrim_atlas_40_infographics.pdf -Algorithm SHA256
```

Compare os valores com `SHA256_DELIVERY.txt`. Extraia o pacote com `tar -xzf canonDiscrim_0.8.0.9003_09C_source.tar.gz`. A versão é de desenvolvimento, não release certificado. Preserve o diretório de trabalho anterior.

## 2. Inspeção visual

Abra o PDF, percorra os 40 marcadores e confira títulos, eixos, legendas, símbolos, unidades, legibilidade e proporções. Abra o HTML em navegador offline. Verifique as imagens responsivas e os vínculos do índice. Na coleção de vinhetas, abra `HTML/index.html` e confira os 22 arquivos. Os HTMLs são prévias sem execução R. Use o índice CSV para localizar a figura e a função correspondente. As fontes SVG podem ser editadas em editor vetorial; preserve o texto, a proveniência e o controle de interpretação.

## 3. Regeneração opcional em Python

Com Python 3, Pillow, PyMuPDF e CairoSVG instalados e DejaVu Sans disponível no sistema, execute da raiz do pacote extraído:

```powershell
python -m pip install pillow pymupdf cairosvg
python tools/build_infographics_09C.py --svg-dir ../regenerated --atlas ../regenerated_atlas.pdf
python tools/validate_infographics_09C.py --out ../asset_checks.json
```

CairoSVG pode exigir instalação separada da biblioteca Cairo no Windows. Se necessário, configure `CANONDISCRIM_FONT_DIR` com a pasta das fontes DejaVuSans.ttf e DejaVuSans-Bold.ttf instaladas localmente. Não há distribuição de fontes na entrega. Diferentes renderizadores e versões de fonte podem alterar os bytes do PDF, sem implicar alteração do conteúdo. O SVG gerado deve manter o mesmo conteúdo e geometria. Para reproduzir as prévias de leitura, instale Pandoc e execute `python tools/render_vignette_previews_09B.py --out ../html_previews`. O gerador também admite `--meta` para indicar a pasta que contém `infographic_content.txt` e `data/`.

## 4. Execução R

Utilize o protocolo anterior `inst/metadata/phase09/09AB/VALIDACAO_LOCAL_08E09AB.md`, caso presente, ou o documento da entrega 08E09AB. Na raiz do pacote, execute `Rscript tools/run_local_01C.R` e as verificações específicas posteriores de acordo com seus protocolos. Confirme instalação de dependências, execução de exemplos e testes, comparação com backends e construção das vinhetas. Não substitua os testes R pelas verificações Python. Com `rmarkdown`, `knitr`, Pandoc e dependências opcionais instalados, execute `Rscript tools/validate_09B.R` segundo o protocolo anterior. Verifique todas as seções novas das vinhetas renderizadas, incluindo as imagens relativas. Execute `R CMD build` e `R CMD check --as-cran` sobre o pacote construído e registre falhas e avisos. Mantenha as limitações inferenciais nos materiais; caso encontre divergência, corrija a fonte e regenere os ativos antes do lançamento.
