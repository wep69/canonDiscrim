# canonDiscrim: subfase 02A

Versão de desenvolvimento 0.1.1.9001, derivada da fonte 0.1.1 (01E), cujo SHA-256 foi conferido. Destino: 0.2.0. Estado: implementação e validação estática concluídas; validação dinâmica pendente.

## Implementação

- `R/utils.R`: cálculo independente de T a partir do centro global ponderado; E e H computados por resíduos e centros de grupo; rejeição explícita de grupo sem massa positiva e de SSCP não finita. Médias usam pesos normalizados antes da soma. A simetrização evita somar dois elementos de grande magnitude antes da divisão.
- `R/sscp.R`: `cda_sscp()` e `cda_matrix_diagnostics()`, com versão de esquema, proveniência, matrizes empíricas H/E/T, H/E usadas no ajuste, E estimada antes de regularização quando disponível, massas grupais e divisor nominal. O número de condição usa espectro relativo à escala e é infinito para matriz não positiva definida na tolerância informada. Inclui ordem, posto, erros relativos de simetria e fechamento, limites espectrais e verificação de posto H <= G-1.
- `R/core.R`: anexa `sscp` nos três caminhos (clássico/regularizado, esparso, resistente), mantendo `cda_matrices()` e campos legados. Para objetos antigos, reconstrói o SSCP empírico dos dados e pesos retidos. No esparso, H/E usados são NULL, pois a geometria não é um problema generalizado H/E. No resistente, H/E usados são estimadores, não SSCP empíricas; o E pré-ridge só pode ser recuperado em novos ajustes.
- Dois novos exports, ambos documentados com três exemplos contrastantes. Sem dependências novas.

## Contrato e decisões

A decomposição empírica usa pesos de caso, inclusive frequências combinadas; T é independente de H+E. O erro de fechamento é o máximo absoluto da diferença após dividir as três matrizes pela maior magnitude de elemento das três. A escala de cada diagnóstico espectral é o máximo absoluto de seus elementos; o corte de posto é a tolerância relativa multiplicada pela maior magnitude espectral. A definitude inclui a verificação de simetria. Os divisores são nominais, sem autorização inferencial.

O accessor legado não muda de significado: no método resistente, seus campos continuam associados ao estimador. Use `cda_sscp()` para separar a geometria empírica. Os objetos de CDA por termo são explicitamente recusados até 02E. A presença de pesos em rotas resistente e esparsa é registrada em notas; não representa suporte ponderado desses estimadores. A validação de comprimento original dos pesos, integralidade de frequência e exclusão de linhas de peso zero é da 02C; a validação espectral e do estimador é das 02B e 02D. Não se corrigiu ainda a reconstrução HE, nem se implementaram contribuições ou bootstrap.

## Evidências efetivamente obtidas

- Validador estático: 141/141.
- Regressão do validador: 5/5.
- Validador de contratos documentais: 64/64.
- Referencial matemático independente 02A: 20/20 (NumPy/SciPy, dados iris e exemplo exato).
- Referencial 01B: 20/20, reexecutado.
- Nove novos casos `test_that` redigidos. Os testes de proveniência esparsa/resistente utilizam metadados sintéticos e não executam os backends opcionais. Todos os testes R, exemplos, instalação e R CMD check continuam pendentes. A validação estática não é parser R e os referenciais Python não executam o código do pacote.

## Riscos

R15 parcialmente tratado (massa nula); R17 parcialmente tratado (distinção das matrizes). R01 permanece aberto, pois HE ainda não usa o novo accessor. R18 permanece aberto. Os gates de release da 01E permanecem não aprovados. A mudança do condicionamento pode alterar roteamento auto para matrizes univariadas de forma intencional; teste local requerido. Nenhuma alegação de aprovação científica final.

## Próxima subfase

02B: decomposição espectral, raízes completas, proporções globais e retidas, resíduos e tratamento explícito do posto e da ausência de separação.
