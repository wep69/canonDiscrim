# Validação local no Windows 11 | 05A

1. Confirme o SHA-256 do TAR.GZ com `Get-FileHash -Algorithm SHA256 .\canonDiscrim_0.4.0.9001_05A_source.tar.gz` e compare ao manifesto. Extraia em pasta temporária: `tar -xzf canonDiscrim_0.4.0.9001_05A_source.tar.gz`.
2. Use R >= 4.2, Rtools compatível, biblioteca isolada. Instale `ggplot2`, `testthat`, `knitr`, `rmarkdown`, `future`, `future.apply` e dependências sugeridas necessárias aos testes integrais.
3. Execute `testthat::test_local("C:/caminho/canonDiscrim", filter="05a-bootstrap")`. Depois execute `testthat::test_local("C:/caminho/canonDiscrim")`. Registre `sessionInfo()` e não ignore falhas preexistentes.
4. Execute os três exemplos de `?cda_bootstrap`. Teste também ordinary, stratified_cluster, pesos fixos e frequência comprimida. Inspecione `replicate_log`, `plan$counts`, `fit_spec`, `spectra`, `successful_R`, `full_axes_R`. Verifique que `aligned` é FALSE e nenhuma inferência por eixo é produzida.
5. Para comparação serial/paralela, use `future::plan(future::multisession, workers=2)`, repita a mesma chamada com `parallel=TRUE`, compare `plan$counts`, `replicate_log`, espectros e sementes; restaure `future::plan(future::sequential)`. Não espere igualdade entre Python e R das amostras aleatórias; compare as identidades para um plano fixado.
6. Execute `R CMD build canonDiscrim` e `R CMD check canonDiscrim_0.4.0.9001.tar.gz` no terminal com R no PATH. Preserve a saída completa e os logs. Se ocorrerem falhas, registre o teste, a versão das dependências e a mensagem.
7. O script Python `reference_05A.py` requer NumPy e SciPy; execute `python reference_05A.py reference_results_local.json`. Ele verifica propriedades de referência, não certifica o código R.
