# Validação local Windows 11 | 02B + 02C

Candidato: canonDiscrim_0.1.1.9003_02BC_source.tar.gz. Instale R >= 4.2, Rtools compatível, dependências do DESCRIPTION e Python 3 com numpy, scipy, scikit-learn e jsonschema. Preserve os arquivos e confira SHA-256. Em PowerShell, a partir de uma pasta limpa:

```powershell
Get-FileHash .\canonDiscrim_0.1.1.9003_02BC_source.tar.gz -Algorithm SHA256
tar -xzf canonDiscrim_0.1.1.9003_02BC_source.tar.gz
cd canonDiscrim
python tools/static_validate.py
python tools/test_static_validator.py
python tools/validate_contracts_01D.py
python tools/reference_02BC.py
python tools/reference_02A.py
Rscript tools/run_local_01C.R
```

Confira o código de saída após cada comando. O runner instala em biblioteca temporária, confere a versão e roda a suíte regular. Os casos novos estão em `test-02b-spectrum.R` e `test-02c-weights.R`. Resultados esperados: todas as verificações estáticas e de referência passam; nenhum caso R novo pode falhar. Documente skips de dependências opcionais. Não execute a suíte de contratos pendentes como critério de aprovação: `Rscript tools/run_local_01C.R --contracts` testa separadamente a funcionalidade HE regularizada ainda não implementada. Se falhar, registre o erro esperado. Não remova as proteções para contornar falhas.

Após executar a suíte, volte ao diretório pai e realize:

```powershell
cd ..
R CMD build canonDiscrim
R CMD check canonDiscrim_0.1.1.9003.tar.gz
```

O arquivo gerado por R CMD build não é idêntico byte a byte ao candidato-fonte. Preserve ambos. Examine `00check.log` e todos os avisos; valide os exemplos e vinhetas. Teste separadamente os backends opcionais, documentando o que não está instalado. A validação de 02B/02C exige paridade de frequência, invariância do espectro, restrições inferenciais, alinhamento de sinal (não rotação irrestrita), e confirmação de que as rotas não suportadas recusam ponderações. Confirme que frequência representa replicações realmente independentes. Não certifique a distribuição antes das fases 10A–10D.
