# Validação local no Windows 11 | versão 0.3.0.9003

Utilize R >= 4.2, Rtools correspondente, Python 3 e dependências numpy, scipy, scikit-learn, jsonschema. Instale dependências do DESCRIPTION. Em diretório novo, execute:

```powershell
Get-FileHash .\canonDiscrim_0.3.0.9003_04ABC_source.tar.gz -Algorithm SHA256
tar -xzf canonDiscrim_0.3.0.9003_04ABC_source.tar.gz
cd canonDiscrim
python tools/static_validate.py
python tools/validate_contracts_01D.py
python tools/test_static_validator.py
python tools/reference_04ABC.py --output local_04ABC.json --table local_iris_shapley.csv --pairs local_iris_dominance.csv
Rscript tools/run_local_01C.R
cd ..
R CMD build canonDiscrim
R CMD check canonDiscrim_0.3.0.9003.tar.gz
```

Compare o SHA-256 com o manifesto. Registre todos os logs, falhas e skips. O snapshot TAR.GZ não é o resultado de R CMD build. Após instalação, execute:

```r
library(canonDiscrim)
f <- cda(y=iris[,1:4],group=iris$Species)
criteria <- c("pillai","log_wilks","hotelling_lawley","roy")
a <- do.call(rbind,lapply(criteria,function(k)cda_shapley(f,k)))
write.csv(a,"local_R_shapley.csv",row.names=FALSE)
d <- do.call(rbind,lapply(criteria,function(k){x <- cda_dominance(f,k)$pairs; x$criterion <- k; x}))
write.csv(d,"local_R_dominance.csv",row.names=FALSE)
mc <- cda_shapley(f,algorithm="mc",n_perm=5000,seed=2026)
stopifnot(abs(sum(mc$estimate)-mc$full_value[1])<1e-8)
```

Compare a coluna `estimate` de R com `exact` da referência Python, por critério e variável. Correspondência de nomes R/Python: Sepal.Length/sepal length (cm), Sepal.Width/sepal width (cm), Petal.Length/petal length (cm), Petal.Width/petal width (cm). Tolerância relativa 1e-7 e absoluta 1e-9. Compare rótulos de dominância por par e critério; caso a ordem seja invertida, first e second também se invertem. Para MC, não exija igualdade entre geradores de R e NumPy; compare com a estimativa exata e o erro Monte Carlo. A validação de cobertura amostral não faz parte desta etapa. Confira exemplos de cada função, mensagens de erro, versões e dependências. O gate científico permanece pendente até execução R, verificações diferenciais e simulação.
