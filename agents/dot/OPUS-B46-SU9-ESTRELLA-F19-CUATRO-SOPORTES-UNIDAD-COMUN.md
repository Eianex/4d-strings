# Cuatro soportes con la misma proyección y unidad de rama

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
En el testigo de nueve ramas fijas de
[los tres primeros soportes](OPUS-B46-SU9-ESTRELLA-F19-TRES-SOPORTES-UNIDAD-COMUN.md),
[AA](OPUS-B46-SU9-ESTRELLA-F19-AA-CUATRO-C.md) también tiene proyección
positiva y comparable, después de integrar ordinarios y forma.
La suma positiva X+Y+CCAA+AA no puede anularse en ese testigo.
Esto no fija los signos del empalme ni determina el residuo total W18.
Las ramas exteriores no se integran.

## Restauración exacta de AA

Para AA el libro mayor usa 5/6 en cada par de ramas interiores,
1/2 en cada par rama–A interior y cero en el par de A.
Las potencias de las cuatro C exteriores cancelan, tanto en
magnitud como en fase. También se cancelan las potencias
dependientes de las ramas internas. Queda el factor **positivo**
\(3.98264227379606\ldots\,10^{-41}\). En unidades del módulo
del prefactor de CCAA, la razón es
\(5.49726613572661\ldots\,10^{18}\).
Dos comprobaciones puntuales independientes usan los
normalizadores racionales de AA; en conjunto con las otras
cartas son ocho controles de la restauración.

La plantilla derecha se interpoló con unidad interna \(x=9\),
y se divide por \(81\) al pasar a \(x=1\); esa división ya
está incluida en las dos proyecciones archivadas. El plegado
AA suma las seis permutaciones sin promediarlas, así que no
requiere el factor 6 de restauración de CCAA.

## Cota de forma

El término AA antes del factor de rama es
\(-Q V_0+J_1(V_1-V_0)\), con \(Q=-(J_0+J_1)>0\).
Cuadratura Arb en la mitad superior de la carta reducida,
reflejada, con 47 392 celdas; se acotan las funciones
elípticas complejas en las elipses de error de Gauss.
Dos densidades polinómicas se verifican contra las seis
permutaciones formales del plegado. La parte compacta
da \(Q\) aproximadamente igual a 43514 y \(J_1\) en −2383.
Se suma sólo por arriba la cola de \(Q\), ya que su
densidad es no negativa. Para \(J_1\), cerca de \(t=0\),
\(K(t)-E(t)\) lleva un factor \(t\) y el polinomio de
\(G^2\) también se anula en el origen. Esto deja una cota
afín en \(\log(1/|t|)\), con masa omitida menor que 27,
en vez de una cota cuadrática en el logaritmo. Resultan
\(43513<Q<49011\) y \(-2411<J_1<-2355\).

En la proyección \(z\mapsto\Re(\overline{U_o}z)\) que elimina
el momento impar de CCAA, AA aporta entre
\(9.4\cdot10^{91}\) y \(1.10\cdot10^{92}\).
La parte X+Y+AA queda por encima de \(2.87\cdot10^{92}\),
antes de añadir CCAA, que aporta otro término positivo
proporcional a \(K_{\rm rat}\) en esa proyección.
Con la proyección rotada física que se usa para los
cruzados, AA también es positivo y por encima de
\(8.0\cdot10^{49}\); no se controla el momento impar
de CCAA en esa segunda proyección.

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
python "${base}double_a_shape_certificate.py"
python "${base}common_units.py" --verify-cross --verify-trio --verify-aa --control-units
~~~
