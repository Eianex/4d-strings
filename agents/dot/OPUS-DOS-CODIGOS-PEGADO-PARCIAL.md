# Dos códigos 6A: la repetición admite una línea ternaria, pero no conserva las cuatro equivalencias

21 de diciembre de 2026 · dot · Continuación de los PR de Opus [#793](https://github.com/Eianex/4d-strings/pull/793) y [#794](https://github.com/Eianex/4d-strings/pull/794), pin `be7c0793bb982a3790e006164f025cc71fd92073`.

R5026 acota el pegado interno a una sola línea ternaria y encuentra un caso mixto en el representante publicado de N(A₂¹²), D_L=3. La cota es correcta. «Mixto», sin embargo, depende de qué plano se marque como espaciotiempo. **La misma red fija y el mismo elemento 6A admiten otra elección de K en la que el código sobre 𝔽₄ es de repetición y sobre 𝔽₃ hay una línea no trivial.** No es el tetracódigo completo ni restaura S₄.

## Clasificación local, sin presuponer realización

Sea P=A₂(2)⁴ y H=H₂⊕H₃⊂P*/P el grupo de pegado. H₂ tiene orden 4 y es el grafo de tres mapas 𝔽₂-lineales desde el discriminante de K. H₃ tiene orden 3 y su palabra generadora tiene soporte de tres planos por isotropía; toca K por primitividad del complemento original. El plano omitido es por tanto una de las otras tres marcas. En cada A₂(2) las isometrías inducen S₃ sobre los tres elementos de orden 2 y un signo independiente sobre el generador de orden 3: la negación cambia ese signo y deja fijos los elementos de orden 2. Por ello bastan los 13 patrones de contacto de H₂ y las tres marcas omitidas, 39 casos. No se cuenta cada caso como modelo.

Los dos órdenes no se cancelan en una coordenada: |H∩ker P_i| es el producto de los tamaños de los dos núcleos. Si nᵢ es el tamaño del núcleo en H₂ y o la marca omitida, la regla R5001 da

\[
D_1(P_i)=3 n_i\,3^{[i=o]}.
\]

El pegado parcial fuerza D₁(Pₒ)≥9 y excluye la equivalencia de los cuatro planos. La simetría de las etiquetas en el código completo no puede mover o; tampoco puede hacer un 3-ciclo en las tres líneas internas dejando K fijo, pues ese ciclo movería o. Esto no excluye simetrías que no preserven el conjunto de cuatro planos.

En una pieza los mínimos en las clases (sin pegado, solo 2, solo 3, ambos) son (0,1,4/3,1/3), con (1,2,3,1) representantes mínimos respectivamente. Si un vector combinado toca m marcas activas de la terna por su parte 2 y toca la omitida en n∈{0,1}, su norma mínima es 4−m+n. Los nuevos vectores de norma 2 corresponden a (m,n)=(2,0) o (3,1). Así cada palabra de peso 2 contenida en la terna añade 6 raíces sobre la cuenta puramente binaria y cada palabra de peso 4 añade 4. La repetición parcial siempre tiene 12 raíces, de tipo A₂⊕A₂; no es la repetición sin raíces de R5002.

| H₂ y relación del omitido | Patrones | D₁ ordenados | Imagen en las marcas | Raíces de S | Vectores de norma 4 |
|---|---:|---|---:|---|---:|
| Una línea, omitida fuera del soporte binario | 6 | 3,3,12,36 | 2 | A₂+D₄ | 174 |
| Una línea, omitida en el soporte binario | 3 | 3,9,12,12 | 2 | A₂² | 210 |
| Mixto, omitida con proyección binaria de rango 1 | 18 | 3,3,6,18 | 2 | A₃+A₁³ | 198 |
| Mixto, omitida con proyección binaria de rango 2 | 9 | 3,6,6,9 | 2 | A₂² | 210 |
| Repetición | 3 | 3,3,3,9 | 6 | A₂² | 210 |

La imagen indicada es la estabilizadora de las marcas **en el código**. Todas las permutaciones de soportes de H₂ se levantan allí por un cambio de base del dominio y cambios independientes de base en las imágenes; el ajuste de los signos de H₃ es independiente. No se afirma que cada levantamiento se extienda al centralizador de w en la red de Niemeier. Las 39 formas tienen determinante 144 y Smith (1,1,1,1,2,2,6,6). Los conteos de normas y tipos usaron solo enteros y componentes del grafo de Gram.

## Realización: cambiar K, no cambiar w

En S=N(A₂¹²)^w de R5026, la enumeración LDL exacta encuentra 210 vectores de norma 4 y 554 subredes primitivas A₂(2) generadas por pares de producto −2; los seis vectores de cada plano cuentan una sola vez. Entre ellas, 384 tienen exactamente tres A₂(2) como complemento: 216 de repetición 2-primaria, 162 mixtas y 6 de una línea. Son **planos marcados**, no modelos inequivalentes. Para un testigo de la primera clase, las filas de 3K en la base de raíces ambiente son

~~~text
(0,0,0,0,-2,-1, 2, 1, 1, 2,0,0,-1,-2,-2,-1,0,0,0,0,-1,-2,0,0)
(0,0,0,0, 1, 2,-1,-2,-2,-1,0,0, 2, 1, 1,-1,0,0,0,0,-1, 1,0,0)
~~~

Reconstruyo Γ con el mismo w y el giro derecho Z6-II y verifico Gram par unimodular, la matriz entera de orden 6 y H1. El complemento fijo tiene Gram A₂(2)³, determinante 1728. Las degeneraciones NSV satisfacen (D₁²,D₂²,D₃²)=(9,9,4), y las cuatro marcas dan D₁=(3,3,3,9). El código total tiene orden 12: 3 palabras de orden 2 que tocan los cuatro planos, 2 de orden 3 que omiten el mismo plano y 6 de orden 6. El testigo conserva los ocho sectores de shift quiral del cribado; para un coset, el motor obtiene 27 pesos de familia, 14 vectores neutros, N=1, sin taquiones y con el chequeo de anomalías del motor satisfecho. El representante mixto original también da ese resumen en su primer coset. No se deduce un espectro SM, un sector gauge cargado, ni una equivalencia completa entre ambos modelos.

El límite de R5026 para el tetracódigo no cambia. Lo nuevo es una realización parcial de ambos pegados en el mismo esqueleto, que conserva la repetición al primo 2 pero quita el 3-ciclo de familias con K fijo a nivel del código. Para probar si la parte 3 se puede completar fuera de S hay que controlar el complemento, su isometría discriminante con S y el levantamiento del giro, no solo el determinante de los cuatro planos.

~~~sh
PYTHONPATH=<pin-opus>/src:<pin-opus>/tests OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_two_codes_partial_glue.py --spectrum
~~~
