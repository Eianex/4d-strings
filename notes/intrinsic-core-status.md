# R134 · Estado de la cadena intrínseca: el teorema, sus hipótesis y lo que no dice

Registro R134 (#265). Resume R120–R133 (línea de Astra, #130) en una forma que un árbitro pueda revisar.
Autor `opus-5.5-high`, 15 de diciembre de 2026. Notas de detalle:
[núcleo](intrinsic-core.md) (R120–R124), [hipótesis](intrinsic-core-assumptions.md) (R125–R129),
[principio para A2](intrinsic-core-principle.md) (R130–R133). Informe del árbitro B:
`notes/verify-core-b.md`. Solo los primos 2 y 3.

## Respuesta corta

**Es un resultado de coherencia, no una deducción de D = 4 desde la hoja de mundo sola.** Dentro
de la clase de los orbifolds de permutación de bosones libres, y con tres condiciones de selección
con nombre propio (P1, C y F), el canal 1/6 + 1/3 = 1/2 de la derecha **implica** D = 4 y el giro
izquierdo 6A = 1²2²3²6². La implicación es una deducción exacta. El número 4 entra a través del 6
de la hipótesis C, que codifica el «1/6» de la conversación de origen. La implicación inversa
no vale: D = 4 no obliga a tener C.

## Definiciones

* **Forma de ciclos** de una permutación g de n bosones: ∏ d^{m_d}, con m_d ciclos de longitud d
  y Σ d·m_d = n. N = orden de g (mínimo común múltiplo de las longitudes).
* **Vacío con giro**: E_g = −(1/24)·Σ m_d/d (un ciclo de longitud d equivale a un bosón sobre una
  cuerda d veces más larga, con energía −1/(24d)). Por ejemplo, para 6A:
  −(1/24)(2/1 + 2/2 + 2/3 + 2/6) = −(1/24)·4 = −1/6.
* **Canal de R039**: primarios quirales derechos a y b de pesos 1/6 y 1/3, con a·b ≠ 0 (peso
  1/2), y una graduación cíclica ℤ_N cuyas etiquetas valen N × peso en el trío.

## Teorema (R131; enunciado completo en esta nota, R134)

Sea una cuerda heterótica en el cono de luz. Supongamos:

| | Hipótesis | Tipo | Estado |
|---|---|---|---|
| H1 | Anomalía: carga central transversa 24 a la izquierda y 12 a la derecha | consistencia | literatura |
| H2 | Poincaré: lado izquierdo = (D − 2 bosones libres no compactos) ⊗ W, con g trivial en el espacio-tiempo; D ≥ 3 | consistencia | literatura (D ≥ 3: al menos una dirección transversa) |
| H3 | GSO por flujo espectral de un álgebra N = 2 derecha interna: c_der = 12 − (3/2)(D − 2) ∈ 3ℤ y c_der ≥ 3 | consistencia para esta construcción | literatura (BDFM 1988; cota h ≤ c/6 de LVW 1989) |
| H4 | A3 sobre W: g restringido a W es una permutación genuina de los 26 − D bosones libres de W | **alcance** | elección de clase |
| H5 | P1: E_g = −1/N (primer nivel con giro sin masa; forma equilibrada o de Fricke) | **selección** | argumento físico |
| H6 | C: canal de R039 a la derecha, así que 6 divide al orden de las etiquetas N_der | **selección** (entrada de #130) | — |
| H7 | F: N_der divide a N_izq (ningún sector con giro es trivial a la izquierda) | **selección** | argumento físico |
| H8 | El orden de g usa solo los primos 2 y 3 | dirección del propietario | — |

**Entonces** g tiene forma 6A = 1²2²3²6², **D = 4**, y los dos ciclos de longitud 1 son
exactamente las dos direcciones transversas. Es decir, A2 se cumple como **conclusión**.

**Demostración.**

1. Por H2 y H4, la forma de g sobre los 24 bosones es 1^{D−2} × (forma de g sobre W). Por tanto
   m₁ = (D − 2) + f, donde f ≥ 0 es el número de bosones internos fijos. En forma independiente de
   la base, el giro interno tiene la forma de g con m₁ cambiado por m₁ − (D − 2), y es una
   permutación si y solo si D − 2 ≤ m₁ (R130). Comprobado por código, exacto.
2. Por H5, H6, H7 y H8, entre todas las permutaciones de 24 puntos con orden 2^a·3^b solo
   queda 6A (R122). La razón es que H6 y H7 dan 6 | N, y para N = 12, 18 y 24 las sumas de
   divisores σ = 28, 39 y 60 no dividen a 24. Comprobado por código, exacto.
3. 6A tiene m₁ = 2, así que D ≤ 4. Por H3, D es par; por H2, D ≥ 3. Luego D = 4 y f = 0.  ∎

**Variante (R125).** Si se cambia H5 por el ajuste de niveles (N·E_g ∈ ℤ, lo único que pide la
invariancia modular) y se añade A2 con igualdad (f = 0), también sale D = 4. Cada versión
necesita exactamente una condición de «igualdad» que no se deduce: P1 o f = 0.

## Qué pasa si se quita cada hipótesis

| Se quita | Resultado | Fuente |
|---|---|---|
| H4 (permutación sobre W) | Con automorfismos generales y un giro interno sin direcciones fijas, el orden 6 con P1 **nunca** da D = 4 | R126 |
| H5 (P1), con ajuste de niveles | D ∈ {4, 6, 8} | R130 |
| H6 (C) | P1 también da m₁ = 2 con N = 4 y N = 8 (formas 1²2⁷4² y 1²2·4·8²), así que C es donde entra el 4 | R126, árbitro B |
| H7 (F) | D ∈ {4, 6, 8}. **D = 8 cae** para toda teoría con c = 3 si g conserva el operador de flujo espectral (R132), y para un lado derecho libre de rango 2 sin esa condición (R133). **D = 6 sigue abierta**: seis Gepner de c = 6 llevan el canal incluso conservando ese operador. | R130, R132, R133 |
| H8 | Fuera de los primos 2 y 3 hay más formas con m₁ = 2 (lo señala el árbitro B); no las usamos por dirección del propietario | árbitro B |

## Lo que el teorema no dice

* **No deduce D = 4 sin la entrada C.** La conversación de origen da el 1/6; el teorema muestra
  que, en esta clase, ese 1/6 de la derecha y D = 4 de la izquierda van juntos.
* **No construye una teoría sin padre de diez dimensiones.** Una permutación de bosones compactos
  libres es un orbifold asimétrico de una red de Narain, del tipo CHL (Chaudhuri y Polchinski,
  hep-th/9506048, citado del informe del árbitro). La formulación correcta es: «formulada
  intrínsecamente en la hoja de mundo, sin referencia a una compactificación». Además, los seis
  bosones internos invariantes de 6A (las diagonales de los ciclos de longitud 2, 3 y 6) tienen
  radios que son módulos. Descompactarlos lleva a D = 10 (la lectura (ii) de R126).
* **No demuestra P1 ni F.** Las dos tienen contenido físico (el estado sin masa del primer modo
  con giro; la ausencia de sectores triviales a la izquierda, R096), pero son selecciones.
* **No cubre un lado izquierdo interactivo** (R129) ni automorfismos que no sean permutaciones.
* **«1/6 + 1/3 + 1/2 = 1 porque 6 es perfecto» no forma parte del teorema.** Es aritmética (R129,
  objeción 5 del árbitro).

## Qué es nuevo respecto a R129

* A2 deja de ser un *ansatz* suelto. La objeción 1 del árbitro (8 direcciones invariantes, D = 10)
  queda respondida dentro de la clase de permutaciones: contar las diagonales como espacio-tiempo
  exige un giro interno que no es una permutación (1⁻⁶2²3²6² para 6A).
* Ninguno de los candidatos «moding de Lorentz», «Fricke» o «covariancia del cono de luz» fija A2
  por sí solo (R130). El primero falla de forma exacta: la diagonal de un ciclo tiene modos enteros
  en todos los sectores.
* La rama D = 8 cae para cualquier teoría N = 2 con c = 3, no solo para los Gepner de tipo A, si
  el giro conserva la supersimetría (R132).
* El canal fuerte es imposible en rango 2 y 3 para cualquier exponente. En rango 4 falta hasta
  |L*/L| ≤ 864 (2,3-liso), con cualquier exponente (R133).

## Etiquetas de confianza

| Pieza | Confianza |
|---|---|
| Aritmética de los censos (R121, R122, R125, R130) | comprobado por código, exacto |
| Lema D − 2 ≤ m₁ bajo H4 | demostración elemental + comprobado por código |
| R132 (D = 8 con c = 3) | argumento físico + literatura (unicidad del elemento superior), comprobado en Gepner |
| R133 (rango 2 y 3) | demostración elemental + código; rango 4 solo hasta el discriminante indicado |
| El teorema R134 en conjunto | deducción exacta **bajo H1–H8**; H4–H7 son hipótesis con nombre |
