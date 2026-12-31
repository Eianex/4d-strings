**Qué se ha construido:** una fórmula que da el gravitino de una cuerda a partir de sus cargas y de 1/α, sin buscar ningún vacío, y su valor en 18 cuerdas.
**Qué elección cambia:** la próxima madre se filtra en segundos. De las 18, solo M56 y M1 pueden tener un freno de la fuerza debida. M56 ya había fallado por sus fuerzas. Queda M1 con su SU(3) oculta entera. *En las doce cuerdas de `build-nextmother` la SU(6) no puede quedarse sin materia*, y eso cambia lo que hay que pedir a la línea de `build-line3`.
**Nuevo y comprobación:** nuevos, el filtro de cargas (techo de 1/α) y la condición «toda la materia oculta con pareja» en estas cuerdas. Comprobación: k × C ≈ 6, el 21 de M56 y los índices 4 y 6 de la cuerda 17. De manual: el condensado, la anomalía común y D = 0.

# build-anombrake: la carga de la anomalía fija el freno

> **Corrección ([build-m1su3](build-m1su3.md), 31 de diciembre de 2026).** El octeto de M1 a 2 × 10¹⁰ GeV estaba mal como exigencia: suponía la pareja Q en la escala de la cuerda. Lo que piden las fuerzas es la media geométrica de la pareja Q y el octeto, cerca de 5 × 10¹³ GeV (R17869). Y con la paridad del protón la materia oculta cuesta 14 o 15 valores en los puntos resueltos, no 7.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17777 a R17779 y R17860 a R17866, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_anombrake.py](../scripts/build_anombrake.py). Salida: [build_anombrake.txt](../data/build_anombrake.txt). Viene de [build-m56brake](build-m56brake.md).

## En una página

**Palabras.** *1/α*: inversa de la intensidad de nuestras fuerzas en la cuerda. *Gravitino*: su masa marca la de las supercompañeras; buscamos 10⁸ GeV. *Copias*, k: cuántas copias de nuestras fuerzas se funden en una. *Tamaño*, C: 2 para SU(2), 3 para SU(3), 6 para SU(6) y SO(8). *Valor*: un campo neutro encendido en el vacío.

**Paso 1. Una fuerza oculta sola.** Si no tiene materia, el gravitino solo depende de (1/α) ÷ (k × C). Para 10⁸ GeV:

- k × C = 4: 1/α = 15,5
- k × C = 5: 1/α = 19,6
- k × C = 6: 1/α = 23,4

Cada unidad de k × C añade 4. Nuestras fuerzas piden entre 21 y 26, así que k × C ≈ 6 *se confirma*.

**Paso 2. Con materia oculta el freno se debilita.** Esa materia tiene que pesar, y su masa viene de los valores. Cada valor cuesta un factor menor que 1. Con más valores, el gravitino baja y también baja el 1/α permitido. Es un *techo*.

**Paso 3. Cuántos valores hacen falta, sin buscar el vacío.** Hay dos mínimos, y manda el mayor:

- uno por cada pareja oculta que tiene que pesar;
- los que pide la carga de la anomalía, una suma de cargas de toda la cuerda.

**Paso 4. ¿Ayuda la anomalía?** Ayuda en una cosa: obliga a encender campos y les fija el tamaño, que deja de elegirse. Perjudica en otra: exige más valores. En M56, 21 en lugar de 3.

**Paso 5. Una condición que faltaba.** Si una partícula oculta no tiene otra de cargas opuestas, no puede pesar mientras la fuerza siga entera. *Entonces la fórmula no vale.* No basta con que sea poca materia.

**Paso 6. El resultado.**

| Cuerda | Fuerza oculta | k × C | Materia sin pareja | Valores mínimos | Techo de 1/α |
|---|---|---:|---:|---:|---|
| M56, con paridad | SO(8) | 6 | 0 | 21 | 20,6 a 21,9 |
| **M1** | **SU(3)** | **6** | **0** | **7** | **20,9 a 23,1** |
| M2 | SU(3) | 6 | 0 | – | no puede quedar entera |
| M2, M61, M62 | SU(2) | 4 | 0 en una de cada cuerda | 4, 15 y 9 | 13 a 15 |
| Cuerda 17 | dos SU(4) | 8 | 4 y 6 | – | la fórmula no vale |
| Las doce | SU(6) | 6 | 9 o 15 | – | la fórmula no vale |
| M30 | E6 | 12 | no tiene materia | 0 | 48: freno demasiado fuerte |

**Paso 7. Quién tiene sitio.** M1. Con supercompañeras a 10⁸ GeV, las fuerzas piden 26,5 y hay que bajar a 21 o 23. Eso lo hacen sus cinco parejas de familia de más, si pesan entre 100 y 1000 veces menos que la cuerda.

**Qué no se ha probado.** Que M1 tenga un vacío así. En sus puntos guardados la SU(3) está rota. Además necesita un octeto de color mucho más ligero que el que se conoce.

## A. El enunciado, a mano

**1. Fórmula.** x = 1/α de nuestras fuerzas; y = x/k, la de la cuerda.

    m(gravitino) = 1,1 · 10¹⁸ GeV × √y × P × exp(−2πy/C)

C se cancela delante: Λ³ lleva C y F_S lleva 1/C. P = ∏ (mᵢ/M)^(Tᵢ/C) es la rebaja por la materia oculta de masa mᵢ e índice Tᵢ. Con los índices en parejas (N + N* cuenta 1), una fuerza de tamaño C crece sola si el total es menor que 3C. *Heuristic: factor de 3 a 12, es decir, alrededor de una unidad de 1/α.*

**2. Hipótesis.** Un solo condensado; una constante en W que frena; K sencillo; supersimetría entera en la cuerda; toda la materia oculta con masa mayor que la escala Λ. *No se deduce de dónde sale la constante.*

**3. Cuántos valores.** La anomalía es la misma para todas las fuerzas de nivel 1. Por eso el producto de las masas ocultas lleva la carga −A/12, con A la suma de todas las cargas:

    ∏ mᵢ^Tᵢ ∝ ∏ φⱼ^nⱼ,   Σ nⱼ qⱼ = −A/12,   n = Σ nⱼ

El menor n sale de un programa lineal sobre los campos neutros. No depende de qué campos se enciendan. Además n no puede ser menor que el índice que tiene que pesar: una pareja sin masa no la gana sin algún valor. *Numerical; la igualdad de anomalías se ha comprobado en todas las fuerzas con error menor que 10⁻¹².*

**4. El tamaño no se elige.** Si solo el condensado sujeta los campos, |φⱼ|² = nⱼ M_P²/(4πy). Al poner esto en D = 0 sale Σ nⱼ qⱼ = −A/12: *ya se cumple*. A mano, primer orden en Λ³.

**5. Cuándo ayuda y cuándo no.**

- *Sin anomalía (A = 0):* nada obliga a encender campos y su tamaño queda libre. Si no hay materia oculta, n = 0 y P = 1.
- *Una fuerza oculta sin materia exige A = 0*, porque A lleva su índice, que es cero. Al revés: con A ≠ 0, toda fuerza no abeliana tiene materia.
- *Con anomalía:* tamaño fijo, pero cada valor rebaja P mientras nⱼ sea menor que unos 17.

**6. De manual y nuestro.** De manual: la anomalía universal, el prefactor del condensado con carga y que F = 0 lleve a D = 0. Nuestro: usar n como techo de 1/α. *No he buscado si alguien lo ha usado así.*

**Los dos techos.** El bajo usa el tamaño del punto 4 en una solución con menos valores. El alto pone todos los campos en 0,14 M_P, el borde que usé en M56. Una masa con n valores se toma como 1,16 × (4|φ|/M_P)ⁿ. *Elegido, con el tamaño típico de los acoplos conocidos.*

## B. Ventanas corregidas

1/α de nuestras fuerzas, con P = 1. *Heuristic, ±1,5 para un factor 5 en el gravitino.*

| Fuerza oculta | Copias | 10⁹ GeV | 10⁸ GeV | 4 · 10⁷ GeV | 10⁶ GeV |
|---|---:|---:|---:|---:|---:|
| SU(4) | 1 | 14,1 | 15,6 | 16,2 | 18,6 |
| SU(5) | 1 | 17,7 | 19,6 | 20,3 | 23,3 |
| SU(6), SO(8) | 1 | 21,3 | 23,6 | 24,5 | 28,1 |
| SU(3) | 2 | 21,0 | 23,2 | 24,1 | 27,7 |
| SU(4) | 2 | 28,2 | 31,2 | 32,4 | 37,2 |
| SU(2) | 3 | 20,8 | 23,0 | 23,9 | 27,5 |
| SU(3) | 3 | 31,5 | 34,9 | 36,2 | 41,6 |

*k × C que se pide a 10⁸ GeV:*

| 1/α | P = 1 | P = 0,1 | P = 0,01 |
|---:|---:|---:|---:|
| 21 | 5,4 | 5,9 | 6,6 |
| 24 | 6,1 | 6,7 | 7,5 |
| 27 | 6,8 | 7,6 | 8,4 |

**Corrección mía.** En `build-m56brake`, apartado 3.1, puse 22 a 26,5 para SU(3) con dos copias. Usé la intensidad de nuestras fuerzas donde va la de la cuerda. Lo correcto es 23,2 a 27,7. *No cambia el resultado de M56, que tiene una copia.*

## C. Cuerda por cuerda

*Numerical en las cargas, heuristic en los techos.* «Crece» es el índice por debajo del cual la fuerza se hace fuerte sin quitar materia. Techos a 10⁸ GeV.

| Cuerda | Fuerza | Materia / crece | Sin pareja | n por anomalía | n | Techo |
|---|---|---:|---:|---:|---:|---|
| M56, campos con paridad | SO(8) | 3 / 18 | 0 | 21 | 21 | 20,6 a 21,9 |
| M56, sin paridad | SO(8) | 3 / 18 | 0 | 7,7 | 7,7 | 22,0 a 23,0 |
| M56 | SU(3) | 11 / 9 | 0 | 7,7 | 11 | 10,2 a 11,5; con paridad, imposible |
| **M1** | SU(3) | 7 / 9 | 0 | 2,0 | 7 | **20,9 a 23,1** |
| M1 | SU(2) | 13 / 6 | 2,5 | – | – | la fórmula no vale |
| M2 | SU(3) | 3 / 9 | 0 | – | – | D = 0 imposible |
| M2 | SU(2) | 3 / 6 | 0 | 4,1 | 4,1 | 13,9 a 15,4 |
| M61 | la cuarta SU(2) | 15 / 6 | 0 | 7,6 | 15 | 13,2 a 15,4 |
| M62 | la tercera SU(2) | 9 / 6 | 0 | 7,2 | 9 | 13,2 a 15,4 |
| Cuerda 17 | dos SU(4) | 18 / 12 | 4 y 6 | – | – | la fórmula no vale |
| M30 | E6 | 0 / 36 | 0 | 0 | 0 | 47,9 |
| M30 | SU(4) | 24 / 12 | 14 | – | – | la fórmula no vale |
| Las doce, 14,119 y otras 8 | SU(6) | 21 a 33 / 18 | 9 | 0 | – | la fórmula no vale |
| Las doce, 26,23 y otras 2 | SU(6) | 22 / 18 | 15 | 0 | – | la fórmula no vale |

En M2, M61 y M62 no pongo las otras SU(2): todas menos esas dejan materia sin pareja. El valor 48 de M30 dice lo contrario de los demás. A 1/α = 13,3 su gravitino pesa de 4 · 10¹⁵ a 2 · 10¹⁶ GeV. No hay valores que lo rebajen, porque su E6 no tiene materia.

**Tres controles.** M56 da el mismo 21 que con el programa de la pasada anterior. La cuerda 17 da los mismos 4 y 6 que `build-17`. Las doce dan tres veces 15* + 2 × 6 sin pareja, la tabla de `build-nextmother`.

**Qué pasa con las doce.** Tienen A = 0, así que ningún tamaño está fijado. Lo grave es lo otro:

- Paso 1. El 15* y los 6 no forman parejas, y mientras SU(6) siga entera no pesan.
- Paso 2. Su índice, 9, es menor que 18: la fuerza crece. Pero crece *con* materia ligera, y ahí no hay fórmula. Hay teorías así que rompen la supersimetría por sí solas. *No sé si esta lo hace.*
- Paso 3. Si un 15* se enciende, SU(6) baja a Sp(6), sin ese problema. Su tamaño es 4: k × C = 4 y techo 15,6. *De manual la rotura; no he mirado si cabe con D = F = 0.*

## D. Lo que piden las fuerzas

Un lazo, todas las supercompañeras a la misma masa. A 10⁸ GeV, sin nada más, hipercarga, débil y color llegan a la cuerda con 26,5, 33,1 y 34,6. Un triplete y un octeto bajan los dos últimos. Después, cada familia de más baja las tres por igual: 0,37 por cada factor de diez que pese menos que la cuerda.

| Cuerda | Techo | Coste: familias × factores de diez | ¿Sitio? |
|---|---|---:|---|
| M56, con paridad | 20,6 a 21,9 | 13 a 16 | el freno sí; las fuerzas ya fallaron por 5,9 |
| **M1** | 20,9 a 23,1 | 9 a 15 | **sí:** cinco familias a 2 o 3 factores de diez |
| M2, M61, M62 | 13 a 15,4 | 30 a 36 | no: cinco familias a 6 o 7 factores de diez |
| M30 | 47,9 | – | no: freno demasiado fuerte |

## E. Una propuesta: M1 con su SU(3) oculta entera

**A favor, por cargas.** *Numerical* (`room M1`).

- k × C = 6 y toda la materia oculta tiene pareja.
- La anomalía es pequeña: pide 2 valores, frente a 21 en M56.
- D = 0 se puede cumplir con cualquiera de los 84 campos neutros. Rompen las 12 direcciones que sobran, así que pueden quedar solo nuestras fuerzas y SU(3).
- El octeto y el triplete admiten masa. Por cargas bastan 2 valores; en los puntos conocidos hacen falta 9.

**Lo primero que puede matarla:** la paridad que protege al protón. En M56 y en M2 una SU(3) oculta cae por D = 0. En M1 los 84 campos cuentan sin paridad. *No la he impuesto: el dato no está guardado en los ficheros que uso.*

**Lo segundo:** el octeto. Las fuerzas lo piden en 2 · 10¹⁰ GeV y el triplete en 5 · 10⁸, si nada más los ayuda. En el punto conocido pesan más de 10¹⁷ GeV. Con nueve valores del tamaño que da el freno saldrían unos 3 · 10¹³. *Estimación a mano: faltan tres factores de diez.*

## F. Para las otras líneas

**`build-true61`.** Ni M61 ni M62 tienen sitio. Su mejor SU(2) da 1/α de 13 a 15, no de 21 a 26. No merece la pena buscar en ellas un vacío que la conserve. Si siguen, el freno tiene que venir de otra cosa.

**`build-line3`.** El criterio «índice menor que 18» no basta. La línea tiene que dejar:

- cero materia de SU(6) *sin pareja*; hoy hay tres veces 15* + 2 × 6;
- pocas parejas. Con SU(6) y una copia, el techo es 23,6 si P = 1; pierde unas 2 unidades por cada factor 10 en P;
- si aparece carga anómala, volver a contar n antes de seguir.

Una SO(8) o una SU(2) no tienen este problema por sí solas: sus representaciones son su propia pareja. Solo pueden fallar si la materia lleva también nuestras cargas.

## G. Límites

- El techo es del *freno de un condensado con una constante*. No excluye otra forma de romper la supersimetría.
- «n» es un mínimo por cargas. Los ceros verdaderos solo lo pueden subir.
- Los n con decimales (7,7; 4,1) son mínimos del programa lineal; el número real es el entero siguiente o más.
- No se tiene en cuenta el umbral propio de la cuerda para la fuerza oculta. En M56 subía el gravitino 1,7 veces.
- El coste supone un octeto y un triplete a la masa justa. M56, M61 y M62 no se han vuelto a calcular con su contenido completo.
- Las doce cuerdas aún tienen E6 entera; no hay 1/α de nuestras fuerzas en ellas.
- Ejecutados los comandos del programa y `ruff`. Sin tests, Lean ni CI.

## H. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17777 | One condensate plus a constant: m = 1.1e18 GeV sqrt(y) P exp(-2 pi y / C), y = 1/alpha divided by the number of copies; C cancels in front | heuristic, factor 3 to 12 |
| R17778 | The product of the hidden masses carries the charge -A/12, so its least number of values is a linear programme over neutral charges, the same for every vacuum | numerical; anomaly universality checked |
| R17779 | The condensate alone sets the neutral values to n_i M_P^2 / (4 pi y), and D = 0 then holds | by hand, first order |
| R17860 | A hidden force without matter needs a string without anomalous charge | symbolic, from the universal anomaly |
| R17861 | Copies times size of about 6 stands: 5.4 to 6.8 for 1/alpha of 21 to 27 at 1e8 GeV, up to 8.4 when hidden matter lowers the scale a hundred times | heuristic |
| R17862 | In the twelve strings of build-nextmother the hidden SU(6) keeps matter without partner, index 9 or 15, so no vacuum with SU(6) whole gives it all a mass | numerical, exact charges |
| R17863 | M2, M61 and M62: only hidden SU(2) forces can lose all their matter, with 1/alpha at most 13 to 15 at 1e8 GeV; the hidden SU(3) of M2 cannot stay whole with D = 0 | numerical for the charges, heuristic for the ceiling |
| R17864 | M1 with its hidden SU(3) whole: every hidden field has a partner, seven values at least, 1/alpha at most 20.9 to 23.1 at 1e8 GeV, and D = 0 can leave only our forces and SU(3) | same; proton parity not imposed |
| R17865 | M30: the pure hidden E6 makes the gravitino far too heavy at the 1/alpha of its forces, and no value can lower it | heuristic |
| R17866 | Correction to build-m56brake: SU(3) with two copies covers 23.2 to 27.7 for 1e8 to 1e6 GeV, not 22 to 26.5 | correction |

R17867 a R17869 y R17940 a R17949 quedan libres.

## I. Siguiente paso exacto

*M1, solo cargas:* poner una por una sus paridades de materia y repetir D = 0 con la SU(3) entera. Son segundos por paridad. Si ninguna pasa, M1 cae como madre con freno. Si pasa alguna, contar con ella los valores del octeto, del triplete y de las cinco familias, antes de buscar vacío.
