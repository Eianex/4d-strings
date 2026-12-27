# Órdenes de los Yukawas en los modelos Z6-I sin supersimetría

> **Corrección del 24 de diciembre de 2026.** En la sección 6, «det 192 está contado directamente, con cero modelos de tres familias» vale para el Cartan de rango 14. Con las 22 cargas hay tres modelos N = 1 con tres familias netas exactas a niveles (2, 2, 10/3), 26:1055, 26:1059 y 25:203, comprobados con código independiente (R6680 a R6682, [`local-det192-check.md`](local-det192-check.md)). Aparte, los 45 espectros de este informe se han mirado a un lazo: el potencial baja por una dirección neutra en los 45, con masas calculadas en 5 y estimadas en 40 ([`z6i-stability.md`](z6i-stability.md)).

> **Corrección del 24 de diciembre de 2026.** En las filas 10, 25, 39, 41, 46, 47, 62, 65 y 75 uno de los pares contados como d es un par de sextetos de color. El total de pares no cambia, ni qué filas pasan. Para la estabilidad, el orden nuevo está en [`z6i-forces.md`](z6i-forces.md), sección 6.


Tarea `z6i-yukawa-orders`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-class.md`.

## Resultado

1. **Los 13 desplazamientos guardados son 2 modelos.** El tipo II, SU(4)₂ × SU(2)₂ × SU(3)₁, **pasa** la tabla. El tipo I, SU(5)₂, **falla**: el top no queda solo. *Numerical.*
2. **Hay modelos mejores.** El recorrido da 198 espectros distintos con tres familias y sin taquión a nivel árbol. De ellos, **45 pasan todas las pruebas**. *Numerical, muestra.*
3. **El mejor en pares de más tiene 14, frente a 38 del tipo II.** Es SU(3)₂ × SU(2)₂³ × SU(2)₁ × U(1)⁸. El color es un factor SU(3) entero, sin SU(4) ni SU(5) alrededor.
4. **El mejor en protón** tiene 24 pares, y uude y QQQL no aparecen hasta orden 3 o más.
5. **El tipo II no es de Pati-Salam** y no predice masa del bottom igual a la del tau. Sus bosones de fuerza no desintegran el protón a nivel árbol.
6. **El fallo de `net_index` era real y está corregido. Los siete registros se mantienen** (sección 6).

Todo son **reglas de selección**. No calculo ningún coeficiente, y cada orden es una cota inferior: un término permitido puede salir cero. Ningún modelo tiene aquí masas escalares ni energía de vacío. El tipo II ya muestra taquiones con carga a un lazo en el origen (`z6i-su4`, en curso, no es mío), así que pasar esta tabla no significa tener un vacío.

## 1. Cómo leer las tablas

- **Orden.** Número de vevs de escalares neutros que hay que añadir a (fermión)(fermión)(Higgs). Con todos los vevs de tamaño ε < 1, un orden n da una masa del tamaño de εⁿ.
- **0/2/3** son los órdenes de las tres masas, de la más pesada a la más ligera, después de mezclar con los pares pesados. Supone que todos los vevs miden lo mismo y que los coeficientes no se cancelan. *Heuristic en ese paso; los términos son numerical.*
- **3 significa «3 o más»** en las tablas de la búsqueda. En el tipo II calculé hasta 3 y ahí 4 significa «4 o más».
- **Pares de más**: campos que vienen con su conjugado y pueden tener masa. Se cuentan los de Q, u, d, L y e.
- Los órdenes incluyen los términos de contacto entre bosones derechos. Con las reglas estrictas algunos suben; lo digo donde cambia algo.

## 2. Los 13 desplazamientos guardados

Diez son tipo II y tres tipo I. Dentro de cada tipo coinciden los invariantes de los estados sin masa y las tablas de órdenes, salvo conjugar cargas. Los trato como un modelo cada uno (*numerical; no he construido la equivalencia*).

### Tipo II: SU(4)₂ × SU(2)₂ × SU(3)₁ × U(1)⁸

Pares de más: u 2, d 13, L 14, e 9. Además 7 tripletes débiles y un par (3̄,2) con Y = ∓5/6. Tiene 22 dobletes Higgs.

| doblete | up | down | leptón | ¿pareja con color? |
|---|---|---|---|---|
| (3,1), dos | 0/3/4 | 2/2/3 | 1/1/3 | sí, un escalar (3,2)₁/₆ dentro del 4 de SU(4) |
| (3,0), uno | 0/2/4 | 4/4/4 | 2/4/4 | no |
| (4,0), cuatro | 1/2/4 | 2/2/2 | 1/1/4 | no |
| (5,0), dos | 1/3/4 | 3/4/4 | 1/2/3 | no; V_tb suprimido por un vev |
| (5,1), dos | 1/3/4 | 4/4/4 | 1/3/3 | no |

La etiqueta es (sector de θ, sector del elemento de orden 2). Reglas estrictas. Los otros once tienen el top a orden 2 o 3 y no los listo.

- **Quarks arriba.** El top sale a orden 0 y el charm a orden 2 o 3. Es el patrón que se busca.
- **El precio del (3,1).** Bottom y strange salen al mismo orden, y tau y muon también. Con vevs iguales no se separan. El tau va un orden **antes** que el bottom.
- **El precio del (3,0).** No tiene pareja con color, pero el bottom sale a orden 4 o más. Con términos de contacto, a 3.
- **Falta de triplete.** De los 22 dobletes, 20 no llevan carga de SU(4) y no tienen ningún escalar con color en su multiplete. Los otros dos tienen de pareja un (3,2)₁/₆, no un triplete d.
- **Masa de los pares.** Rango de la matriz de masas con órdenes hasta 1, 2 y 3:

| pares | hacen falta | ≤ 1 | ≤ 2 | ≤ 3 |
|---|---:|---:|---:|---:|
| u | 2 | 2 | 2 | 2 |
| d | 13 | 4 | 12 | 13 |
| L | 14 | 5 | 11 | 13 (14 a orden mayor) |
| e | 9 | 9 | 9 | 9 |
| tripletes débiles | 7 | 0 | 6 | 6 (7 a orden mayor) |
| (3̄,2) con Y = ∓5/6 | 1 | 0 | 0 | 1 |

- **Ruptura.** Los vevs neutros sin carga de SU(4) no bastan: queda SU(4). Hacen falta los del 4 de SU(4), que son 24 escalares reales neutros. Con todos encendidos queda exactamente SU(3) × SU(2) × U(1)_Y, solo por cargas.
- **¿Separan quarks de leptones?** Sí. Los mismos vevs del 4 de SU(4) dan masa a orden 1 a los compañeros leptónicos de los quarks y a parte de d y L. También son necesarios para el bottom: su término de orden 2 lleva un vev del 4 y otro neutro bajo SU(4).

### Tipo I: SU(5)₂ × SU(2)₂² × SU(2)₁² × U(1)⁶

Pares de más: Q 3, d 10, L 11, e 6. **Falla las pruebas 2 y 3.** El top aparece por primera vez a orden 2. Con unos dobletes el charm sale también a orden 2, y con los demás lo hace el bottom. Ejemplo, doblete (1,0): 2/3/3, 2/2/3, 2/2/3.

### La paridad de k (pregunta de la hebra hermana)

El contenido neto del sector sin torcer más θ² es exactamente (3, 3, 3, 3, 3) en los dos tipos. Por tanto **k_P = 0** en los 13 desplazamientos, y θ con θ³ no aportan nada neto. La regla «k_P impar en los modelos de tres familias» de `local-parity-of-q` vale para (−1)^F solo y **no se traslada** cuando lleva el desplazamiento δ. En los ocho modelos nuevos que miré, k_P también es 0; en el de 14 pares las tres familias salen enteras de θ y θ³. *Numerical, diez modelos.*

## 3. ¿Es el SU(4) de Pati-Salam? ¿Y el protón?

**No.** En Pati-Salam el cuarto color es el leptón: 4 = Q + L. Aquí 4 = Q + un doblete con Y = **+**1/2, la del antileptón o del Higgs up. Además 4̄ = d + neutro y 6 = u + anti-d. Bottom y tau viven en multipletes distintos, así que SU(4) no iguala sus masas. *Numerical.*

**Bosones de fuerza.** Los que llevan color e hipercarga unen siempre un campo ligero con uno de los pares de más: Q con anti-L, d con neutro, u con anti-d, L con (3̄,2), e con anti-u. Ninguno une dos campos ligeros. No hay desintegración del protón de dimensión 6 por bosones a nivel árbol, **si los campos ligeros no se mezclan con los pesados**. La mezcla la reintroduce, suprimida por vevs, y no la he estimado.

**Escalares.** Ningún triplete tiene a la vez los dos acoplos que violan número bariónico a orden 0 o 1. El operador uude está permitido a partir de orden 2, y QQQL no aparece hasta orden 2 incluido.

## 4. La búsqueda

**Clase.** Las 25 redes de det 768, un desplazamiento h de orden 6, un δ con δ² impar, y los dos signos de la torsión. La enumeración da 3,8 millones de clases (cota superior: solo identifico por reflexiones, y las redes grandes están estimadas con una parte de los h).

| tramo | clases | con tres familias | sin taquión |
|---|---:|---:|---:|
| 10 redes completas: 0, 1, 5, 7, 8, 10, 11, 14, 23, 24 | 117 769 | 597 | 152 |
| otras 15 redes, muestra regular | 91 913 | 714 | 165 |
| **total** | **209 682, el 5,5 %** | 1 311 | 317 |

- Las dos últimas columnas cuentan pares (clase, signo de la torsión).
- La muestra toma una clase de cada 7 a 40. En las siete redes mayores, además, solo una parte de los h, de 1 de cada 2 a 1 de cada 6.
- Extrapolando salen unas 6 800 parejas sin taquión en toda la clase. *Heuristic.*
- **Fuera de la cuenta:** las 21 redes de det 192, δ en la red dual invariante, y desplazamientos con más de un orden 2.

Los 317 casos son **198 espectros distintos**. Los filtros quitan así:

| filtro | quedan |
|---|---:|
| tres familias y sin taquión en los 12 sectores | 198 |
| se rompe al Modelo Estándar (solo cargas) | 198 |
| Y sin parte en grupos ocultos | 179 |
| todos los pares pueden recibir masa | 169 |
| un mismo Higgs pasa top, charm, bottom, V_tb y tau | **45** |

**Un cambio de regla, dicho.** En la ruptura admito que un U(1) sobrante lo rompa el axión del U(1) anómalo. La regla escrita pedía solo cargas de escalares.

El número de pares de más va de 14 a 44 en los 198 espectros, y de 14 a 41 en los 45 que pasan.

## 5. Los mejores

La columna n es el número de fila en [e6_z6i_yukawa_orders.json](../data/e6_z6i_yukawa_orders.json), con h, δ y todas las tablas.

| n | grupo sin U(1) | pares Q, u, d, L, e | mejor doblete: up · down · leptón | uude | QQQL |
|---:|---|---|---|---:|---:|
| 169 | SU(3)₂ × SU(2)₂³ × SU(2)₁ | 0, 0, 4, 4, 6 = **14** | 1/3/3 · 2/3/3 · 2/2/3 | 2 | > 2 |
| 114 | SU(3)₂ × SU(2)₂³ | 0, 0, 9, 8, 7 = 24 | 1/2/3 · 2/3/3 · 2/2/3 | **> 2** | **> 2** |
| 108 | SU(3)₂ × SU(2)₂³ | 0, 0, 9, 8, 7 = 24 | 1/2/3 · 2/2/2 · 2/3/3 | **> 2** | **> 2** |
| 103 | SU(3)₂² × SU(2)₂ × SU(2)₁² | 1, 0, 9, 10, 4 = 24 | 1/2/3 · 2/2/2 · 2/2/3 | **> 2** | **> 2** |
| 177 | SU(3)₂ × SU(2)₂ × SU(2)₁ | 0, 2, 7, 8, 5 = 22 | **0/1/2 · 2/3/3** · 2/2/2 | 1 | > 2 |
| 172 | SU(3)₂ × SU(2)₂ × SU(2)₁ | 0, 1, 7, 8, 6 = 22 | 0/2/3 · 3/3/3 · **1/2/3** | 2 | > 2 |
| 166 | SU(3)₂² × SU(2)₂ | 1, 0, 9, 7, 6 = 23 | 0/1/3 · 2/2/3 · 1/1/3 | 1 | 2 |
| 13 | SU(4)₂ × SU(2)₂ × SU(3)₁ (tipo II) | 0, 2, 13, 14, 9 = 38 | 0/3/3 · 2/2/3 · 1/1/2 | 2 | > 2 |

- **Ninguno de los siete nuevos tiene un escalar con color en el multiplete de ese Higgs.**
- **Fila 169.** Color y fuerza débil son factores enteros: ningún bosón de fuerza mezcla quarks con leptones. Los pares d y L reciben masa con órdenes hasta 2, y los e hasta 3. Quedan 4 tripletes débiles, dos de los cuales la reciben a orden mayor que 3, y un octete de color con masa a orden 3. Con las reglas estrictas la tabla no cambia. El defecto: up y charm salen los dos a 3 o más, sin separar.
- **Fila 114.** Es la que mejor separa los quarks up y protege el protón. Muon y tau salen al mismo orden. La 108 está en la misma red, con los mismos pares. *(Añadido al integrar: la 115 tiene los mismos recuentos y tablas que la 108, con el otro signo de la torsión, y la 146 tampoco permite uude ni QQQL hasta orden 2, con 30 pares.)*
- **Fila 177.** La jerarquía de quarks up más limpia, pero uude ya a orden 1.
- Un orden de protón bajo **no excluye** un modelo: los campos de esa cuenta pueden ser de los pares pesados. No he separado unos de otros. Los que tienen uude a orden 0 (SU(4)₂ × SU(3)₂ × SU(3)₁, entre otros) quedan al final de la lista.

## 6. El fallo de `net_index` y los registros

**Reproducido y corregido** en un commit aparte (b818c91b). La función redondeaba las cargas a 10⁻⁶ y a veces partía una en dos: pasa en 16 de 920 modelos N = 1 al azar, y el total sale mal. Ahora las claves son enteras. Comprobación: `verify_z6i_charge_keys.py`.

**¿Se perdió algún modelo de tres familias? No.** El filtro nunca usó ese total. Usa la suma de pesos de Q, u, d, L y e en cada lectura, con tolerancia 10⁻³, y partir una carga no la cambia: 0 cambios en los 920 modelos. No hizo falta repetir el recorrido. Hay además un segundo cálculo sin `net_index`: da los mismos números de familias en las 29 028 clases de det 768. En det 192 lo he completado hoy: las otras 52 946 clases dan solo números pares, de 0 a 16, y ninguna tres. Las dos partes suman las 81 974 clases de R6186.

| registro | ¿se mantiene? | comentario |
|---|---|---|
| R6186 | sí | cuenta redes y desplazamientos; no usa el índice |
| R6187 | sí | habla de familias **completas**: sigue siendo par sin excepción y sin demostrar. Conviene añadir que Q neto solo **sí** puede ser impar (1, 3, 5) si las familias no son completas |
| R6188 | sí | |
| R6189 | sí | es la fórmula N = 3P + T₁ + T₃; no afirma paridad |
| R6250 | sí | 13 desplazamientos, 0 cargas partidas. Añadir que son 2 modelos, y que el recorrido ampliado da 198 espectros |
| R6251 | sí | estados iguales a los del motor en los dos tipos |
| R6252 | sí | **y mejora**: det 192 estaba excluido por el argumento «Q siempre par ahí». Ahora está contado directamente en sus 21 redes, con cero modelos de tres familias. Conviene cambiar esa frase en `z6i-class.md` |

**«Q neto es siempre par» y «las familias completas son pares» son dos frases distintas.** La primera es falsa en det 768 (`local-parity-of-q`); la segunda no tiene excepción. Busqué las dos en registro, `PROGRESS.md`, `DIVULGACION.md`, la nota y los informes. **Ninguna frase afirma la falsa para esta clase.** Tres conviene precisarlas:

1. `z6i-class.md`, línea 74: «ahí el número de Q es siempre par» vale solo para det 192, que es de lo que habla. Mejor sustituirla por la cuenta directa de hoy.
2. `z6i-class.md`, líneas 10 y 109, y `PROGRESS.md`, línea 12: escribir «familias completas» donde dice «familias».
3. R6187: la aclaración de la tabla.

Las frases sobre redes de dot (R6340, `local-dot-bridge.md`, nota línea 2294) hablan de otro conjunto y siguen bien.

## 7. Comprobaciones

| qué | resultado |
|---|---|
| estados con momento derecho frente al motor exacto, 12 sectores | 0 diferencias en 11 modelos: los dos tipos y nueve nuevos, entre ellos las filas 169, 114, 103, 177, 172 y 166 |
| índice frente a estados | 0 diferencias en 6 modelos |
| taquiones | ninguno en los 12 sectores: 13 guardados y los 198 espectros |
| control con supersimetría: los padres N = 1 | 514 y 568 términos cúbicos, 0 incompatibles con un superpotencial |
| bosones de fuerza | solo en el sector sin torcer; 14 neutros. No hay bosones extra en θ³ en las 25 redes de det 768 |

Los estados sin carga no salen de mi enumeración: 14 bosones de Cartan y, en algunos modelos, 8 fermiones neutros en θ³. Los da el motor y no entran en ninguna tabla. Las simetrías discretas de las 8 direcciones izquierdas invertidas no dan reglas nuevas *(argumento, no comprobado con correladores)*.

**Límites.**
- Los órdenes son cotas inferiores, los coeficientes no están calculados y todos los vevs se toman iguales.
- No he comprobado que los vevs necesarios anulen los términos D ni que el potencial los permita.
- «Espectro distinto» compara invariantes, no equivalencia: puede haber más modelos distintos, no menos.
- Cobertura del 5,5 %: no se puede decir que 14 sea el mínimo.

## 8. Propuestas de registro

- **R6260** *(numerical)* The 13 tachyon-free shifts of R6250 give two spectra. Orders of the Yukawa couplings from selection rules (lower bounds): type II passes with the top at order 0, charm at 2 or more, bottom at 2 and tau at 1; type I fails, its top is not alone at its order
- **R6261** *(numerical)* In type II the SU(4) at level 2 is not Pati-Salam: 4 = Q + (1,2)_{+1/2}, 4bar = d + singlet, 6 = u + anti-d. No bottom-tau relation, and no gauge boson exchange connects only light families
- **R6262** *(numerical, sample of 5.5 per cent)* Z6-I class of det 768 divided by (-1)^F e(p.delta): 317 cases with three net families and no tree-level tachyon, 198 spectra, 45 of them pass the table of Yukawa orders
- **R6263** *(numerical)* A model of R6262 with gauge group SU(3)_2 x SU(2)_2^3 x SU(2)_1 x U(1)^8 has 14 extra vectorlike pairs of Q, u, d, L, e, a Higgs doublet without coloured partner and top at order 1, bottom at 2, tau at 2
- **R6264** *(numerical)* Four spectra of R6262 with 24 extra pairs (rows 103, 108, 114, 115; and row 146 with 30) pass the table and allow neither uude nor QQQL up to order 2
- **R6265** *(numerical, ten models)* In the two spectra of R6250 and eight of R6262 the untwisted and theta^2 sectors have net content 3(1,1,1,1,1) or zero, so k_P = 0

R6266 a R6279 quedan libres.

## 9. Reglas, escritas y subidas antes de calcular

«Orden» es el número de vevs de escalares neutros bajo el Modelo Estándar que hay que añadir a (fermión)(fermión)(Higgs). Se usan las reglas exactas: suma cero de las 14 cargas, y suma cero de los momentos derechos y H tras los cambios de *picture*. Son condiciones necesarias: los órdenes son cotas inferiores y no calculo ningún coeficiente.

| prueba | el modelo falla si |
|---|---|
| 0. Estados | mi enumeración con momento derecho no reproduce el motor exacto en los modelos guardados, o no cumple anomalías e índice en los demás |
| 1. Top | ningún doblete Higgs da Q u H a orden 0, 1 o 2 |
| 2. Una sola familia pesada | para todo Higgs que da top, la matriz up tiene rango mayor que 1 al orden del top. Fallo *duro* si ocurre a orden 0 (no depende de los vevs). Fallo *blando* si se arregla apagando vevs |
| 3. Bottom | con el mismo Higgs (conjugado), el Q del top no tiene Q d H* a ningún orden (V_tb = 0), o lo tiene a orden menor o igual que el top en todas las elecciones |
| 4. Tau | lo mismo para L e H*: tiene que existir y a orden mayor que el top |
| 5. Pares de más | algún par d, L, u, e no recibe masa a ningún orden |
| 6. Ruptura | los neutros no dejan exactamente SU(3) × SU(2) × U(1)_Y (solo cargas) |
| 7. Protón | no elimina: se informa del orden más bajo de intercambio de bosones y de escalares |

Un modelo **pasa** si cumple 0 a 6 con un mismo Higgs. «Orden infinito» quiere decir que ninguna combinación entera de cargas lo permite.

**Búsqueda (pregunta 3).** Filtros en este orden: índice 3 exacto; ningún taquión en los 12 sectores; se rompe al Modelo Estándar con Y fuera de grupos ocultos; tabla de órdenes. Un modelo es *mejor* que el tipo II si pasa más pruebas de esta tabla, o las mismas con menos pares de más. Tope: un proceso y unas 2 horas. Diré qué fracción de clases queda cubierta.

## 10. Reproducir

`e6_z6i_fermion_sign.py` sobre las redes 25 a 45 da la cuenta directa de det 192 (unos 20 minutos; su archivo de redes lo genera `e6_z6i_types.py`). Con `PYTHONPATH=src:agents/opus-5.5-high/scripts`: `e6_z6i_odd.py` (clases y recorrido, unas dos horas), `e6_z6i_rank.py` (filtros y tabla), `e6_z6i_detail.py merge` (pares, protón), `verify_z6i_states.py` (motor exacto), `verify_z6i_charge_keys.py` (fallo corregido).

## 11. Siguiente paso: orden para la prueba de estabilidad

Masas escalares a un lazo en el origen, y después con vevs neutros. En este orden:

1. **Fila 169** (14 pares). Menos campos, tabla que pasa y color sin grupo mayor. Tiene 364 escalares reales, frente a 440 del tipo II.
2. **Fila 114** (24 pares). La mejor en protón y con charm separado.
3. **Fila 103** (24 pares). Igual de buena en protón, en otra red: sirve de control independiente.
4. **Fila 177** (22 pares). La mejor jerarquía de quarks up.
5. **Fila 172** (22 pares). La mejor jerarquía de leptones.
6. **Fila 166** (23 pares). Top a orden 0, bottom 2 y tau 1.
7. **Fila 13**, tipo II, como referencia, que ya se está calculando.

La fila 108 es reserva de la 114. El tipo I no se pasa: falla la tabla.

Antes de gastar tiempo en las masas de cada una conviene mirar solo los escalares con color o carga, que es donde ha fallado el tipo II.
