**Decisión del 4D que esta nota cambia:** qué papel damos a los cuatro planos. A la izquierda son el lugar del espacio y de una fuerza oculta, no el de la materia. La materia y las cargas conocidas salen de los otros dos bloques, los que llevan el elemento de orden 6.

# CORE-4: de los cuatro planos a las cargas y a la materia (R10760–R10772 propuestos)

> **Nota del 30 de diciembre de 2026, integración 84.** El 1/6 de la carga del quark y el 1/6 del giro no están obligados a ser la misma operación (R13711, `core-sameturn`). Aquí se encuentran en una clase de cuerdas; no es una ley.

`opus-5.5-high` (Opus 5.6), 29-12-2026. Rama `opus-5.5-high/core-bridge`. Un autor, sin revisar. La cuenta inversa de los ángulos es de Astra ([CONSTRUCCION.md](../../../CONSTRUCCION.md)). Qué estado de 1/6 sobrevive es de `core-mode`.

## 1. La página corta

**Resultado.** Hay una cuerda de cuatro dimensiones en la que la misma operación hace dos cosas: da el vacío −2 × (1/24 + 1/48 + 1/72 + 1/144) = −1/6 y deja como fuerzas SU(2), SU(3) y SU(6). Esa operación es la exponencial de la hipercarga conocida. **Lo que falla es la materia:** con las cargas enteras no salen tres familias.

**Los tres pasos, vistos por las fuerzas.** Los 24 bosones izquierdos se ordenan en tres bloques de 8, tres copias del grupo E8. Uno queda quieto. En cada uno de los otros dos actúa un elemento g de orden 6, que es el producto de su parte de orden 2 y su parte de orden 3.

1. **Paso 1, no se hace nada.** El vacío es −1. Cada bloque conserva E8 entero.
2. **Paso 2, solo la parte de orden 2.** El vacío es −1/2. E8 se rompe en E7 × **SU(2)**. Lo nuevo es la fuerza débil, con dobletes.
3. **Paso 3, se añade la parte de orden 3.** El vacío es −1/6. Queda SU(6) × **SU(3) × SU(2)**. Lo nuevo es el color, con tripletes. Si el 3 actúa solo, el vacío es −1/3 y queda E6 × SU(3).

La regla es: **el primo 2 separa la fuerza débil, el primo 3 separa el color, y el campo que siente los dos es el doblete de quarks Q**. La exponencial de la hipercarga, exp(2πiY), es ese elemento g. Al cubo da −1 en los dobletes débiles. Al cuadrado da el tercio del color. En Q vale un sexto porque Y = 1/6.

**Los cuatro planos.** El bloque quieto contiene cuatro planos iguales e intercambiables. Uno es el espacio y los otros tres llevan una fuerza E6. A la derecha hay otros cuatro planos de la misma forma, con los giros 0, 1/6, 1/6, 1/3. Los une una sola etiqueta que vale 0, 1 o 2. **Ningún estado sin masa lleva carga de esos tres planos.**

**Qué ata las dos mitades.** El número de sector, de 0 a 5. A la derecha dice cuántas veces se aplica el giro. A la izquierda dice cuántos índices de SU(6) lleva el estado: 6 en el sector 1, 15 en el 2, 20 en el 3. El producto 6 × 15 × 20 es neutro porque 1 + 2 + 3 = 6. Es la regla 1/6 + 1/3 + 1/2 = 1 de `core-mode`, leída en las cargas.

### Los dos treses

- **Los tres sectores que se acoplan (1, 2, 3) no son las familias.** Son los tres miembros de una misma masa: Q, el quark antidoblete y el Higgs.
- **Los tres planos internos tampoco dan tres copias iguales.** Los dos de 1/6 dan una pareja. El de 1/3 da un campo con otra carga.
- **El único candidato a número de familias es 2 + 1 por origen:** la pareja de los planos de 1/6, más una sola del sector de 1/6. En esta cuerda los Q aparecen justo así. Además, solo la solitaria recibe masa a primer orden. Pero cada «una» es un sexteto, así que hay 18 Q, no 3.

### Impuesto, deducido, primer fallo

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, tres planos internos girados en una red, supersimetría | IMPUESTO | – |
| Vacío derecho −1/6 | IMPUESTO | – |
| Los 24 izquierdos son tres E8, uno queda quieto y los otros llevan los ciclos 2, 3 y 6 | IMPUESTO | – |
| Los únicos giros son (0, 1/3, 1/3) y (1/6, 1/6, 1/3) | DEDUCIDO | symbolic, lista completa |
| La red derecha es la de E6 y el plano del espacio es A2 | DEDUCIDO | symbolic |
| g = exp(2πiY) y las fuerzas SU(6) × SU(3) × SU(2) | DEDUCIDO | symbolic, exacto |
| La cuerda es consistente: niveles, anomalías, sin taquión | DEDUCIDO | numerical |
| Como mucho dos copias iguales de un campo, en toda la clase sin giro izquierdo | DEDUCIDO | numerical, lista completa |
| Los cuatro planos intercambiables de Leech admiten el giro | **FALLA** | symbolic |
| Cargas enteras y tres familias a la vez en esta cuerda | **FALLA, primer fallo** | numerical |

## 2. El mapa entre los cuatro planos

### 2.1. Qué giros caben

Un giro de una red de rango 6 tiene un polinomio de coeficientes enteros. He listado todos los que dan vacío −1/6.

| Giro de los tres planos | Primer fermión | ¿Supersimétrico? |
|---|---|---|
| 0, 1/3, 1/3 | 1/6 | sí; deja quietos dos planos, no distingue manos |
| **1/6, 1/6, 1/3** | **1/6** | **sí** |
| 0, 1/6, 1/2 | 0 | no |
| 1/12, 1/6, 5/12 | 1/12 | no |
| 1/8, 1/6, 3/8 | 1/8 | no |
| 1/6, 1/4, 1/4 | 1/4 | no |

Pedir que el primer fermión cueste 1/6, o pedir supersimetría, deja las dos primeras filas. No hace falta suponer orden 6, planos iguales ni mínimos iguales. Eso quita una hipótesis a la cuenta de Astra a cambio de otra: que el giro respete una red. Con materia de una sola mano queda solo la segunda fila.

### 2.2. La obstrucción

En la red de Leech los cuatro planos intercambiables forman la red A2 ⊗ D4 (R2084, R2200). **El giro (0, 1/6, 1/6, 1/3) no puede actuar en ellos.** Dos pruebas:

1. **Directa.** Las 6912 simetrías de A2 ⊗ D4 dan 30 polinomios característicos. El del giro no está.
2. **Por la derecha.** Si la izquierda no toca la etiqueta que une los dos lados, el giro derecho tampoco puede tocarla. Entonces el determinante de la red derecha es como mucho det(1 − giro) = 1 × 1 × 3 = 3. Los planos de Leech piden 12. Con determinante 3 y rango 6 solo queda E6.

El 12 corresponde al otro giro, (1/6, 1/3, 1/2): 1 × 3 × 4 = 12. Por eso la línea antigua de Leech usaba ese. Su vacío derecho vale 0, no −1/6.

### 2.3. Dónde sí hay cuatro planos iguales

Con determinante 3 el plano del espacio es A2. Cuatro planos A2 pegados forman E8 = A2 + E6, a la izquierda y a la derecha. **Es el mismo objeto en ambos lados.** El intercambio con el plano del espacio vale para la red, no para la teoría: el espacio es continuo y los otros tres son compactos (R9000 a R9010).

El giro derecho no puede girar plano a plano los tres A2 de E6. Si los respeta, tiene que girar uno y **permutar los otros dos**: con giros plano a plano la etiqueta (1, 1, 1) iría a (−1, −1, 1), que no está permitida. Aquí nace el 2 + 1 de la derecha.

### 2.4. Los cuatro términos y los cuatro planos

- **Cadena de permutaciones (R7912, R7921).** Los 24 bosones son 12 planos. Se permutan en ciclos de 1, 2, 3 y 6 planos. Quedan **cuatro planos colectivos, uno por término**: 1/24 es el espacio, y 1/48, 1/72 y 1/144 llevan SU(3) a niveles 2, 3 y 6. Admite el mismo giro derecho. No son intercambiables, porque sus escalas son 1, 2, 3 y 6. Esa cuerda no tiene un SU(2) débil propio y sin desplazamiento no distingue manos.
- **Los cuatro iguales y los cuatro desiguales son dos marcos de la misma red D4.** Se parte de 1, i, j, k, de longitudes al cuadrado iguales. Se cambia a:
  1. 1, el espacio: norma 1.
  2. i − j, la diferencia de dos: norma 2.
  3. i + j + k, la suma de los tres: norma 3.
  4. i + j − 2k, el resto: norma 6.

El orden 2 intercambia i y j. El orden 3 recorre los tres. Los números 2, 3 y 6 son las normas de esos modos. Para el plano i, su reparto entre los modos es 1/2 + 1/3 + 1/6 = 1: es el teorema de Pitágoras. *Symbolic.* La relación entre las dos cuerdas es de marcos, salvo una escala global. No es una equivalencia física.

### 2.5. ¿Es 24 = 2 × 3 × 4 el mismo factor en ambos?

| Factor | En nuestras cuerdas | ¿Mismo objeto? |
|---|---|---|
| 4 | cuatro planos A2 dentro de cada E8, a izquierda y derecha | **sí**, unidos por la etiqueta de E6 |
| 2 | dos coordenadas por plano | no es el primo 2 de la operación |
| 3 | tres bloques E8 | no es el primo 3 de la operación |

## 3. Las cargas

### 3.1. La prueba de g = exp(2πiY)

1. En una hebra de d copias, avanzar una posición es la matriz cíclica de SU(d). Sus valores propios son las d raíces de la unidad. Equivale a un desplazamiento ρ/d, con ρ la suma de pesos fundamentales.
   *Corrección del 29-12-2026, de Astra (R2452):* con d par la permutación desnuda tiene determinante −1 y no está en SU(d). Hay que tomar el levantamiento con la fase exp(πi/d). Su sexta potencia es central y vale 1 en E8 por la etiqueta que une los factores. El desplazamiento ρ/d y el resto de la prueba no cambian. Que el elemento sea único (también R2452) no hace única la elección de Y para la materia.
2. Para d = 2, 3 y 6 juntos, el desplazamiento tiene norma 1/8 + 2/9 + 35/72 = 5/6. La energía que añade es 5/12, igual a la de los ciclos.
3. Sobre las 248 direcciones de E8 el elemento tiene espacios propios de 46, 36, 45, 40, 45 y 36. El 46 es SU(6) × SU(3) × SU(2): 35 + 8 + 3.
4. Los vectores más cortos de su clase son seis. Cada uno es la hipercarga Y de SU(5): Y² = 5/6, k_Y = 2 × 5/6 = 5/3, y sus valores en E8 son los conocidos (Q 1/6, u −2/3, d 1/3, L −1/2, e 1).

*Symbolic; el programa lo repite con decimales y tolerancia 10⁻⁶.* Un aviso: el SU(2) que sobrevive es conjugado del ciclo de 2, no el mismo subgrupo. La lectura «ciclo 2 → débil, ciclo 3 → color» es rigurosa para las **potencias** de g: g³ deja E7 × SU(2) y g² deja E6 × SU(3).

**Relación con lo anterior.** R1140 y R1600 ya tenían exp(2πiY) en SU(6) y Y² = 5/6. R1204 proponía identificar el Z6 de las cargas con el Z6 de la permutación 6A y se refutó (R1210) para el Z6 que cuenta sectores en orbifolds de Leech. Aquí el que coincide es otro: el propio elemento que tuerce. **R1210 sigue en pie; no se extiende a este caso.**

### 3.2. La cuerda

Izquierda E8 × E8 × E6, con g en los dos E8. Derecha, red E6 y giro (1/6, 1/6, 1/3). Los vacíos coinciden: −1 + 2 × 5/12 = −1/6. Fuerzas: [SU(6) × SU(3) × SU(2)]² × E6. Salen 692 campos quirales, sin taquión y sin anomalías.

Entre paréntesis, (SU(6), SU(3), SU(2)) de cada bloque. Falta escribir lo mismo con los bloques cambiados.

| Sector | Campo | Copias |
|---|---|---|
| 0 | (6̄, 3, 2; 1, 1, 1) | 2, los planos de 1/6 |
| 0 | (15, 3, 1; 1, 1, 1) | 1, el plano de 1/3 |
| 1 | (1, 3, 2; 6, 1, 1) | 1 |
| 2 | (1, 3̄, 1; 6̄, 1, 2) | 2 |
| 2 | (1, 3̄, 1; 15, 1, 1) | 1 |
| 3 | (1, 1, 2; 20, 1, 1) | 1 |
| 3 | (1, 1, 2; 6, 3̄, 1) | 1 |

Hay 2880 términos de tres campos, 720 de cada uno de los cuatro tipos: 000, 033, 123 y 222.

### 3.3. Dónde fallan las cargas

La hipercarga es el propio elemento que tuerce, y eso tiene un precio: **un estado del sector a tiene la carga desplazada −a/6**. Las tres maneras de leer el Modelo Estándar son:

| Dónde viven las fuerzas | k_Y / k_2 | Cargas | Q netos |
|---|---|---|---|
| Un bloque | 5/3 | sextos sueltos en los sectores 1, 2 y 3 | 18 dobletes de color, seis de ellos con carga fraccionaria |
| Un bloque, más una raíz del otro | 17/3 | enteras | 15 Q y 3 dobletes con Y = −5/6 |
| Los dos bloques a la vez | (10/3)/2 = 5/3, niveles 2, 2, 10/3 | **enteras** | **0** |

- **Por qué dos bloques.** Cada bloque que comparte las fuerzas añade ±1/6. Con uno no se cancela. Con tres da ±1/6 o ±1/2. Solo dos lo cancelan. El 2 de «dos direcciones» y este 2 coinciden en el reparto de los 24 en bloques de 12 hebras. *Es una coincidencia sugerente, no una deducción de D = 4.*
- **Por qué da cero.** Cambiar un bloque por otro es una simetría del espectro y manda cada carga a su opuesta. Toda la materia queda emparejada. Es demostración para esta cuerda.
- **Las cargas sueltas tienen una salida.** Todo estado girado lleva también carga del segundo bloque. Si ese bloque confinara, los compuestos tendrían carga entera. No está demostrado que lo haga, y con toda la materia ligera SU(6) no confina (coeficiente −18).

*Precisión del 29-12-2026 (`core-families`):* el cero es de esta lectura, con el color y la fuerza débil que g deja en los dos bloques. Otras lecturas de la misma cuerda dan 6, 12 o 24 familias con cargas enteras y los mismos niveles. Además, ningún campo ligero une aquí las dos copias de cada fuerza, así que esta lectura no se alcanza con los campos sin masa.

Los niveles (2, 2, 10/3) son los de M1. M1 sí tiene tres familias, así que el cero es de esta cuerda y no de esos niveles.

## 4. Qué predice sobre la materia sin elegir valores

1. **Nunca tres copias iguales.** En toda cuerda con este giro y sin giro izquierdo, un campo se repite como mucho dos veces: 2 en el sector 0, 1 en el 1, 2 en el 2 y 1 en el 3. «Copia» es mismo sector y misma carga izquierda, oculta incluida. Tres familias exigen al menos dos orígenes. *Numerical, lista completa del lado derecho.*
2. **El 2 + 1 lo hace el primo 2.** Con solo el orden 3, los tres planos giran 1/3 y dan tres copias iguales. Al añadir el orden 2, la pareja y la solitaria tienen signo opuesto bajo él. En esta cuerda ese signo es el de la fuerza débil: la pareja son dobletes y la solitaria, singletes.
3. **La solitaria es la pesada.** Un campo de los planos de 1/6 solo se acopla con otros dos sin girar. Aquí eso permite Q Q D y no una masa. El Q del sector 1 sí tiene masa a primer orden con los sectores 2 y 3. Una familia pesada y dos ligeras es lo que se ve en los quarks. Con otras cargas izquierdas puede cambiar: M42 tiene dos pesadas iguales.
4. **Hay tripletes D de color** con los que se acoplan dos Q. Son necesarios en esta cuerda y peligrosos para el protón.
5. **Una fuerza E6 sin materia ligera.** Viene de los tres planos. Sus primeros estados cargados están en energía 1/6: α′M²/4 = 1/6. M30 también tiene un E6 puro.

**Comparación con la naturaleza.** Acierta en la forma 2 + 1 y en que color, débil e hipercarga van atados por un Z6 (Tong, arXiv:1705.01853, ya usado en R1204). Falla en el número: 18 en vez de 3.

**Comparación con otros giros de vacío −1/6.** (0, 1/3, 1/3) deja cuatro direcciones quietas y no distingue manos. Los otros cuatro de la tabla 2.1 no tienen supersimetría y su primer fermión no paga el vacío; no he construido sus cuerdas.

### Una idea por comprobar: las mezclas de los neutrinos

El cambio del marco de planos iguales al de modos 2, 3 y 6 tiene cuadrados (1/2, 1/3, 1/6), (1/2, 1/3, 1/6) y (0, 1/3, 2/3). Es la mezcla «tribimáxima» de Harrison, Perkins y Scott (hep-ph/0202074). Lam (0804.2622) la liga al grupo S4, el de las permutaciones de cuatro objetos.

| | Tribimáxima | Medido (NuFIT 6.0, arXiv:2410.05380, tabla 1) |
|---|---|---|
| sen²θ12 | 1/3 | 0,307 a 0,308 ± 0,012 |
| sen²θ23 | 1/2 | entre 0,47 y 0,56 |
| sen²θ13 | **0** | **0,022**: excluye la forma exacta |

*Heuristic.* Solo tendría sentido si las tres familias de leptones fueran los tres planos, y en esta cuerda no lo son: sus planos no llevan materia ligera.

## 5. Veredicto: qué dice esta estructura que no dice la supercuerda en diez dimensiones

| Enunciado | Confianza |
|---|---|
| El orden 2 separa SU(2) y el orden 3 separa SU(3) dentro de E8 | symbolic; elegir E8 y g está impuesto |
| La hipercarga en sextos es el mismo elemento que da 1/72 y 1/144 | symbolic, en esta cuerda |
| La materia tiene una sola mano y sus sectores suman 1 + 2 + 3 = 6 | numerical |
| No hay tres copias iguales, sino pareja y solitaria | numerical, toda la clase |
| Los tres planos internos llevan una fuerza oculta sin materia ligera | numerical, en esta cuerda |
| Tres familias | **no lo predice** |
| Cuatro dimensiones | **no lo predice**: tres planos internos están puestos |

**Para la ley 26 → 10 → 4.** Los tres pasos admiten una lectura en fuerzas, además de la de energías: E8, luego E7 × SU(2), luego SU(6) × SU(3) × SU(2). El paso 2 izquierdo es una rotación de orden 2 y no crea por sí solo los fermiones del espacio. Eso sigue viniendo de la derecha.

## 6. Límites

- La cuerda se ha elegido por estructura entre las admisibles, sin buscar. No es un candidato a nuestro universo.
- «Tres E8» es una elección. Otra red puede llevar los mismos ciclos con otras fuerzas.
- No he mirado vacíos, coeficientes ni rupturas de SU(6).
- La lectura con una raíz del otro bloque es la de menor k_Y con las fuerzas en un solo bloque y nivel 1. Otras más largas no están miradas.
- Los estados de energía 1/6 con carga E6 se cuentan sin osciladores.

## 7. Comprobaciones hechas

- `python core_bridge.py ../data/core_bridge.json` desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=.`: medio minuto. Datos en [core_bridge.json](../data/core_bridge.json).
- Control: una media vuelta de dos planos sí es simetría de A2 ⊗ D4, y el programa la encuentra.
- Anomalías cúbica y lineal en cuatro direcciones al azar de rango 22: menores que 10⁻⁸.
- El motor de la cuerda es el de `sixth_susy_engine.py` y `turn_theorem_spectrum.py`, ya usado en M30. No hay segundo programa.
- `ruff` limpio. No he corrido pytest ni Lean.

## 8. Entradas propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R10760 | Among lattice rotations of three planes with NS vacuum −1/6, only (0,1/3,1/3) and (1/6,1/6,1/3) are supersymmetric or have first fermion mode 1/6 | symbolic |
| R10761 | No symmetry of A2 ⊗ D4 has angles (0,1/6,1/6,1/3); with the glue untouched the right determinant is at most 3, so the right lattice is E6 and the spacetime plane A2 | symbolic |
| R10762 | The turn acts on A2³ in E6 by turning one plane and exchanging the other two | symbolic |
| R10763 | The equal frame 1, i, j, k of D4 and the frame 1, i−j, i+j+k, i+j−2k of norms 1, 2, 3, 6: the terms are normal modes of three equal planes | symbolic |
| R10764 | The product of cycles 2, 3, 6 in E8 is conjugate to exp(2πiY) with Y the SU(5) hypercharge; g³ leaves E7 × SU(2), g² leaves E6 × SU(3), g leaves SU(6) × SU(3) × SU(2) | symbolic |
| R10765 | The string E8 × E8 × E6 with g in both E8 and right turn (1/6,1/6,1/3): vacua −1/6 on both sides, 692 chirals, no anomaly, no tachyon | numerical |
| R10766 | In it the sector number equals the SU(6) class, so 6·15·20 is the rule 1 + 2 + 3 = 6 | numerical |
| R10767 | In it charges in sector a are shifted by −a/6 when the forces live in one block at k_Y = 5/3; whole charges need k_Y = 17/3 or both blocks | numerical |
| R10768 | With the forces on both blocks (levels 2, 2, 10/3) charges are whole and the exchange of the blocks makes the matter vector-like | symbolic |
| R10769 | Every string of this turn without left turn has at most two equal copies of a field | numerical |
| R10770 | In it the quark doublets are 2 + 1 sextets and only the single one, from sector 1, has a first-order mass term | numerical |
| R10771 | In it no massless state is charged under the E6 of the three internal planes; the first ones are at level 1/6 | numerical |
| R10772 | The change of frame of R10763 has the squares of tri-bimaximal mixing; a link with leptons is not established | heuristic |

R10773 a R10779 quedan libres.

## 9. Siguiente paso exacto

Conservar g y romper el intercambio de los dos bloques, que es lo que da cero familias. Una sola prueba en papel: añadir un segundo elemento de orden 3, h, que actúe de forma distinta en cada bloque y valga lo mismo en la hipercarga de ambos. Calcular solo el número neto de Q con las fuerzas en los dos bloques. Si es cero para todo h así, esta cuerda queda como modelo de las cargas y no de las familias.

## 10. Estado para el mapa

- Cuerda del elemento común (E8 × E8 × E6, g en los dos E8): **en reserva**. Explica las cargas; no da tres familias.

## Nota al integrar (29 de diciembre, integración 58)

- **Paso 1 de 3.1, precisión de Astra (R2452, en su rama).** Para un ciclo de longitud par d, la permutación sola tiene determinante −1 y no está en SU(d). Hay que tomar el levantamiento con la fase exp(πi/d). Con él, los valores propios son los del desplazamiento ρ/d que usa el informe, y el resto de la cuenta no cambia.
- Astra encuentra además que, entre las 20 clases de E8 de orden exactamente seis, solo la de R10764 tiene energía 5/12 por bloque. Es suyo y preliminar. Que el elemento sea único no fija cómo se lee Y sobre la materia.
- `core_bridge.py` se ha repetido y da el mismo fichero de datos. La suma 1/8 + 2/9 + 35/72 = 5/6 está rehecha a mano.
