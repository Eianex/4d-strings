# R740–R744 · El censo Z6-II completo: ninguna hipercarga nueva con tres familias por debajo de 1,7, y los dos 5/3 nuevos son SU(5) con solo dos familias exactas

Registros R740–R744 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026.
Continúa [core-32.md](core-32.md) (R620–R625) y [core-37.md](core-37.md) (R720–R724). Solo usamos
los primos 2 y 3. Código: [`scripts/core39_census.py`](../scripts/core39_census.py) (por etapas,
con puntos de control) y [`src/strings4d/core_thirtynine.py`](../src/strings4d/core_thirtynine.py)
(la auditoría de R720); datos: [`tests/data/core39_census.json`](../tests/data/core39_census.json);
pruebas rápidas (unos segundos, solo leen los datos):
[`tests/test_core_thirtynine.py`](../tests/test_core_thirtynine.py).

## Respuesta corta

1. **El censo está completo hasta donde llega el método** (R740). core-32 había calculado 36 de las
   83 clases Z6-II con color de nivel 1. De las 47 que faltaban, **42 tienen ahora espectro**. Nueve
   habían fallado en core-32 por un error del programa: un marco con una fase de proyección no
   entera lanzaba una aserción que paraba la búsqueda de marcos. Ahora ese marco se salta como
   cualquier otro marco inconsistente, y siete de las nueve salen (c49, por ejemplo, en el marco
   (0, 6), el mismo que encontró core-29 a mano). Seis clases siguen sin espectro: c107 (ningún marco da una Φ entera) y
   c70, c87, c88, c89, c101 (ninguno de los 40 primeros marcos es consistente).
2. **Ninguna de las 830 lecturas nuevas tiene tres familias con k_Y ≤ 1,7** (R741). En 188 lecturas
   ya bastan tres u^c para pasarse de 1,7, o no hay tres u^c posibles. En las otras 642, la búsqueda
   acotada por 1,7 (completa por debajo de esa cota) no encuentra ninguna hipercarga con tres
   familias. Esto incluye las dos clases nuevas con su(6)₁ y so(10)₁ (c96 y c99, 34 lecturas cada
   una, todas pasan el filtro de u^c).
3. **Las 20 búsquedas que core-32 cortó, resueltas** (R742). En 14 no hay tres familias por debajo de
   1,7. Las otras 6 son las lecturas de c75 y c83 con el color y su(2)_L **dentro del su(6)₁**. Allí
   el suelo es **5/3**, pero es un ínfimo y no se alcanza. Con la Y de 5/3 exacta, todas las cargas
   están cuantizadas, Y es la hipercarga de un SU(5) (6 raíces leptoquark) y el contenido neto es
   **exactamente dos familias**: un Q̄ conjugado cae justo en −1/6 y anula una. Las hipercargas con
   tres familias netas tienen k_Y > 5/3, fuera de la escalera, y por R720 dejan cargas fraccionarias.
4. **R720 se cumple en todas las lecturas** (R743). Todo suelo terminado es ≥ 5/3. Todo valor
   cuantizado está en la escalera 5/3 + 4m. Todo 5/3 es de tipo SU(5). Los valores fuera de la
   escalera (por ejemplo 47/12 en c58) dejan cargas fraccionarias. No hay ninguna contradicción.
5. **Balance del censo Z6-II calculable** (R744). En las 78 clases con espectro, **ninguna** da tres
   familias netas con k_Y ≤ 1,7. Los únicos puntos del proyecto con tres familias exactas en el
   presupuesto siguen siendo los cuatro puntos de la forma equilibrada con su(6)₁ de R621 (fuera del
   censo Z6-II), y los cuatro son el SU(5) que no se rompe (R622).

| Registro | Contenido | Confianza |
|---|---|---|
| R740 | Arreglo de marcos y espectros de 42 de las 47 clases que faltaban (c107: Φ no entera; c70, c87, c88, c89, c101: sin marco consistente en 40) | comprobado por código |
| R741 | 830 lecturas nuevas (42 clases): ninguna tiene tres familias con k_Y ≤ 1,7 (filtro de u^c + búsqueda acotada completa) | comprobado por código |
| R742 | Las 20 búsquedas cortadas de core-32: 14 sin tres familias ≤ 1,7; c75 y c83 (3 + 3 lecturas, color y su(2)_L dentro del su(6)₁): ínfimo 5/3 no alcanzado; con la Y de 5/3, cargas cuantizadas, SU(5) y dos familias netas exactas | comprobado por código |
| R743 | Auditoría de R720 en todos los suelos terminados: ≥ 5/3; cuantizado ⇒ en la escalera; 5/3 ⇒ raíces leptoquark de SU(5); fuera de la escalera ⇒ cargas fraccionarias | comprobado por código (pesos sin masa y raíces de g0) |
| R744 | Censo Z6-II con espectro (78 de 83 clases con color de nivel 1): ninguna lectura con tres familias netas y k_Y ≤ 1,7 | comprobado por código (con las hipótesis de R620) |

## 1. Lo básico

**Qué es una lectura.** Para cada clase del censo Z6-II (R541) construimos su espectro quiral (core-17,
como en core-32). Luego elegimos dónde vive el color su(3) (dos raíces vecinas de un factor de
nivel 1) y dónde vive su(2)_L (una raíz de nivel 1 que conmute con el color). Cada elección se lee
de dos maneras: directa y conjugada CP (intercambiando 3 y 3̄). A cada elección leída de una manera
la llamamos una lectura.

**El precio k_Y.** Una hipercarga Y es una dirección del espacio de cargas. Su normalización es
k_Y = 2|Y|², con las raíces de longitud² 2. La de SU(5) da k_Y = 5/3:
3 · (1/3)² + 2 · (1/2)² = 1/3 + 1/2 = 5/6, y 2 · 5/6 = 5/3. Los acoplamientos medidos piden
k_Y entre ≈ 1,26 y ≈ 1,7 (el presupuesto).

**Tres familias.** Contamos cada tipo del Modelo Estándar (Q, u^c, d^c, L, e^c) con signo: los
multipletes con la carga correcta suman y los conjugados restan, porque un par conjugado puede ganar
masa. «Tres familias» quiere decir que los cinco índices netos son ≥ 3.

**El suelo.** El suelo es el mínimo de k_Y entre todas las Y con tres familias. Se busca con la
ramificación y poda exacta de core-30, sobre «planos»: conjuntos de igualdades del tipo «el multiplete
s tiene la carga del Modelo Estándar». El filtro rápido (R601) exige solo tres u^c. Si eso ya cuesta
más de 1,7, la lectura queda descartada.

**La escalera de R720.** Si todos los estados tienen carga cuantizada, es decir, si
Y + (doblete)/2 + (trialidad)/3 es entero para todos los estados, entonces k_Y = 5/3 + 4m
(5/3, 17/3, 29/3, …). Además, 5/3 solo sale si Y es la hipercarga de un SU(5) de raíces.

## 2. R740: el arreglo y los espectros

**El fallo de core-32.** `build_class_point` prueba los marcos de core-17 uno tras otro y se queda
con el primero consistente: cuentas enteras en los sectores torcidos, t_A central y sin anomalía
cúbica. En 9 clases (c49, c65, c67, c69, c73, c87, c89, c96, c99) algún marco que probaba tenía una fase de proyección que no es una raíz sexta de la unidad. La comprobación de
`invariant_new` lanzaba entonces una aserción, y la excepción **paraba toda la búsqueda** en vez de
pasar al marco siguiente. El arreglo trata ese marco como inconsistente y sigue
(`core_thirtytwo.build_class_point`). Así salen c49 (marco (0, 6), el de core-29), c65, c67, c69,
c73, c96 (0, 4) y c99 (0, 5). En c87 y c89 tampoco hay marco consistente entre los 40 primeros.
Otras dos clases (c81, c85) ya tenían espectro en core-32, pero no se habían barrido.

**Lo que queda sin espectro.** c107 falla antes, en `shift_frame`: ninguna elección de
automorfismo del diagrama da una Φ entera. Es la única clase con su(6)₁ + so(10)₁ que se queda
fuera; sus 6 puntos son una fracción mínima del censo. c70, c87, c88, c89 y c101 agotan los 40
primeros marcos sin encontrar uno consistente. Subir ese límite es barato de programar, pero cuesta
de 3 a 10 minutos por clase.

**Tabla** (lecturas = inmersiones × 2; «pasan» = tres u^c cuestan ≤ 1,7):

| clase | factores con color | marco | lecturas | u^c más barato | pasan | tres familias ≤ 1,7 |
|---|---|---|---|---|---|---|
| c96 | so(10), su(6) | (0, 4) | 34 | 304/219 ≈ 1,39 | 34 | ninguna |
| c99 | so(10), su(6) | (0, 5) | 34 | 304/219 ≈ 1,39 | 34 | ninguna |
| c44 | su(4) | (0, 0) | 4 | 20/3 | 0 | ninguna |
| c48 | su(4) | (0, 0) | 12 | 31/27 ≈ 1,15 | 12 | ninguna |
| c49 | su(4) | (0, 6) | 6 | 131/111 ≈ 1,18 | 5 | ninguna |
| c52 | su(4)² | (0, 1) | 16 | 80/57 ≈ 1,40 | 15 | ninguna |
| c56 | su(4)² | (0, 216) | 8 | 40/21 ≈ 1,90 | 0 | ninguna |
| c58 | su(4)² | (0, 2) | 20 | 40/33 ≈ 1,21 | 19 | ninguna (una con 47/12) |
| c60 | su(4) | (0, 333) | 10 | 131/111 | 9 | ninguna |
| c62 | su(4)³ | (0, 2) | 42 | 40/33 | 42 | ninguna |
| c64 | su(4) | (0, 216) | 14 | 592/357 ≈ 1,66 | 10 | ninguna |
| c65 | su(4) | (0, 99) | 8 | 4592/2757 ≈ 1,67 | 4 | ninguna |
| c66 | su(4) | (0, 6) | 6 | 4112/2469 ≈ 1,67 | 2 | ninguna |
| c67, c69 | su(4) | (0, 126), (0, 108) | 14 + 14 | 2176/1095 ≈ 1,99 | 0 | ninguna |
| c68 | su(4) | (0, 18) | 8 | 152/65 ≈ 2,34 | 0 | ninguna |
| c72 | su(4) | (0, 4) | 12 | 2288/1515 ≈ 1,51 | 8 | ninguna |
| c73, c74 | su(4) | (0, 10), (0, 11) | 14 + 14 | 2776/771 ≈ 3,60 | 0 | ninguna |
| c76 | su(4)² | (0, 0) | 16 | 40/33 | 15 | ninguna |
| c78 | so(8), su(4) | (0, 2) | 28 | 11/8 | 26 | ninguna |
| c80, c81 | so(8), su(4) | (0, 10), (0, 1) | 28 + 28 | 296/213 ≈ 1,39 | 24 + 24 | ninguna |
| c82 | su(4) | (0, 9) | 16 | 140/111 ≈ 1,26 | 16 | ninguna |
| c84, c85 | su(4)³ | (0, 0), (0, 108) | 24 + 24 | 40/33 | 22 + 22 | ninguna |
| c86 | su(4) | (0, 0) | 14 | 6832/4497 ≈ 1,52 | 10 | ninguna |
| c91, c92 | so(8), su(4) | (0, 0), (0, 54) | 16 + 16 | 35/24 ≈ 1,46 | 14 + 14 | ninguna |
| c94, c95 | so(8), su(4) | (0, 0), (0, 27) | 12 + 12 | 232/165 ≈ 1,41 | 10 + 10 | ninguna |
| c97, c98, c100 | so(8), su(4) | (0, 0), (0, 0), (0, 72) | 16 × 3 | 40/21 | 0 | ninguna |
| c102 | su(4)² | (0, 111) | 36 | 31/27 | 32 | ninguna |
| c103 | su(4)² | (0, 9) | 24 | 131/111 | 19 | ninguna |
| c104, c106 | su(4)² | (0, 1), (0, 0) | 36 + 36 | 140/111 | 32 + 32 | ninguna |
| c105 | so(8), su(4)² | (0, 2) | 54 | 40/33 | 54 | ninguna |
| c108, c109 | so(8), su(4)² | (0, 0), (0, 0) | 36 + 36 | 40/33 | 36 + 36 | ninguna |

Confianza: **comprobado por código**. Hipótesis: las mismas que R620 (marcos de core-17, un marco y
un representante por clase, un A2 por factor de color).

## 3. R741: la búsqueda acotada

**Por qué acotada.** core-32 buscaba el suelo exacto sin cota y cortaba a los 5 minutos o a los
200 000 nodos. Con la máquina compartida, eso daba muchas búsquedas sin terminar. Ahora buscamos
primero con la cota 1,7: la ramificación y poda descarta cualquier rama que ya cueste más de 1,7.
Así la búsqueda es **completa por debajo de 1,7**. Si encuentra un plano, ese plano es el suelo exacto
(reverificado en racionales). Si no encuentra ninguno, el suelo es > 1,7. Las 642 búsquedas
acotadas tardaron en total unos 230 segundos.

**Resultado.** Ninguna de las 642 lecturas que pasan el filtro tiene tres familias con k_Y ≤ 1,7. Con
las 188 que no lo pasan, son **830 lecturas sin ninguna hipercarga de tres familias dentro del
presupuesto**.

**Por encima de 1,7.** Después corrimos la búsqueda sin cota, con 20 segundos por lectura, para saber
el valor. De las 642, **609 no tienen ninguna hipercarga con tres familias, a ningún precio**
(la búsqueda sin cota termina sin planos). Cuatro tienen un suelo finito: 47/12 ≈ 3,92 (c58),
95/12 ≈ 7,92 (c76) y 13/6 ≈ 2,17 (c94 y c95, conjugadas; ese ínfimo tampoco se alcanza). En las 29
restantes, la búsqueda sin cota se cortó a los 20 s, y solo sabemos que el suelo es > 1,7.

**c96 y c99** (su(6)₁ + so(10)₁) merecen una frase: tienen inmersiones de tipo SU(5) (el color y
su(2)_L dentro del su(6) o del so(10)), y las 68 lecturas pasan el filtro de u^c (el más barato,
304/219 ≈ 1,39). Aun así, ninguna tiene tres familias en el presupuesto. Que el SU(5) quepa en g0 no
basta: el espectro de estas dos clases no lleva tres familias de ese SU(5).

Confianza: **comprobado por código** (búsquedas completas con la cota; los planos que se encuentran
se reverifican en aritmética exacta).

## 4. R742: las búsquedas que core-32 había cortado

Repetimos las 20 búsquedas con la cota 1,7, con hasta 2 millones de nodos y 10 minutos cada una.
Todas terminan, y la más larga tarda 502 s (D4 + E8², (2, 0)/(3, 0), conjugada).

* **Forma equilibrada** (7 lecturas: A2 + D4 + E6 + E8, D4 + E7 + E8 ×2, D4 + E8² ×4): ninguna tiene
  tres familias ≤ 1,7. En todas, el color y su(2)_L están en factores distintos. Se confirma lo que
  core-32 esperaba por la conjetura.
* **Z6-II** c57, c59, c61 ×2, c63, c77, c93: ninguna ≤ 1,7.
* **c75 (so(7)₁ + sp(6)₁ + su(6)₁ + su(2)₃ + u(1)⁴) y c83 (so(8)₁ + su(6)₁ + su(2)₁³ + su(2)₃ +
  u(1)⁶)**, las tres lecturas directas con el color y su(2)_L **dentro del su(6)₁**: el suelo de
  tres familias es **5/3**, pero no se alcanza.

**Qué pasa en c75 y c83.** El plano óptimo fuerza tres Q con Y = 1/6, tres u^c con −2/3, y así con
los demás tipos. En su punto de norma mínima (k_Y = 5/3 exacto), un multiplete conjugado Q̄ = (3̄, 2)
cae también en −1/6 y se cancela con uno de los Q. Pasa lo mismo con u^c, d^c, L y e^c. A 5/3
exacto, el contenido neto bajo SU(3) × SU(2) × U(1)_Y es

  **exactamente 2 × (Q + u^c + d^c + L + e^c) y nada más**

(lo mismo en las seis lecturas). Con esa Y:

* los 402 pesos sin masa de c75 (405 en c83) y las 68 raíces de g0 (62 en c83) tienen carga
  cuantizada;
* k_Y = 5/3 está en la escalera;
* hay **6 raíces leptoquark** (12 contando ±): raíces de g0 que son triplete de color y doblete de
  su(2)_L, con |Y · r| = |Y|² = 5/6. Por Cauchy–Schwarz, su proyección es ±Y: Y es la hipercarga de
  SU(5) ⊂ su(6)₁, el caso de igualdad de R720.

Si nos movemos un poco dentro del plano, la coincidencia se rompe y vuelven las tres familias netas.
Pero entonces k_Y > 5/3, fuera de la escalera, y por R720 alguna carga es fraccionaria. Conclusión:
**en c75 y c83 no hay tres familias con cargas enteras en el presupuesto**. Hay dos familias de
SU(5) exactas (el mismo tipo de resultado que c49 en core-29: dos familias exactas a 5/3).

Confianza: **comprobado por código** (búsqueda acotada completa; `core_thirty.verify` en
racionales; auditoría `core_thirtynine.reading_audit`).

## 5. R743: la auditoría de R720

Para cada suelo terminado, a la Y del mínimo comprobamos:

(a) el suelo; (b) si todos los pesos sin masa **y todas las raíces de g0** tienen carga cuantizada
(Y + n/2 + (p + 2q)/3 ∈ ℤ). No es «todo el retículo»: en estos puntos de CFT no construimos los
estados masivos. Es la parte que podemos enumerar. (c) Si el valor está en la escalera 5/3 + 4m.
(d) Cuántas raíces leptoquark hay (el criterio de SU(5) de R720).

| lectura | suelo | ¿cuantizado? | ¿escalera? | raíces leptoquark |
|---|---|---|---|---|
| c75 1/1/1, 1/1/2, 1/1/3 (directa) | 5/3 (ínfimo) | sí (0 de 402 pesos, 0 de 68 raíces) | sí | 6 (± 12) |
| c83 1/1/1, 1/1/2, 1/1/3 (directa) | 5/3 (ínfimo) | sí (0 de 405, 0 de 62) | sí | 6 (± 12) |
| c58 3/4/8 (directa) | 47/12 ≈ 3,92 | no (292 de 434 pesos, 6 de 54 raíces) | no | 0 |
| c79 3/7/11 (conjugada, core-32) | 13/6 | no (108 de 404, 12 de 48) | no | 0 |
| c90 5/0/8 (conjugada, core-32) | 13/6 | no (168 de 435, 40 de 80) | no | 0 |
| c76 3/5/6 (directa) | 95/12 ≈ 7,92 | no (232 de 362, 6 de 44) | no | 0 |
| c94 0/2/1, c95 0/3/1 (conjugadas) | 13/6 (ínfimo) | no (108 de 350 y de 348; 12 raíces) | no | 0 |

En todos los casos se cumple la predicción: cuantizado ⇒ en la escalera; fuera de la escalera ⇒ hay
cargas fraccionarias; 5/3 ⇒ SU(5). **Ninguna lectura contradice R720.**

Confianza: **comprobado por código** (prueba `test_r742_r720_checks`).

## 6. R744: el balance

| conjunto | clases | lecturas | tres familias ≤ 1,7 |
|---|---|---|---|
| core-32 (Z6-II) | 36 | ver core-32 | ninguna (las 13 cortadas, resueltas aquí: solo c75 y c83 llegan a 5/3, con dos familias) |
| core-39 (Z6-II) | 42 | 830 | ninguna |
| sin espectro | 6 (c70, c87, c88, c89, c101, c107) | — | no se sabe |
| forma equilibrada (R520) | 5 de 6 | 7 cortadas, ahora resueltas | solo las cuatro de R621 (5/3, SU(5)) |

**Para el objetivo.** El censo Z6-II calculable no tiene ningún punto con tres familias netas en el
presupuesto, ni siquiera con cargas fraccionarias. Las dos únicas lecturas nuevas que llegan a 5/3
(c75, c83) son SU(5) y dan solo dos familias exactas. Con R720 y R622, el panorama queda así:
**cargas enteras + k_Y ≤ 1,7 obliga a un SU(5) de nivel 1, y dentro del censo Z6-II ese SU(5) nunca
lleva tres familias**. Los cuatro puntos de R621 siguen siendo la única puerta, y por eso las líneas
activas son romper su su(6)₁ de forma geométrica (core-36) o permitir cargas fraccionarias confinadas
(core-38).

Confianza: **comprobado por código** dentro de las hipótesis de R620 (un marco y un representante por
clase). Las seis clases sin espectro y el punto A1 + D4 + E6 + E8 quedan fuera.

## 7. Lo que no está hecho

* **A1 + D4 + E6 + E8.** El método sin χ falla una aserción sin mensaje tras unos 30 minutos. La
  causa más probable es el redondeo `fr` (denominador ≤ 1000 en las cargas y ≤ 100 000 en la forma
  invariante). No era barato de diagnosticar sin una ejecución de 30 minutos, así que no lo
  intentamos en esta sesión.
* **Seis clases sin espectro**: c107 (Φ no entera con ninguna elección de diagrama) y c70, c87, c88,
  c89, c101 (subir el límite de 40 marcos).
* **Suelos exactos por encima de 1,7**: solo con 20 s por lectura (sección 3). Para la pregunta del
  presupuesto no hacen falta.
* **Cuantización en todo el retículo**: la auditoría mira los pesos sin masa y las raíces de g0, no
  los estados masivos.

## Siguiente paso

1. Subir el límite de marcos en las cinco clases sin marco consistente, y diagnosticar c107 (las
   únicas que faltan; c107 tiene su(6)₁ + so(10)₁).
2. El resultado refuerza core-36 y core-38: dentro de las construcciones calculables, la única forma
   de tener tres familias con k_Y ≤ 1,7 es el SU(5) de R621, o cargas fraccionarias confinadas.
