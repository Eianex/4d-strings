**Qué se ha construido:** las cuatro cuerdas guardadas con k_Y = 7/5 y 3/2 (M39, M40, M46, M47), divididas por la paridad R para que no quede ninguna supercompañera. Salen 31 espectros con tres familias limpias (todos con taquión, los mejores con *uno solo y neutro*) y 9 divisiones con tres familias *sin ningún taquión*, pero con otra hipercarga.
**Qué elección cambia:** la cuerda de trabajo *sigue siendo supersimétrica*, y ahora se sabe por qué. No es por las familias, ni por el top, ni porque sin supersimetría haya siempre taquión. Es porque ninguna división reúne a la vez «sin taquión», «cargas sueltas confinadas» y «fuerzas que se juntan».
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, la regla que dice cuántos taquiones esperar antes de calcular, las dos listas y el primer ejemplo de tres familias, un solo up pesado, sin supercompañeras y sin taquión con k_Y = 5/3. Comprobación: que con solo lo conocido las fuerzas piden k_Y ≈ 1,29 (ya estaba en R11540 a R11553 y R17298).

# build-nosusy13: sin supercompañeras y con las fuerzas juntas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17299 a R17306 y R17317 a R17326, solo propuestas. Un autor, un programa, sin lector, nivel árbol. Programa: [build_nosusy13.py](../scripts/build_nosusy13.py). Salida: [build_nosusy13.txt](../data/build_nosusy13.txt). Listas: [build_nosusy13.json](../data/build_nosusy13.json). Sin sorteos y sin ajustes.

## 1. Una página para el propietario

**Paso 1. Por qué aparece el taquión.** Un taquión es un estado con masa al cuadrado negativa: dice que el vacío elegido no es estable. En estas cuerdas necesita dos mitades.

- *Mitad derecha.* Al quitar las supercompañeras aparece una puerta con energía −1/6. Está siempre, en todas.
- *Mitad izquierda.* Tiene que haber un vector con la misma energía: (longitud)² ÷ 2 − 1 = −1/6, es decir (longitud)² = 5/3.

La puerta está siempre abierta. Lo que decide es si *hay alguien al otro lado*: un vector de longitud² 5/3 y con la fase buena.

**Paso 2. Cuántos esperar.** La cantidad media de esos vectores se calcula a mano, con el volumen de una esfera de 22 dimensiones:

| | Puertas | Taquiones esperados | Probabilidad de cero |
|---|---:|---:|---:|
| Las cuatro cuerdas nuevas | 1 | 3,9 | 2 % |
| Las de build-nosusytop | 3 | 7,7 | 0,04 % |

En las cuatro nuevas he contado una media de 4,1 a 4,3 taquiones, y cero en el 1,6 a 2,8 % de los casos. *La estimación acierta.* Por tanto:

- que las 115 con dos copias tuvieran todas taquión *no pide ninguna razón especial*: es lo normal;
- lo raro eran las 18 sin taquión, y todas salen de una misma cuerda madre;
- no hay una regla «dos copias, luego taquión».

**Paso 3. Las cuatro cuerdas, con su hipercarga.** He recorrido *todas* las divisiones que conservan color y fuerza débil y dejan los quarks Q y u como fermiones.

| | M39 | M40 | M46 | M47 |
|---|---|---|---|---|
| k_Y/k₂ | 7/5 | 7/5 | 3/2 | 3/2 |
| Divisiones distintas | 720 | 768 | 1280 | 960 |
| Sin taquión | 13 | 7 | 20 | 23 |
| Tres familias limpias | 11 | 7 | 9 | 4 |
| **Las dos cosas** | **0** | **0** | **0** | **0** |
| Menos taquiones con tres familias | 2 | **1** | **1** | 3 |
| Quarks up a primer orden | dos iguales | dos iguales | ninguno | ninguno |

**Paso 4. La mejor con esta hipercarga: M40, división 719.** Tres familias. Todas las cargas sueltas quedan encerradas por fuerzas ocultas, como los quarks dentro del protón. *Un* taquión, sin carga ninguna bajo nuestras fuerzas ni bajo las ocultas no abelianas. Su defecto: el top y otro quark up salen igual de pesados.

**Paso 5. La sorpresa: M47, división 586.** Si dejo que la hipercarga sea otra, hay 9 divisiones con tres familias y *sin taquión*. En una de ellas, además, a primer orden *solo un quark up* puede pesar. Es lo que pedía la regla del top, sin supercompañeras y sin taquión. Falla en dos cosas: su k_Y es 5/3, no 1,3, y tiene partículas con carga 1/4 y 1/2 que ninguna fuerza encierra.

**Paso 6. Las fuerzas.** Con solo las partículas conocidas:

| k_Y | Se juntan hipercarga y débil en | Al color le falta | Error en 1/α_Y a la escala de la cuerda (2,7 × 10¹⁷) |
|---|---|---|---|
| 1,29 | 1,0 × 10¹⁷ GeV | 0 | 1,7 de 60 |
| **7/5 (M39, M40)** | 5,7 × 10¹⁵ | 1,7 de 45 (4 %) | 6,9 de 60 (12 %) |
| 3/2 (M46, M47) | 4,8 × 10¹⁴ | 3,2 (7 %) | 11,7 (20 %) |
| 5/3 | 1,0 × 10¹³ | 5,6 (13 %) | 19,6 (33 %) |

Con 7/5 *casi* se juntan sin ninguna supercompañera, pero unas 45 veces por debajo de la escala de la cuerda. Los campos de más de la propia cuerda lo empeoran si son ligeros. Los culpables son las partículas sin color y sin fuerza débil pero con hipercarga, sobre todo las de carga 1/3: frenan solo una de las tres fuerzas.

**Veredicto. ¿Tiene que ser supersimétrica la cuerda de trabajo?**

| Razón que se suele dar | ¿Obliga? |
|---|---|
| Mano, tres familias, un top | no, hay ejemplo |
| Que no haya taquión | no, hay ejemplo; pero solo 1 de cada 50 se libra |
| Que las fuerzas se junten | no en principio: piden k_Y ≈ 1,3. *Ninguna de estas cuatro lo tiene* |
| Todo a la vez | **no lo he conseguido aquí** |

**Primer fallo:** el taquión en las que tienen las cargas bien; las cargas sueltas en las que no tienen taquión.

| | |
|---|---|
| **Impuesto** | las cuatro cuerdas, el giro (1/6, 1/6, 1/3), dividir por la paridad R, que Q y u sean fermiones |
| **Observado y usado** | tres familias, valores medidos de las tres fuerzas |
| **Deducido** | cuántos taquiones, las listas, qué k_Y permiten, qué partículas sobran |
| **Elegido entre lo hallado** | la división 719 de M40 (por fuerzas y cargas) y la 586 de M47 (por taquión y top) |

*Confianza: paso 1, a mano y por código. Paso 2, la cuenta media a mano; tratarla como probabilidad es un argumento, no una prueba. Pasos 3 a 5, por código, un programa. Paso 6, a un lazo, relación de árbol en la cuerda.*

---

## 2. La regla del taquión (R17299, R17300)

*Condición exacta. Symbolic.* La división es s = (−1)^F × exp(2πi d·P), con 2d un vector de la red izquierda.

1. En los sectores de s la clase derecha V pasa a O. Su estado más bajo tiene energía Σθ/2 − 1/2, con θ los ángulos del giro entre 0 y 1/2.
2. Giro (1/3, 1/3, 0) de build-nosusytop: 1/3 − 1/2 = **−1/6**. Giro (1/6, 1/6, 1/3): 1/3 − 1/2 = **−1/6**. Su cuadrado da +1/6 y su cubo 0. Sin girar, −1/2.
3. Luego un taquión pide P² = 2 + 2 × (−1/6) = **5/3** en la red desplazada V + d, con la fase que toque. Sin girar pide P² = 1 en d.
4. *Una división es segura si V + d queda a distancia² mayor que 5/3 de todos los puntos de la red,* o si los que hay a 5/3 tienen todos otra fase.

*Cuántos hay de media. Heuristic.* Un punto de la red ocupa volumen √3 en 22 dimensiones. La densidad de vectores en la norma n es π¹¹ n¹⁰ ÷ (10! √3) = 7,7 para n = 5/3. Las normas van de 1/3 en 1/3 y hay tres clases: 7,7 vectores en cada red desplazada.

- *Giro de orden 6:* una puerta y la mitad de las fases: 3,9.
- *Z₃ × Z₃:* tres puertas y un tercio de las fases: 7,7.

*Comparación. Numerical.*

| | M39 | M40 | M46 | M47 |
|---|---:|---:|---:|---:|
| Media de taquiones (por elementos) | 4,11 | 4,14 | 4,22 | 4,28 |
| Sin taquión | 2,7 % | 1,6 % | 2,5 % | 2,8 % |
| e elevado a menos la media | 1,6 % | 1,6 % | 1,5 % | 1,4 % |

*Las 18 de una copia,* vistas con la regla:
- Cuatro tienen la red hueca de verdad: ningún vector a 5/3 en las tres puertas (d de tipo SO(16) en los dos E8).
- Las otras catorce sí los tienen, de 3 a 18 por puerta, y *ninguno con la fase mala*.

Con azar puro se esperaban 0,3 entre 660. La madre es especial; no he deducido por qué. En las 115 con dos copias se esperaban 0,05. Esa clase no estaba prohibida: era improbable.

## 3. La construcción (R17301)

Sector (a, b), con a la potencia del giro y b la de s. A la izquierda, p en L* + aV + bd. A la derecha, k en E6* + ax, r en la clase de vector o espinor + as + b(1,0,0,0). Dos condiciones de fase, y un signo libre entre el giro y s que aquí sí existe, porque el giro es de orden par.

*Clase, escrita antes de calcular:* todas las d de orden dos, en los dos signos, que conservan color y débil, dejan impares las tres Q y las tres u, y tienen d² entero. Son 32768 elementos por cuerda. Quito las reflexiones del grupo que queda.

*Controles. Numerical.*
- Suma cúbica de las 22 cargas en los 94 espectros guardados (sin taquión o con tres familias): error menor de 5 × 10⁻⁸, salvo una U(1) anómala con proporción exacta 1/12. Hacen falta los fermiones de los sectores de s.
- Taquiones y escalares de cada sector, iguales a los conjugados del sector opuesto en 48 divisiones o más. Este control *descubrió un fallo* en mi búsqueda de vectores cortos en N(A4⁶), corregido antes de estas tablas.
- *No comprobado:* la función de partición completa.

## 4. Las cuatro cuerdas con la hipercarga guardada (R17302, R17303)

*Numerical, lista completa en la clase.* De los informes, sin repetir: M39 tiene 62 estados de carga suelta sin carga oculta; en M40, M46 y M47 las fracciones se confinan (`low-ky`, `one-heavy-lowky`).

Las divisiones con tres familias y como mucho tres taquiones:

| Cuerda, división | Taquiones | Sus cargas | Fracciones | Up a primer orden |
|---|---:|---|---|---|
| **M40, 719** | **1** | neutro | todas confinadas: SU(3)², SU(5) | dos iguales |
| **M46, 782** | **1** | neutro | todas confinadas: SU(3)², SU(4) | ninguno |
| M46, 842 | 1 | neutro | sueltas | ninguno |
| M46, 1185 | 2 | neutros | todas confinadas | ninguno |
| M39, 298 | 2 | neutros | sueltas | dos iguales |
| M39, 286 | 2 | carga 0,23 y 0,43 | sueltas | dos iguales |
| M46, 455 | 3 | neutros | todas confinadas | ninguno |
| M47, 779 | 3 | neutros | todas confinadas | ninguno |
| M40, 287 | 3 | carga 1/3, con carga oculta | todas confinadas | dos iguales |
| M46, 130; M47, 148; M39, 330; M40, 468 | 3 | neutros en las dos primeras | sueltas | ver el archivo |

*Qué queda sin masa en M40, 719,* además de tres familias:

| | Fermiones, parejas | Escalares complejos |
|---|---|---|
| d | 3 | 4 |
| L o Higgs | 5 | 8, con cargas de Higgs |
| Q, u | ninguna | 2 y 2 |
| e | ninguna | 2 |
| Con fracciones (confinadas) | 3 dobletes, 3 tripletes neutros, 76 sin color ni débil | 6 tripletes, 90 sin color ni débil |
| Neutros | 55 fermiones | 32 |

La división 278 de M39 da *seis* familias limpias, ningún taquión y ninguna otra partícula quiral con carga. No la descarto: es una observación. Tiene cargas sueltas.

## 5. Sin taquión y con otra hipercarga (R17304, R17305)

La hipercarga es la combinación de cargas que hace que las partículas tengan las cargas medidas. Al dividir quedan más U(1) y se puede volver a elegir. He buscado *todas* las hipercargas con tres familias netas y k_Y ≤ 5/3 en las 63 divisiones sin taquión.

- **9 de las 63** tienen alguna: seis de M39, una de M40, dos de M47. *Numerical.* En dos (M39, 291 y M47, 187) la lista quedó cortada por tamaño.
- *Valores de k_Y:* 5/3 en todas; en dos de M39 (331 y 340) también 1,549 a 1,556. **Ninguna hallada por debajo de 1,549**; la búsqueda ahí es completa salvo en M47, 187, donde se cortó. Una familia con parámetros libres puede tener k_Y mayor que su mínimo.
- *Todas* las hipercargas halladas en las 9 dejan fracciones que ningún grupo oculto confina. Van en parejas, luego pueden ser pesadas, pero la más ligera sería estable.

**M47, división 586.** k_Y = 5/3, tres familias netas, cero taquiones, sin gluino ni gravitino.
- *Up:* dos Higgs, y los dos tocan la misma Q. La matriz de masas tiene una sola fila. **Un up pesado, sea cual sea la mezcla de esos dos Higgs.** No es la cuenta 3 − 1 − 1: es que solo una Q llega.
- *Down:* ninguno a primer orden. *Lepton:* hasta dos.
- Fracciones 1/4 y 1/2 sueltas.

Esto *corrige el alcance* de R17292: con k_Y = 5/3 sí hay tres familias sin supercompañeras y sin taquión, en otra clase de cuerdas y con cargas sueltas.

## 6. ¿Siguen la regla de un solo top? (R17306)

*Numerical, reglas de selección a primer orden.*

| | Up | Down | Lepton |
|---|---|---|---|
| M39 (sus 11) | dos iguales | ver archivo | ver archivo |
| M40 (sus 7) | dos iguales | ninguno en 719 | uno por Higgs en 719 |
| M46 (sus 9) | ninguno | uno por Higgs en 782 | ninguno en 782 |
| M47 (sus 4) | ninguno | ninguno en 148 | uno por Higgs en 148 |
| M47, 586 (otra hipercarga) | **uno** | ninguno | hasta dos |

Las cuatro *no* siguen 3 − 1 − 1. En M39 y M40 dos familias son copias del mismo sector y pesan igual. En M46 y M47 hace falta encender un campo neutro más; entonces aparecen hasta dos. El «un solo up» guardado de M46 y M47 usaba otra paridad y otros campos encendidos, y no se traslada a estas divisiones sin más.

## 7. Las fuerzas (R17317, R17318)

*Un lazo, sin umbrales, nada ajustado.* 1/α a la energía M: hipercarga 98,4 − 6,83 X, débil 29,6 + 3,17 X, color 8,5 + 7 X, con X = ln(M ÷ 91,2 GeV) ÷ 2π. Escala de la cuerda a nivel árbol: 5,27 × 10¹⁷ × g GeV.

**M40, 719, con lo que la cuerda trae.** Todos los campos de más a la vez, a una misma masa:

| Masa de todos los de más | 1/α_Y pedido menos obtenido | 1/α₃ − 1/α₂ |
|---|---:|---:|
| 10³ GeV | una fuerza se dispara a 2,5 × 10¹² GeV | – |
| 10¹³ | +24,5 | +2,1 |
| 10¹⁶ | +12,6 | +1,1 |
| 10¹⁷ | +8,6 | +0,8 |
| en la cuerda | +6,9 | +0,6 |

*Cuanto más ligeros, peor.* Lo que empeora, por orden: los fermiones de carga 1/3 sin color, sus escalares, los de carga 2/3 y los e. Lo que ayuda: los dobletes de hipercarga 1/6 y los tripletes de hipercarga 0. Son justo las fracciones que confinan los SU(3) ocultos.

*Idea por comprobar, no un resultado:* si solo esos tres dobletes y tres tripletes (fermiones) pesaran unos 10¹⁰ GeV y el resto quedara en la cuerda, los dos desajustes bajarían a menos de 1. He mirado la cuenta después de ver el fallo, y *nada en la cuerda dice que sean ellos los ligeros*.

## 8. El taquión neutro: ¿enfermedad o Higgs? (R17319)

*Precisión sobre el encargo.* Los dos taquiones neutros eran de las cuerdas 6, 7 y 8 de build-onetop, no de la 17. En la 17 (la que el encargo llama M64) las divisiones con tres familias limpias tienen 7, 10 y 14 taquiones, y otra con cargas sueltas, 6. El caso más claro es ahora el de M40, 719: uno solo, neutro.

*Lo que se sabe.* Un escalar con masa² negativa dice que el punto elegido es la cima de una colina. En el Modelo Estándar el Higgs es eso mismo, y el valle está cerca porque un término de cuarto grado lo frena. Que este sea neutro es buena noticia: si rueda, no rompe color, ni carga, ni la fuerza débil. *Lo que no se sabe* es si hay valle. Su masa² es −(2/3)/α′, del tamaño de la propia cuerda. Al rodar una distancia de orden uno dejan de valer los pocos términos que tengo, y todos los demás campos cuentan igual. Tampoco el término cúbico responde: si existe, el potencial baja sin freno en un sentido hasta que actúe algo de orden superior. *Conclusión:* no es una prueba de enfermedad ni un Higgs demostrado. Es una cuestión abierta que este método no decide.

## 9. Qué se vería (R17320)

*Heuristic.* En lugar de supercompañeras:
1. Ningún gluino, wino ni gravitino a ninguna energía por debajo de la cuerda.
2. Fermiones pesados de tipo d y de tipo leptón, siempre con su espejo y *sin escalar gemelo*.
3. Más dobletes de Higgs y escalares de color sin fermión gemelo.
4. Una fuerza oculta tipo SU(3) que encierra cargas 1/3. Sus «protones» tendrían carga entera.

*La señal que sustituye a las supercompañeras es la 2 junto con la 1.* Las masas naturales son las de la cuerda: no predigo nada para un acelerador.

## 10. Límites

- Un autor, un programa. Solo el punto racional y nivel árbol. Sin supersimetría, un lazo moverá el vacío y dará masa grande a los escalares, incluido el Higgs. *La energía de vacío no está calculada.*
- La clase exige que las tres Q y las tres u de la cuerda madre queden como fermiones. No he mirado d que cambien una por otra de los sectores de s.
- d está solo a la izquierda. Una d con parte derecha cambiaría la puerta de −1/6. No explorado.
- Las hipercargas nuevas solo se han buscado en las divisiones sin taquión.
- Los números de Q, u y Higgs son reglas de selección, no tamaños.
- No he buscado D = 0 en ninguna de estas divisiones. Los campos encendidos están supuestos.
- Tratar los vectores de la red como sucesos al azar es una estimación. Acierta la media; en la probabilidad de cero acierta en un factor 2.
- Sin búsqueda bibliográfica.

**Ejecutado:** `right`, `control`, `lists`, `census`, `charges`, `looks`, `whole`, `rule`, `old`, `forces`; `ruff`. Ni pytest ni Lean. Añadida a `nosusy_e6_scan.solve` una opción `kmax`, que no cambia nada si no se usa.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17299 | In the strings divided by (-1)^F and a left half vector d, a tachyon needs a vector of norm 5/3 in V + d with the matching phase (right energy -1/6), or norm 1 in d | symbolic |
| R17300 | The mean number of such vectors gives about 3.9 tachyons for the turn (1/6,1/6,1/3) and 7.7 for Z3 x Z3; counted 4.1 to 4.3 for M39, M40, M46, M47, with 1.6 to 2.8 per cent of the elements free | heuristic mean, numerical count |
| R17301 | Exact massless spectra and tachyons of M39, M40, M46, M47 divided by every order-two element with Q and u odd, with the free sign between turn and s; cubic sums vanish up to one anomalous U(1) | numerical; partition function not checked |
| R17302 | With the stored hypercharge 31 divisions have three clean net families and every one has a tachyon; 63 have no tachyon and none of them has three families | numerical, complete in the class |
| R17303 | M40 division 719 and M46 division 782 have three families, every fractional charge confined and one tachyon, neutral under our forces | numerical |
| R17304 | Nine of the 63 tachyon-free divisions have three net families with another hypercharge; the least found k_Y is 1.549, the others 5/3; all found hypercharges leave unconfined fractions | numerical; two hypercharge lists cut, one of them (M47, 187) also below 1.549 |
| R17305 | M47 division 586: no superpartners, no tachyon, three net families, k_Y = 5/3 and only one Q in the first-order up masses; charges 1/4 and 1/2 are left loose | numerical |
| R17306 | None of the 31 follows 3-1-1: M39 and M40 give two equal ups, M46 and M47 none at first order | numerical |
| R17317 | With the known particles and k_Y = 7/5 hypercharge and weak force meet at 5.7e15 GeV with the colour force 4 per cent away; at the string scale 1/alpha_Y misses by 6.9 of 60 | symbolic, one loop, no thresholds |
| R17318 | In M40 division 719 the extra fields make the match worse the lighter they are, because of the colourless weak-singlet fields with hypercharge | numerical, one loop |
| R17319 | Whether a neutral tachyon of string size ends in a nearby stable vacuum is not decided by its mass and cubic terms | open |
| R17320 | Verdict: none of the four, divided by R-parity, has no tachyon, confined fractions and meeting forces at once; the working string stays supersymmetric for that reason only | verdict |

R17321 a R17326 quedan libres. **Mapa:** «M40 sin supercompañeras (719)», *en reserva*: tres familias, cargas confinadas, un taquión neutro. «M46 sin supercompañeras (782)», *en reserva*. «M47 sin supercompañeras (586)», *candidato* dentro de las cuerdas sin supersimetría: sin taquión y un up, falla en cargas sueltas y k_Y = 5/3. «M39 sin supercompañeras», *apartado*. «Regla del taquión», *vivo* como herramienta: dice el coste antes de calcular.

## 12. Siguiente paso

Uno: **en M47, división 586, encender campos neutros con D = 0 y ver si las cargas 1/4 y 1/2 pesan todas y si sobrevive el up único.** Si pesan, es la primera cuerda del repositorio con tres familias, un top, sin supercompañeras y sin taquión, a falta de las fuerzas. Si no, la vía sin supercompañeras queda en reserva y la cuerda de trabajo sigue como está.
