Decisión 4D que cambia: **la línea sin supersimetría se queda en reserva: ninguna de las ocho cuerdas SU(5) sirve de cuerda de trabajo.** El esfuerzo sigue en las cuerdas con supersimetría (M26, M28).

# NOSUSY-FLIPPED: las ocho cuerdas SU(5) no llegan al Modelo Estándar por la vía volteada

> **Nota (integración 51, 29 de diciembre de 2026).** Registrado como R10100 a R10110. **La sección 12 y la primera línea no están al día:** la línea no sigue por M26 ni M28, sino por M14. La caída de (105, 121, 183), −80,2 (R9844), se calculó antes de corregir el redondeo; su control de la cola es de 0,006 como mucho, igual que en M27, así que se mantiene. Repetidas las cuatro pruebas: pasan.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10100 a R10110 (propuestos). Un solo autor.

## 1. Resultado

1. **Las ocho son cinco cuerdas distintas** y tres imágenes especulares. Las llamo A, B, C, D y E (códigos en la sección 2).
2. **Hay hipercarga volteada con tres familias completas**, neutrino derecho incluido, en A, C y D. En C puede tener la normalización buena, k_Y = 5/3.
3. **Pero la rotura volteada no ocurre en ninguna.** Hace falta encender un 10 y un 10bar con cargas opuestas. Solo C tiene los dos. Allí ambos suben a un lazo (+69,5 y +34,6) y además se frenan entre sí a nivel árbol.
4. **Aunque ocurriera, faltarían masas.** En A y C, dos de los tres quarks up no pueden recibir masa a ningún orden, por la paridad exacta de h. En D falta uno.
5. **La razón general que se sospechaba de M27 no es general.** Una dirección exactamente plana no siempre acaba en taquión: en la propia M27 hay una que sube y, en una de sus orientaciones, no encuentra ninguno hasta donde llega el cálculo.

| | |
|---|---|
| **Impuesto (elegido)** | Cuatro dimensiones, el giro derecho (1/6, 1/6, 1/3), el signo h, y las ocho cuerdas de una lista. Se pide tres familias volteadas. En C y D la hipercarga usa además grupos ocultos, que se suponen rotos |
| **Deducido** | Las hipercargas posibles y su k_Y; qué escalares 10 y 10bar hay; las masas a un lazo; la dirección plana que más baja (con cota demostrada por el programa); las familias sin masa; cuándo un par exacto acaba en taquión |
| **Contraejemplo que lo tumbaría** | Una dirección plana, neutra bajo el Modelo Estándar, con un 10 encendido. Buscada en A, C y D: no existe a orden cuártico |

**Palabras.** *SU(5) volteado*: SU(5) × U(1)_X, con cada familia en 10(1) + 5bar(−3) + 1(5); entre paréntesis, la carga X. El neutrino derecho está en el 10, y por eso un 10 encendido rompe hasta el Modelo Estándar sin necesitar un 24. *k_Y*: normalización de la hipercarga; 5/3 da sin²θ = 3/8 en la escala de cuerda. *Nivel árbol*: sin partículas virtuales. *Un lazo*: la primera corrección cuántica. *Dirección plana*: no cuesta energía a nivel árbol; aquí, hasta orden cuártico. *Pendiente*: lo que sube o baja la energía a un lazo, por unidad de campo encendido. *Taquión*: escalar de masa² negativa a nivel árbol. Las m² van en unidades de g²M_s²/(96π²).

## 2. Las cinco cuerdas

| | código | X volteada | k_Y | 10 y 10bar escalares | familias por mitades: 10 / 5bar |
|---|---|---|---|---|---|
| A | (5, 157, 9) torsión 1 | sí | 17/3 | 10(1) dos veces, 10bar(4) | 3+0 / 1+2 |
| B | (8, 162, 29) torsión 1 | no | — | 10 dos veces, 10bar | 3+0 / 3+0 |
| C | (75, 157, 23) torsión 0 | sí, dos tipos | 11/3 o más; **5/3** con SU(4) oculto | (10, 4) dos veces, 10bar | 3+0 / 1+2 |
| D | (75, 180, 76) torsión 1 | solo con grupos ocultos | 11/3 | (10, 4) dos veces, 10bar | 4−1 / 4−1 |
| E | (162, 243, 66) torsión 0 | no en el centro del grupo | — | solo 10bar, cuatro | 1+2 / 7−4 (imagen especular) |

Las imágenes: (157, 281, 9) de A, (75, 157, 70) de C y (75, 274, 76) de D. Mismo grupo, mismos productos entre cargas, y quiralidad opuesta.

- **Relación de acoplos en la escala de cuerda:** sin²θ = 1/(1 + k_Y) = 3/8 en C con SU(4) oculto, 3/14 en D y 3/20 en A.
- **En C con k_Y = 5/3** la carga X mezcla un generador del SU(4) oculto. El vector 10 encendido lleva índice de ese SU(4) y lo rompe a la vez.
- **Lo que no hay.** Sin hipercarga en B: no existe ningún U(1) sin anomalía que dé X = 1 a tres familias y también carga ±1 al 10 escalar. En la búsqueda sin esa condición, el centro del grupo está agotado; con SU(4) × SU(3) ocultos se cortó a 150 000 pasos sin hallar nada.

## 3. Por qué no se rompe

**Los pares no eran pares.** m27-higgs contó «de tres a nueve pares 10 + 10bar». Ese recuento sumaba partículas y antipartículas. Al fijar la orientación de cada campo quedan los números de la tabla. El 10 y el 10bar viven en planos distintos o en potencias distintas del giro: nunca comparten estado derecho.

**La cuenta de cargas.** Un 10 encendido en la dirección del neutrino derecho empuja la energía de gauge de SU(5). Solo un 10bar(−1) la compensa.

- A y D: los 10(1) no tienen 10bar(−1). No hay dirección plana.
- C: existe el 10bar(−1), pero el índice de SU(4) obliga a encender un tercer campo. Los tres están en los tres planos del giro, y entonces cada dos se frenan a nivel árbol (F = 1).
- Sin ese freno, la pendiente sería +47,7: también sube.

**Dobletes y tripletes.** En C el mecanismo volteado sí está. El 10 neutro da masa de árbol a los tripletes de un 5(−2) y no a sus dobletes. El 10bar no hace lo mismo con los 5bar(2). Es estructura que no se usa, porque el 10 no se enciende.

## 4. Qué cae primero

m² a un lazo en el origen de los campos que importan:

| | 10 | 10bar | lo más negativo | dobletes de Higgs |
|---|---:|---:|---:|---:|
| A | **−16,2** | −44,0 (carga 4: rompería carga) | −111,9 (singlete) | +9,3 a +43,9 |
| B | −29,1 | −15,3 | −52,7 (triplete de SU(3) oculto) | sin hipercarga |
| C | +69,5 | +34,6 | −59,5 (singlete) | +9,1 y +48,4 |
| D | +101,1 | +88,4 | −114,5 (vector de SO(14) oculto) | −9,4 a +94,8 |
| E | no hay | −30,9 en el sector sin torcer | −206,2 (singlete) | sin hipercarga |

La dirección plana que más baja, con cota demostrada:

| | pendiente mínima | qué enciende | si se conservan color y carga |
|---|---:|---|---|
| A | −25,4 | singletes con X = ±5: **rompe la carga eléctrica** | −14,2 |
| B | −35,0 | **10 + 10bar** con dos 4 de SU(4) oculto | sin fotón posible |
| C | −9,1 | 10bar y tres 5bar: **rompe el color** | +23,3 (sube) |
| D | −58,4 | tres singletes; conserva color y carga, deja SU(5) entero | −58,4 |
| E | −66,0 | singletes | sin hipercarga |

- **En B lo primero sí es 10 + 10bar.** Deja SU(3) × SU(2), pero no hay hipercarga que acompañe.
- **En A un 10(1) solo también querría encenderse.** No sería plano: el freno cuártico de árbol lo pararía pronto. Pero A baja antes por direcciones planas que rompen la carga, y le faltan dos masas de up.
- No he seguido estas direcciones lejos del origen. En A, C, D y E no son un par exacto, y un término de orden superior podría frenarlas.

## 5. Las masas que la paridad prohíbe

Sin escalares impares sin masa, h es una paridad exacta: un término de masa une dos fermiones de la misma mitad. En SU(5) volteado el quark up está en el 10 y el antiquark up en el 5bar. Hacen falta tantos 10 como 5bar en cada mitad.

- A y C: tres 10 en una mitad, y los 5bar repartidos 1 + 2. **Dos up sin masa, con cualquier Higgs y a cualquier orden.**
- B y D cumplen el recuento. Pero con la hipercarga de D quedan sin pareja un up, un down y restos de una familia especular.
- E no lo cumple.

Es la misma prueba que descartó (105, 121, 183). Vale la pena pasarla lo primero.

**Acoplos con el momento completo, izquierdo y derecho** (control: los mismos sin el filtro derecho):

| acoplo | A | C |
|---|---|---|
| 10·10·5(−2), masa de los down | prohibido por el momento derecho | prohibido por el momento derecho |
| 10·5bar·5bar(2), masa de los up | permitido, solo en una mitad | permitido, solo en una mitad |
| 5bar·1·5(−2), leptones cargados | permitido | permitido |

## 6. ¿Toda caída plana acaba en taquión?

**No.** Lo que hay:

1. Un par exactamente plano pide dos campos de cargas izquierdas opuestas y el mismo estado derecho. En esta clase solo puede salir de la potencia 3 del giro, la que es su propia inversa. *Argumento, comprobado en las seis cuerdas.*
2. De las cinco, **solo B** tiene pares así: 15 componentes de un (5, 3) + (5bar, 3bar). A, C, D y E, ninguno. La historia del Higgs de M27 no se puede repetir en ellas.
3. El par de B repite a M27: baja sin mínimo hasta el taquión, en x = 0,436 a 0,549, los mismos puntos.
4. **M27 tiene otra clase de pares, 18 componentes de singletes, que sube** (+101,7). Con la fase derecha de 30° no aparece taquión hasta x = 1,2, que es donde acaba el cálculo. Con 0° aparece en 0,896, tras haber subido.

La diferencia está en los estados impares más ligeros (masa² 2/3 M_s²). En los pares que caen, algunos tienen carga entera, 1, bajo el campo encendido. En el que sube, solo 0 y 1/2. **Lectura física, no probada:** esos estados cargados bajan de masa al encender el campo; tiran de la energía hacia abajo y son los mismos que acaban en taquión.

**Qué ingrediente frenaría la caída.** Un par de Higgs de potencia 3 bajo el que los estados impares ligeros tengan solo carga 0 o 1/2. Ese par no tendría taquión cercano, pero con estos dos ejemplos tampoco caería. El freno de verdad tendría que venir de un par sin pareja exacta, donde la energía de gauge crece a nivel árbol, como el 10(1) de A. No propongo buscarlo ahora.

## 7. Cuentas

- **Elegido:** ocho cuerdas de una lista; en C, una X entre 289 soluciones, por tener k_Y = 5/3. Ningún número continuo.
- **Reproducido:** ninguna masa medida. k_Y = 5/3 en C no cuenta: se eligió.
- **Reservados** (commit 55ca7f55):

| | resultado |
|---|---|
| F1, alguna tiene tres familias volteadas | se cumple: A, C y D |
| F2, 10 + 10bar comparten estado derecho | **falla**: nunca lo comparten |
| F3, sin separación de dobletes y tripletes a nivel árbol | **falla en C**: no hay cúbico, pero el freno cuártico sí los separa |
| F4, el 10 + 10bar no es lo primero que cae | se cumple en A, C, D y E; **falla en B** |
| F5, todo par exacto acaba en taquión | **falla**: los singletes de M27 |

## 8. Correcciones

- **m27-higgs, sección 6 y R10009:** «de tres a nueve pares 10 + 10bar» contaba también antipartículas. Lo correcto son los números de la sección 2. Lo mismo vale para «entre 10 y 27 pares 5 + 5bar».
- **Un defecto numérico en `nosusy_sixth_torus.py`, corregido.** Las fases se redondeaban a siete cifras. El error crece como e^(2π Im τ) y en C daba −252 en lugar de −59,5 para un singlete, y 109,8 en lugar de 13,4 para otro campo. Lo delató el ajuste de la cola (1605 en vez de 0,005). En M27 ese control era menor que 0,006 en todos los campos, así que sus masas no cambian.

## 9. Límites

- Un lazo, en el origen salvo en los pares exactos. F comprobado hasta orden cuártico. Dilatón suelto y energía del vacío sin cancelar.
- Búsqueda de X: completa en el centro del grupo. Con grupos ocultos, completa para el par 10(1) + 10bar(−1) en B, C y D, y en A salvo una combinación (SU(6) × SU(3) × SU(2) ocultos a la vez, cortada a 400 000 pasos). En D, sin el par, la lista de X está cortada: otra X podría cambiar su k_Y y su recuento de masas.
- La X de C y D necesita que otros campos rompan los grupos ocultos. No está calculado.
- Control independiente de las masas: la curvatura de la energía exacta da −8,027 frente a −8,022 en B, y 101,70 frente a 101,73 en los singletes de M27. Son otro cálculo, pero del mismo autor. En las cuatro cuerdas sin pares exactos esa prueba no existe; ahí solo se comprobaron una rejilla más fina y otro toro derecho.
- No cierro la clase: las 165 ternas sin representante siguen sin mirar.

## 10. Registro propuesto

| ID | estado | título |
|---|---|---|
| R10100 | numerical | *The eight SU(5) strings of the corrected list are five strings and three mirror images* |
| R10101 | numerical | *Three complete flipped SU(5) x U(1) families in three of the five; k_Y = 17/3, 11/3 and, with a hidden SU(4) generator, 5/3* |
| R10102 | numerical | *Oriented scalars: no 10 + 10bar pair with the same right state; only string C has 10(1) and 10bar(-1)* |
| R10103 | numerical | *No D- and F-flat direction neutral under the Standard Model contains a flipped 10 in strings A, C, D* |
| R10104 | symbolic | *With exact h parity all quarks of SU(5), flipped or not, can be massive only if 10 and 5bar have equal net numbers in each half; fails in A, C, E* |
| R10105 | numerical | *One-loop masses at the origin and exact least slopes of the five strings (mixed-integer bound)* |
| R10106 | numerical | *In string C a neutral 10 gives tree mass to the triplets of a 5(-2) and not to its doublets* |
| R10107 | heuristic | *Exactly flat pairs with one right state exist only in power 3 of the turn (1/6,1/6,1/3)* |
| R10108 | numerical | *The exact pair (5,3)+(5bar,3bar) of string B falls without a minimum to a tree tachyon at x = 0.436 to 0.549; curvature -8.027 against -8.022* |
| R10109 | numerical | *An exact pair of singlets of M27 rises at one loop, with no tachyon up to x = 1.2 at right angle 30 degrees: flatness alone does not imply a tachyon* |
| R10110 | heuristic | *Exact pairs fall and end in a tachyon when the lightest odd states have whole charge under them (three kinds of pairs checked)* |

R10111 a R10119: libres. Dependen de R9845; R10108 a R10110, también de R10001 y R10002. **R10009 necesita la corrección de la sección 8.**

## 11. Mapa

- A, C, D (con sus imágenes): **apartadas**. Familias volteadas, pero el 10 + 10bar no se enciende y quedan quarks up sin masa.
- B: **apartada**. Cae por 10 + 10bar, sin hipercarga posible.
- E: **apartada**. Sin hipercarga en el centro del grupo y sin 10.
- M27: **apartada**, sin cambios.
- Línea sin supersimetría, giro (1/6, 1/6, 1/3): **en reserva**.

## 12. Siguiente paso

Seguir con M26 o M28. Si se vuelve a esta clase, el orden barato es: recuento por mitades (segundos), hipercarga y 10bar(−1) orientado (minutos), y solo después masas.

## 13. Órdenes

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=../../../src:.`; los json de entrada son los de nosusy-sixth:

```
python nosusy_flipped.py even.json c_even.json yukawa                    # 15 min; escribe flipped_x.json
python nosusy_sixth_masses.py even.json mC.json 75 157 23 0              # 10 min por cuerda
python nosusy_flipped_vacuum.py even.json c_even.json mC.json flipped_x.json
python nosusy_flipped_flat.py even.json tachyon                          # 1 min;  energy: 10 min
python nosusy_flipped_checks.py even.json DIR_DE_MASAS                   # 10 min
python -m pytest -o addopts= nosusy_flipped_test.py                      # 4 pruebas, 20 s
```

Datos: `data/nosusy_flipped.json`. Las 4 pruebas pasan, y ruff también. No se han lanzado la batería completa ni Lean.

---

# Anexo: declaración previa (commit 55ca7f55)


`opus-5.5-high` (Opus 5.6). IDs R10100 a R10119. Ya visto, por tanto no reservado: todo m27-higgs.md y nosusy-sixth.md; en los ocho SU(5), el número de fermiones y escalares 1, 5, 5bar, 10, 10bar (sin cargas U(1), sin sectores y sin masas), y que ninguno tiene escalares impares ni taquión.

### Observables reservados
1. ¿Cuántas cuerdas distintas hay entre las ocho? ¿En cuántas existe un U(1) X con tres familias volteadas completas netas, 10(1) + 5bar(-3) + 1(5), y nada más neto? k_Y de la hipercarga volteada.
2. ¿Hay escalares 10(1) y 10bar(-1) que conserven esa hipercarga? ¿Y 5(-2), 5bar(2)?
3. ¿Tienen el 10 y el 10bar el mismo estado derecho? ¿Es la corriente derecha normal, [A, A*] = 0?
4. Con el momento completo: acoplos 10.10.5, 10.5bar.5bar(volteado: 10.5bar.5bar_H) y 5bar.1.5, y el escalar 10.10.5 que separa dobletes y tripletes.
5. m² a un lazo en el origen: ¿qué baja primero, el par 10 + 10bar neutro, un doblete, u otra cosa con color o carga?
6. A lo largo del par 10 + 10bar: ¿mínimo o taquión de árbol, y a qué tamaño?

### Hipótesis que se pueden tumbar
- F1. Alguna de las ocho tiene las tres familias volteadas completas. Falsador: ninguna.
- F2. Cada par 10 + 10bar es (w; K), (-w; K) con la misma K, y por tanto exactamente plano. Falsador: un par con K distintas o con [A, A*] no nulo.
- F3. Los cúbicos escalares 10.10.5 son cero en este punto derecho (R9842). Entonces la separación de dobletes y tripletes no sale a nivel árbol cúbico. Falsador: uno no nulo.
- F4. El 10 + 10bar no es lo primero que cae. Falsador: que lo sea.
- F5. Toda dirección (w; K), (-w; K) de esta clase llega a un taquión de árbol a distancia finita, sea cual sea su masa a un lazo. Falsador: una que no llegue.

### Pruebas del método
Curvatura de la energía exacta en el origen frente a la masa de la función de dos puntos; dos bases para las masas; recuento de estados entero.
