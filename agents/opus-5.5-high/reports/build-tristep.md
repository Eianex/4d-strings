> **Nota del 1 de enero de 2027, de build-onelaw.** El siguiente paso propuesto aquí, buscar una regla de resto 4 que deje neutras a las tres familias, queda retirado: un paso con un tercio de T₃R nunca deja neutra una familia completa. Ver [build-onelaw](build-onelaw.md), apartado 3.

> **Nota del 1 de enero de 2027, integración 119.** Este informe se escribió como `build-three`, un nombre que ya tenía otro del 31 de diciembre (R17067 a R17081). Los dos se conservan; este pasa a llamarse `build-tristep`.

# build-tristep: el tres de N30 viene de la cuerda, y une la carga eléctrica con el color

1. **Qué se ha construido.** La pareja "N30 con el paso de orden tres" y "la misma cuerda sin él". Las dos tienen los mismos 30 campos encendidos, sin taquión ni compañeras.
2. **Qué cambia.** La regla de tres de N30 *se puede leer como parte de la cuerda*, no solo como consecuencia de los campos elegidos. Sin el paso desaparecen los dobletes de quarks y leptones, el top, los tres quarks nuevos y los neutros que hacen ligeros a los neutrinos, y aparecen partículas libres con carga 1/3.
3. **Nuevo:** la cuerda sin el paso; la ley carga + color = número de sector; que el resto de (3u)² dice *qué* hace el tres. **Comprobación:** las familias y fuerzas de N30, que ya estaban en build-nine.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18410 a R18419, solo propuestas. Un autor, sin lector; nivel árbol. Código: `scripts/build_tristep.py`. Salidas: `data/build_tristep.txt`.

---

## Página para el propietario

**Paso 1. La pregunta.** En N30 encendemos 30 campos. Con ellos encendidos, cada partícula lleva un número, 0, 1 o 2, y en cada choque los números suman 0, 3, 6… Ese tres, ¿lo hemos puesto nosotros al elegir los campos, o lo trae la cuerda?

**Paso 2. Cómo se distingue.** Un paso de orden tres es un desplazamiento que, hecho tres veces, no cambia nada. Su longitud tiene que cumplir una condición: una cuenta que debe dar 0, 6, 12… La regla de N30 da 4. *Sola, no cumple.*

**Paso 3. Lo que faltaba.** Falta sumar 2. Hay una manera natural de conseguirlo: que el paso gire a la vez un tercio la fuerza de la derecha, la hermana de la fuerza débil.

    4 + 2 = 6  →  cumple

Los 30 campos no sienten esa fuerza, así que el vacío es el mismo. **N30 sí es el resto de un paso de orden tres.**

**Paso 4. Quitar el tres.** Si el paso existe, se puede deshacer. He construido la cuerda sin él y he encendido los mismos 30 campos:

| | con el tres (N30) | sin el tres |
|---|---|---|
| dobletes de quarks (u, d juntos) | 3 | **0** |
| dobletes de leptones | 3 | **0** |
| quark u derecho | 3 | **0** |
| quark d derecho, electrón derecho | 3 y 3 | 3 y 3 |
| top pesado a primer orden | sí | no hay top |
| quarks nuevos ligeros | 3 | 0 |
| neutros que hacen ligeros a los neutrinos | 9 | 0 |
| estados sin color con carga en tercios | **ninguno** | **136** |
| los 30 campos, D = F = 0 | sí | sí, los mismos |

Solo seis piezas de N30 existen sin el tres: los tres d y los tres electrones derechos.

**Paso 5. La ley que hay debajo.** En la naturaleza, las cargas en tercios solo aparecen en partículas con color. El electrón lleva 1, el protón lleva 1, y nunca se ha visto suelta una carga 1/3. Con color contado como 0, 1 o 2:

    carga eléctrica + color ÷ 3  =  número entero

En la cuerda sin el tres eso no se cumple. Sale:

    carga eléctrica + color ÷ 3  =  entero − k ÷ 3,   con k = 0, 1, 2 el cajón del paso

*El paso de orden tres deja solo k = 0.* **El tres de N30 es lo que ata las cargas en tercios al color.** Es un efecto que se puede mirar en un detector: una carga 1/3 suelta y estable.

**Paso 6. Hasta dónde llega.** No digo que esto explique por qué la naturaleza es así. Hemos elegido la cuerda, los campos y el giro de la derecha. Lo que sale solo, una vez elegido, es que el mismo tres que da las familias da también las cargas.

**Paso 7. No todos los treses hacen lo mismo.** La cuenta del paso 2 los separa en tres clases:

| resto | qué necesita el paso | qué hace el tres |
|---|---|---|
| 0 (11:0) | nada más | allí cambia el número de familias, 6 → 3; las cargas ya eran buenas |
| 4 (N30) | un tercio de la fuerza derecha | ata carga y color; crea los dobletes |
| 2 (N33) | dos giros | con la derecha sola no basta |

---

## 1. ¿Cumple N30 el criterio?

**La libertad permitida.** u es el vector de la regla (carga = 3 p·u módulo 3), nulo sobre las raíces de SU(4) × SU(2)² × SU(8).

- (i) u + red dual: la misma regla, el mismo resto.
- (ii) u + h, con h de orden tres en el grupo que los 30 campos dejan entero: el vacío no lo nota. Con r raíces ortogonales, h = r₁ ÷ 3 + r₂ ÷ 3…, y (3(u + h))² = (3u)² + 2 por cada raíz. u es ortogonal a ellas, no hay término cruzado. `symbolic`
- (iii) No permito tocar SU(3) de color, SU(2)_L ni SU(8): el paso cortaría fuerzas que queremos. Quedan B−L y T₃R. B−L suma 12, o sea nada. **T₃R suma 2.**

| punto | resto de u | con 2T₃R ÷ 3 | los dos que rompen, carga de T |
|---|---|---|---|
| **N30** | 4 | **0** | 0 y 1 |
| sus tres copias de 37 campos | 4 | 0 | 0 y 1 |
| N32 | 4 | 0 | 0 y 1 |
| N33 | 2 | 4 | — |

`numerical`

**Los otros conjuntos.** De los 89 de build-nine con fuerzas posibles, 26 dan 0, 33 dan 2 y 30 dan 4. Rehice la condición de los neutros con una cuenta más simple que la suya: pasan 37 donde a build-nine le pasaban 33. De los 37: 13 dan 0, 9 dan 2, 15 dan 4. `numerical`; la lista de 33 exacta no la he separado.

**Azar.** En todas las reglas de la cuerda, 1 de cada 3 da 0. Con la ayuda de T₃R, 2 de cada 3. *Que N30 cumpla no es una señal.* Lo que vale es lo que se construye con ello.

**Lo que no cumple:** con T, uno de los dos campos que rompen la fuerza derecha lleva carga 1. El tres es exacto en el vacío de los 30 campos y se rompe a la escala M_R.

## 2. Las dos cuerdas

T = u + 2T₃R ÷ 3. La cuerda 9:0 es X dividida por el paso contrario; X es 9:0 ÷ T. *La relación es simétrica: cada una es la otra con un paso de orden tres.* Llamo "con el tres" a 9:0 porque ahí la etiqueta de los sectores es la regla de N30.

| | 9:0, con | X, sin |
|---|---|---|
| taquión, gravitino | ninguno | ninguno |
| anomalías, con un axión | 0 | 0 |
| fuerzas de la cuerda | SU(4), SU(2)², SU(3), SU(8) | SU(6), SU(8), SU(3), SU(2)² |
| fermiones, escalares, vectores | 444, 764, 78 | 580, 752, 96 |
| netos Q, u, d, L, e | 3, 3, 3, 3, 3 | 0, 0, 3, 0, 3 |
| los 30 campos de N30 | 30 | **30** |
| raíces que juntan dos campos encendidos | 2 | las mismas 2 |
| fuerzas que dejan los 30 | SU(4), SU(2)², SU(8) | SU(4), SU(2)_L, U(1)_R, SU(8) |
| medias cargas encerradas en SU(8) | sí | no |

`numerical`

- **D = F = 0 también en X.** Los campos tienen carga 0 de T, son los mismos estados, con los mismos choques entre ellos; y las raíces nuevas no juntan dos de ellos. `symbolic`, a nivel árbol.
- **No hay menos campos elegidos.** Los 30 ya están en X, pero hay que encenderlos igual. *Eso era lo que esperaba el encargo y no sale.* El paso explica la regla, no la elección.
- **X no puede romper la fuerza derecha** con esta pareja: solo uno de los dos campos que rompen existe en X, y solo no da D = 0.

**Las piezas ligeras de N30 y su carga de T** (0 = existe sin el paso):

| pieza | cuántas | carga de u | carga de T |
|---|---|---|---|
| Q, L | 3 y 3 | 1 | 1 |
| u | 3 | 2 | 1 |
| d, e | 3 y 3 | 2 | **0** |
| d nuevos, de (6,1,1) | 3 | 1 | 1 |
| neutros de sobra | 9 | 2 | 2 |
| Higgs 170 y 196 | | 0 | 1 |

`numerical`. El Higgs: con la carga de u lleva 0, y los dos miembros del doblete derecho se reparten 1 y 2 con T. Por eso *el Higgs del top tampoco existe sin el paso*.

**Materia quiral sin el paso.** Con color: tripletes de carga −2/3, 0 y 1/3, y dobletes débiles de quarks con cargas que no son las nuestras. Sin color: cargas ±1/3, ±2/3 y 1. *No es nuestro mundo por las cargas, no solo por las familias.*

## 3. La ley carga–color

La carga eléctrica es un vector Q_em. Sobre T:

    Q_em · u = 0          (mod 1)
    Q_em · (2T₃R ÷ 3) = 1/3      (el bosón W de la derecha lleva carga 1)

Un estado del sector k tiene p = (red) + k T (con el signo del paso), así que su carga se mueve k ÷ 3. En la red, carga + color ÷ 3 es un entero para todo lo que no siente SU(8). Queda:

    Q_em + color ÷ 3 = − k ÷ 3   (mod 1)

`symbolic`. Comprobado en los 338 fermiones de X sin SU(8): 103 con k = 0, 100 con k = 1 y 135 con k = 2, sin excepción. `numerical`

**Consecuencia.** El paso que lleva de X a N30 *es* el elemento exp 2πi (Q_em + color ÷ 3). Dividir por él es exigir que carga y color vayan juntos. No hace falta saber de qué red se parte.

**Cuándo ocurre.** Siempre que el paso lleve un tercio de T₃R, es decir, para toda regla de resto 4. Con resto 0 la carga no se mueve: en 11:0 la cuerda sin el paso tiene las cargas bien (cierre en SU(8)) y seis familias (build-onesix). *El resto de (3u)² separa dos efectos del tres: contar familias o atar cargas.* `symbolic` el reparto, `numerical` los dos ejemplos.

**¿Depende de cómo complete el paso?** Sí. Con un tercio de una raíz de SU(8) en lugar de T₃R el resto también da 0. Esa otra X rompe SU(8), tiene un taquión y dos familias de dobletes al revés; las cargas no se mueven. La elegida es la única de las dos que respeta SU(8) y no tiene taquión. `numerical`

**El top.** En N30, Q, u y el Higgs del top llevan carga 1 de T cada uno: 1 + 1 + 1 = 3. Es un choque entre tres estados que solo existen por el paso. Pero el paso es un desplazamiento, y en un desplazamiento los estados nuevos son ondas planas: su choque vale una fase, de módulo 1. **El paso decide que el top tenga masa a primer orden; no decide cuánto.** El tamaño lo ponen el giro V y la red, igual que antes. `symbolic`

**Experimento.** Una partícula de carga 1/3 sin color no puede desintegrarse del todo en partículas conocidas: la más ligera es estable. Que no se haya visto ninguna es conocimiento general; no he abierto una referencia para el límite.

**¿Puede un solo paso contar familias y atar cargas?** En 9:0, 10:0 y 11:0 he mirado *todas* las reglas de resto 4 (9477 por cuerda) que dejan tres familias de la misma carga, tres (6,1,1) ligeros y ningún (1,2,2) ligero.

| cuerda | reglas de ese tipo | sin el paso, Q netos | cargas sueltas en tercios |
|---|---|---|---|
| 9:0 | 24 | 0 en las 24 | sí en las 24 |
| 10:0 | 36 | 0 en las 36 | sí en las 36 |
| 11:0 | 24 | 0 en las 24 | sí en las 24 |

`numerical`. *Ninguna llega a seis.* En las 84 las familias llevan carga distinta de cero, y por eso ninguna sobrevive sin el paso. En estas tres cuerdas, el tres de las cargas y el tres "seis familias → tres" son dos operadores distintos.

**Segundo ejemplo, P28 de 10:0** (build-point20). Su regla también tiene resto 4, y 2T₃R ÷ 3 lo lleva a 0. La cuerda sin el paso no tiene taquión ni gravitinos y contiene sus 28 campos. La ley se cumple en sus 322 fermiones sin SU(8): 99, 126 y 97 en los tres sectores, sin excepción (con el signo del paso al revés). Pero los netos Q, u, d, L, e sin el paso son 2, 0, 2, 3, 2: *dos dobletes de quarks sobreviven*, porque allí dos de las tres familias no llevan carga. `numerical`

**Qué es general y qué es de N30.** General: el paso ata carga y color. Propio de N30: que sin él no quede ningún doblete.

## 4. La puerta de S0

S0 es la cuerda SU(5) × SU(8) que build-onesix dejó abierta. Su vacío de 76 campos tenía D = 0; faltaba F = 0.

**Qué pido.** F = 0 término a término: ningún par de campos encendidos aparece junto en un choque neutro de tres. Son 240 parejas prohibidas. Y que la pareja 10 + 10b de sobra no gane masa.

| choques de hasta… campos encendidos | resultado |
|---|---|
| 1 | abierto, 67 campos |
| 2 | abierto, 58 campos |
| 3 | abierto, **53 campos** |
| 4 | sin decidir, se acabó el tiempo |

`numerical`. **S0 no se cierra:** en su vacío caben D = 0 y F = 0 a la vez. No sé con cuántos campos dejaría de haber vacío.

Dos límites: cuento solo cargas, así que puedo prohibir choques que la cuerda no tiene; y busco el conjunto *mayor*, sin pedir qué fuerzas rompe, de modo que un conjunto pequeño podría seguir abierto a cualquier orden.

## 5. Límites

- Dos puntos con la pareja construida, N30 y P28. La ley de carga y color es general para resto 4; las familias "0 sin el paso", no.
- Los números netos de X se leen con nuestras etiquetas. En X hay otras fuerzas, y la U(1) que queda es la misma que en N30 cuando se enciende el campo que rompe y que X comparte.
- No he mirado la energía del vacío de X ni sus masas de un lazo.
- Todo lo que falla en N30 sigue fallando: charm, bottom, tau.
- Frase de la lista de 32 que rompe: la supersimetría en el espacio-tiempo.

## 6. Registro propuesto

- **R18410** La regla de N30 tiene resto 4; con 2T₃R ÷ 3 cumple el criterio y es el resto de un paso de orden tres. `numerical`
- **R18411** Cada raíz r ÷ 3 del grupo que queda suma 2 al resto: resto 4 pide una raíz, resto 2 pide dos. `symbolic`
- **R18412** 9:0 sin ese paso (X) no tiene taquión ni gravitinos y contiene los 30 campos de N30 con D = F = 0. `numerical`
- **R18413** Sin el paso, N30 pierde los tres Q, L y u, los tres quarks nuevos, los nueve neutros y el Higgs; quedan tres d y tres e. `numerical`
- **R18414** En X, Q_em + color ÷ 3 = − k ÷ 3: el paso de orden tres de N30 es el que ata carga y color. `symbolic`, comprobado en 338 fermiones
- **R18415** Resto 0: el paso no mueve las cargas, solo el recuento de familias. Resto 4: mueve las cargas. `symbolic`, con N30 y P28 (resto 4) y 11:0 (resto 0) como ejemplos
- **R18416** De los 89 conjuntos de 9:0 con fuerzas posibles, 26, 33 y 30 dan resto 0, 2 y 4. `numerical`
- **R18417** En las 84 reglas de resto 4 del tipo de N30 (9:0, 10:0, 11:0), la cuerda sin el paso tiene cero dobletes de quarks netos y cargas sueltas en tercios. `numerical`
- **R18418** S0 admite un vacío de 53 campos con D = 0 y F = 0 término a término, sin masa para la pareja 10 + 10b hasta orden 3. `numerical`
- **R18419** P28 de 10:0 es también el resto de un paso con resto 4: su cuerda sin él cumple la misma ley en 322 fermiones y conserva dos dobletes de quarks. `numerical`

## 7. Siguiente paso exacto

En estas tres cuerdas un solo paso no hace las dos cosas. La razón es concreta: haría falta una regla de resto 4 *que deje sin carga a las tres familias*. P28 deja a dos. Ese es el filtro para la próxima cuerda que se construya, y cuesta segundos por regla (`build_tristep.py both`).

Para N30, la decisión es esta: **se trabaja en 9:0, no en la cuerda sin el paso**. Sin él no hay top ni dobletes. Queda lo que ya faltaba en N30: charm, bottom y tau.
