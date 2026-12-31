> **CORRECCIÓN, 31 de diciembre de 2026 (integración 106).** Donde este informe da a entender que con dos copias *siempre* hay taquión: es *probable, no una ley*. En esa clase se esperan unos 7,7 por división (R17299, R17300, `build-nosusy13`). Los dos taquiones neutros son de las cuerdas 6, 7 y 8, no de la 17 (M64). La cuenta de las 115 sigue. Con el acoplo g, el top de las 18 sale a 190 GeV si el Higgs no se mezcla (R17385).

**Qué se ha construido:** una cuerda con el candado «plano i = familia i» dividida además por la *paridad R*, la operación que distingue cada partícula de su supercompañera. Quedan tres familias limpias, cargas enteras, **un solo quark up pesado por Higgs, ninguna supercompañera y ningún taquión** a nivel árbol.
**Qué elección cambia:** la cuerda de trabajo *no tiene que ser supersímetrica* para tener mano, tres familias y un top. Esa regla es del 3, no un regalo de la supersimetría. Pero sin supercompañeras el precio k_Y = 17/3 deja de tener arreglo en esta clase, y con dos copias (5/3) aparece un taquión.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, que quitar las supercompañeras y conservar quarks up *obliga* a que el Higgs sobreviva como escalar, y las 18 lecturas sin taquión. Comprobación: la rotura con (−1)^F y un desplazamiento es la de la cuerda SO(16) × SO(16), conocida; M50 sale con sus 896 fermiones.

# build-nosusytop: un top pesado sin supercompañeras

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17287 a R17298, solo propuestas. Un autor, un programa, sin lector, nivel árbol. Programa: [build_nosusytop.py](../scripts/build_nosusytop.py). Salida: [build_nosusytop.txt](../data/build_nosusytop.txt). Las 18 lecturas: [build_nosusytop.json](../data/build_nosusytop.json). Sin sorteos de modelos y sin ajustar masas.

## 1. Una página para el propietario

**Paso 1. Qué hace falta para una masa.** El quark top pesa porque Q, u y Higgs se tocan. En la cuerda eso pide tres cosas: que las cargas sumen cero, tres familias distintas y tres planos distintos. *Ninguna de las tres menciona las supercompañeras.*

**Paso 2. Cómo se quitan las supercompañeras.** Con supersimetría cada campo trae dos partículas: un fermión y un escalar. Hago una división por dos que se queda con una de las dos:

- campo impar → se queda el **fermión**;
- campo par → se queda el **escalar**.

Es la *paridad R* de los libros de supersimetría: +1 para las partículas conocidas, −1 para sus compañeras. Allí es una regla sobre los choques. Aquí es una división de la cuerda: lo que tiene −1 *no existe* entre los estados corrientes. En su lugar la cuerda añade otra clase de estados, del paso 5.

**Paso 3. El Higgs sale solo.** Pido una sola cosa: que Q y u sean fermiones. El término Q × u × Higgs tiene que ser par en total:

  impar × impar × (Higgs) = par, luego el Higgs es par, luego **es un escalar**.

Las demás piezas de la familia se ordenan igual, sin elegir nada más:

| Se quedan como fermión | Se quedan como escalar |
|---|---|
| Q, u, e, neutrino derecho, un d, un L | Higgs up, Higgs down, un triplete de color D con su pareja, un neutro |

Es una familia completa a la izquierda de la tabla, tres veces, y sin espejos.

**Paso 4. El top.** La cuenta de build-onetop no cambia. Tres parejas (Q, u); la regla de familias tacha una; la de planos, otra: 3 − 1 − 1 = **1**. Lo he comprobado en 7868 espectros sin supersimetría, *sin una excepción*. Los leptones siguen saliendo con dos masas iguales, como antes.

**Paso 5. Qué queda.** He recorrido todas las formas de esta división en dos listas de cuerdas ya hechas.

| | Una copia de las fuerzas (27) | Dos copias (25) |
|---|---|---|
| k_Y/k₂ | 17/3 | 5/3 |
| Espectros sin supersimetría | 5293 | 2575 |
| Tres familias limpias y cargas enteras | 660 | 115 |
| **Y además sin taquión** | **18** | **0** |

Las 18 vienen de *una sola cuerda madre*, con siete divisiones y cuatro hipercargas.

**Paso 6. Qué se vería en vez de supercompañeras.** Al primer nivel, antes de que un lazo dé masas:

- *No hay* gluino, ni wino, ni squark Q, ni gravitino.
- Tres pares de Higgs, uno por familia, con sus tripletes de color D. Un D puede unirse a quark y leptón, o a dos quarks.
- Una segunda fuerza débil, derecha: W y Z nuevos. Q ve a la vez al Higgs up y al down.
- Fermiones de más, siempre en parejas con su espejo, sin ninguna Q.

*Señal que lo distingue:* fermiones pesados sin escalar gemelo, y escalares sin fermión gemelo. Aviso: la escala natural de todo esto es la de la cuerda, no la de un acelerador.

**Paso 7. Lo que falla primero: las fuerzas.** Con 17/3 ya no hay salida en esta clase. El gluino y el wino ayudaban y ya no están, y no hay parejas Q. *Ningún reparto de masas de los campos que quedan lo arregla* si la cuerda está por encima de 5 × 10¹³ GeV.

**Veredicto. ¿Hace falta la supersimetría?**

| Para | ¿Hace falta? |
|---|---|
| Mano | no |
| Tres familias | no |
| Un solo top | no |
| Evitar el taquión | aquí ayuda: 18 de 660 con una copia, 0 de 115 con dos |
| Un Higgs ligero y un vacío quieto | sin ella nada lo protege; no calculado |

| | |
|---|---|
| **Impuesto** | la cuerda madre, el candado, la división por paridad R, la hipercarga |
| **Observado y usado** | tres familias, cargas enteras, que Q y u son fermiones |
| **Deducido** | el Higgs es escalar; un up pesado; qué partículas nuevas quedan |
| **Primer fallo** | las tres fuerzas con k_Y = 17/3 |

*Confianza: pasos 1 a 3, a mano, el 3 también por código. Pasos 4 a 6, por código, un programa. Paso 7, a mano, a un lazo.*

---

## 2. Qué parte de la regla usa supersimetría (R17287, R17288)

*Symbolic.* La operación es s = (−1)^F × exp(2πi d·P), con d la mitad de un vector de la red izquierda. (−1)^F es el signo de los fermiones del espacio.

1. **El acoplo.** Dos fermiones y un escalar sin girar. Sus momentos derechos solo suman cero si los tres planos son distintos. Es el acoplo ε(planos) × ε(familias). Los estados que s deja en los sectores sin torcer por s son un subconjunto de los de la cuerda supersimétrica, y a nivel árbol conservan sus amplitudes. *La supersimetría no entra en la cuenta.*
2. **La paridad.** En el primer E8 la familia es un 27 de E6. Hay ocho d que respetan color, débil y la SU(3) de familia. Pido Q y u impares: quedan dos, que solo difieren en cuál de los dos d y de los dos L es impar. En las dos, los impares son (Q, u, e, ν, d, L) y los pares (H_u, H_d, D, D*, neutro). Es 27 = 16 + 10 + 1 de SO(10), con 16 impar.
3. Esa d deja SO(16) dentro del E8. *Es el mismo elemento que usa M50.* El signo de M50, leído en un bloque que contiene una familia así, es la paridad R.

**Consecuencia (R17288).** H_u y H_d forman un doblete de la segunda fuerza débil, SU(2) derecha, que sobrevive. Van por tanto en el mismo plano, y eligen la misma Q: top y bottom en el mismo doblete. En la cuerda supersimétrica eso había que pedirlo.

**Lo que sí se pierde.** Con supersimetría un escalar sin masa a nivel árbol sigue así con lazos. Sin ella, el Higgs recibe en general una masa de la escala de la cuerda. *No calculado aquí.*

## 3. M50 tal cual (R17289)

- *De los informes:* sus Q, u y Higgs sin girar salen uno por plano, con una sola etiqueta. La matriz up es (m, m, 0), no (0, 0, m) (R11110, R17267). No lo he repetido.
- *Misma cuenta, a mano,* para down y leptones con los tres campos sin girar: (m, m, 0). Las lecturas con campos de otros sectores no las he mirado.
- **Lo que le falta es la segunda operación, no la supersimetría.** Entre las 18 lecturas hay cuatro (14 a 17 del archivo) en las que d es del tipo de M50: SO(16) en los dos E8. Con el candado dan un top solo.
- *Fuerzas:* M50 no mejora el 17/3 con cargas enteras. La cuenta de R10823 usa vectores de E8 × E8 × E6, y la cuerda sin supersimetría los contiene todos. Las hijas con 5/3 (M53, M57) lo pagan con cargas ½ sueltas o copias.

## 4. La construcción (R17290)

**La clase, escrita antes de calcular.**
- Cuerdas: las 27 de build-planefam y las 25 de build-onetop.
- d en el primer E8: la paridad R del apartado 2, impar en las tres Q y las tres u.
- d en los otros bloques: *todas*, salvo reflexiones que no cambian nada, con d² total igual a 2 o 3. Con total 1 hay un taquión en el sector sin girar. Un total no entero no cierra. En la lectura con dos copias, d respeta el color y la débil de las dos.

**Estados.** s tiene orden 2 y los giros orden 3, así que no hay fases libres nuevas.
1. *Sin torcer por s:* los campos de antes. Queda el fermión si 3P·d es semientero; el escalar, si es entero.
2. *Torcidos por s:* a la derecha cambia la clase. Solo hay fermiones sin masa, con la mano contraria; ningún escalar.
3. *Taquiones:* solo caben con un plano quieto, energía derecha −1/6 y P² = 5/3 a la izquierda. A una pareja así le toca la tercera fase, la que en la cuerda supersimétrica no ocupa nadie.

**Controles.** *Numerical.*
- M50 en el punto E6: 896 fermiones de Weyl y 315 + 135 escalares complejos, iguales que en `core-one`.
- Sumas cúbicas de las 22 cargas en todas las divisiones miradas: error menor de 2 × 10⁻¹³, salvo una U(1) anómala con la proporción debida. Los fermiones torcidos por s son necesarios para que cuadre.
- Los estados derechos y sus fases, por una lista explícita con fracciones exactas.
- Las 18, escritas con t·w en lugar de w: siguen sin taquión en la fase que corresponde.
- *No comprobado:* la invariancia modular de la función de partición completa.

## 5. Qué sale (R17291 a R17293)

*Numerical, lista completa en la clase. Los «espectros» son contenidos distintos dentro de cada cuerda y lectura; entre cuerdas pueden repetirse.*

| | Una copia | Dos copias |
|---|---:|---:|
| Espectros | 5293 | 2575 |
| Un up por cada componente del Higgs de plano | 5293 | 2575 |
| Tres familias limpias, cargas enteras, con taquión | 642 | 115 |
| Tres familias limpias, cargas enteras, sin taquión | **18** | 0 |
| Tres familias limpias, cargas sueltas, sin taquión | 2 | 0 |

- **La madre de las 18** es la primera de build-planefam, SU(3)³ × SU(6) × U(1)¹¹. Sus normas de d por bloque son (1, 0, 1), (1, ½, ½) y (1, 1, 0).
- Quedan SU(3) × SU(2) × SU(2) por SU(6), SU(5) o SU(2) × SU(4), y U(1).
- **Con dos copias** los espectros sin taquión tienen 0, 2, 4 o 9 familias completas, o contenidos que no son familias completas. En la cuerda 17 los tres sin taquión son dos con 2 familias y uno con cargas sueltas.
- Las que más se acercan: las cuerdas 6, 7 y 8 de build-onetop, con *dos taquiones neutros* para nuestras fuerzas. En otras, el taquión lleva las cargas del Higgs. *Idea por comprobar:* un taquión neutro puede apagarse al encender un campo; a la escala de la cuerda no sé calcularlo.

**No tengo una razón para que las tres familias y la ausencia de taquión casi no coincidan.**

## 6. ¿Se llega a nuestras fuerzas? (R17294)

Con los escalares que quedan, y D = 0 para las 22 cargas, seis de las 18 permiten dejar solo SU(3) × SU(2) × U(1). Pido ahora D = 0 para todo el grupo, un campo encendido por multiplete.

| Lectura | D = 0 de todo el grupo | Y además sin términos de tres campos |
|---|---|---|
| 3 | sí, 33 campos | **sin decidir** en 50 s |
| 9 | sí, 27 campos | imposible en esta forma |
| 13 | sí, 33 campos | imposible en esta forma |
| 1, 6, 11 | imposible en esta forma | – |

- Error de D menor de 10⁻¹⁵. Los términos de tres campos cuentan: a nivel árbol el potencial de estos escalares es el heredado de la cuerda supersimétrica.
- **No hay, pues, un punto de equilibrio a nivel árbol mostrado.** Y un lazo lo movería.
- En los tres puntos, dos de los tres Higgs up de plano dan masa a un up cada uno. El tercero se queda sin ninguno por la mezcla de u. *Un Higgs ligero repartido entre los dos daría masa a dos:* la regla habla de una componente.
- Las tres Q no tienen espejo.

## 7. Partículas al primer nivel (R17295)

*Numerical.* Lectura 3, antes de encender nada:

| | Fermiones | Escalares |
|---|---|---|
| Q | 3, sin espejo | **ninguno** |
| u | 3 y 4 parejas | 1 par |
| d | 3 y 8 parejas | 5 pares |
| L | 3 y 14 parejas | 7 con cargas de L y 5 de Higgs up |
| e | 3 y 39 parejas | 20 y 22 |
| Octeto de color, triplete débil | **ninguno** | ninguno |
| Otros | dos parejas de carga entera poco común | ninguno |

En las 18: tres Q fermión, ninguna Q escalar, ningún octeto. *A lazos los escalares pesan, salvo ajuste.* El D da una vía rápida de protón si es ligero, porque toca Q L y u d. **Energía de vacío: no calculada;** el programa guardado es de otra clase de cuerdas.

## 8. Lo que falla primero (R17296)

*Symbolic, a un lazo, relación de árbol en la cuerda, sin umbrales.*
1. Llamo K = 1/α_Y − 1/α₂ − (2/3)/α₃. La cuerda pide K = (17/3 − 5/3)/α₂ = 4/α₂, *positivo*.
2. Con las partículas conocidas K vale +3,8 a 10¹³ GeV, 0 a 5 × 10¹³ y −17,7 a 10¹⁷.
3. Una pareja de d o de L, fermión o escalar, no mueve K. Una de u, de e o de carga poco común lo baja. Solo lo suben Q, los octetos y los tripletes débiles, y no hay.
4. Luego por encima de 5 × 10¹³ GeV no hay solución con *ninguna* elección de masas.

Con supercompañeras, gluino y wino sumaban a favor. No he incluido los bosones de la fuerza derecha por debajo de la cuerda.

**Lo que esto señala.** Sin supercompañeras y solo con lo conocido, color y débil se igualan solos cerca de 10¹⁷ GeV, y piden k_Y = 1,29 (ya estaba en R11540 a R11553 como 1,2 a 1,3). *Para una cuerda sin supersimetría, la meta natural no es 5/3 sino 1,3.*

## 9. Veredicto (R17297)

- **La supersimetría no es necesaria** para la mano, las tres familias ni el top único, y hay ejemplos sin taquión.
- **Sí tiene un precio quitarla:** el taquión con dos copias, el Higgs sin protección y unas fuerzas que casan peor.
- La clase queda *en reserva*: muestra que se puede, no es nuestro mundo.

## 10. Límites

- Un autor, un programa. La ausencia de taquión no está rehecha con otro motor. Solo vale en el punto racional y a nivel árbol.
- No sirve para d que dejen alguna Q o u como escalar, ni para cuerdas fuera de las 52.
- Los acoplos son reglas de selección, no tamaños.
- «Imposible» quiere decir con campos encendidos de uno en uno, sin cancelaciones, y cada valor al cuadrado entre 0,03 y 1 veces el mayor.
- Sin búsqueda bibliográfica. Las cuerdas sin supersimetría con (−1)^F son conocidas ([arXiv:1407.6362](https://arxiv.org/abs/1407.6362), citada en `core-m50`; no la he vuelto a abrir). Que ese signo sea la paridad R puede estar escrito.
- La lista con dos copias usa `build_onetop.py`, de la rama build-planefam @ 7e573be2, aún sin integrar.

**Ejecutado:** `parity`, `m50`, `right`, `survey` completo en las dos listas, `best`, `point`; `ruff`. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17287 | The rule 'one Higgs component, one heavy up' uses only left charges, planes and family labels of two fermions and one scalar; it does not use supersymmetry | symbolic; no exception in 7868 spectra |
| R17288 | In a 27 of E6, an order-two element with (-1)^F that keeps Q and u as fermions, colour, weak force and family SU(3) keeps exactly (Q, u, e, nu, d, L) as fermions and (Hu, Hd, D, D*, singlet) as scalars: it is R-parity divided out, and the E8 is left as SO(16) | symbolic, list of eight elements by code |
| R17289 | M50 lacks the second label, not supersymmetry: with the lock its type of sign gives one heavy up | numerical, readings 14 to 17; M50 matrix from R11110 |
| R17290 | Exact massless spectrum and tachyons of the right-only Z3 x Z3 strings on E8 x E8 x E6 divided by (-1)^F and an order-two shift; cubic sums of the 22 charges vanish up to one anomalous U(1), and M50 comes out with 896 Weyl fermions | numerical; full modular invariance not checked |
| R17291 | Of 5293 spectra from the 27 one-copy strings, 18 have three clean families, whole charges, no superpartners, no tree-level tachyon and one up mass for each plane Higgs; all come from one mother string | numerical, complete in the class |
| R17292 | Of 2575 spectra from the 25 two-copy strings (k_Y/k_2 = 5/3), 115 have three clean families and whole charges and every one has a tachyon | numerical, complete in the class |
| R17293 | The fewest tachyons with three clean families, whole charges and two copies is two, neutral under our forces | numerical |
| R17294 | Three of the 18 have D = 0 for the whole group with the scalars that are left and only SU(3) x SU(2) x U(1) unbroken; with no cubic term, two are impossible in this form and one is undecided | numerical |
| R17295 | None of the 18 has a scalar Q, a colour octet or a weak triplet at the massless level | numerical |
| R17296 | Without superpartners and without Q pairs, octets or weak triplets, k_Y/k_2 = 17/3 cannot meet the measured couplings above 5e13 GeV for any masses of the extra d, L, u, e | symbolic, one loop, no thresholds |
| R17297 | Verdict: supersymmetry is not needed for hand, three families and one top; removing it costs a tachyon in the two-copy class and the coupling match in the one-copy class | verdict |
| R17298 | A string without superpartners and with only the known particles asks k_Y = 1.3, not 5/3 | heuristic, one loop, same estimate as core-hyper |

R17299 a R17306 quedan libres. **Mapa:** «candado sin supercompañeras, una copia», *en reserva*: tres familias, un top, sin taquión, falla 17/3. «Candado sin supercompañeras, dos copias», *apartado* en esta clase: siempre hay taquión. «Dividir por la paridad R», *vivo* como herramienta.

## 12. Siguiente paso

Uno: **la misma división por paridad R en una cuerda guardada de tres familias con k_Y/k₂ entre 1,2 y 1,5.** La lista de M39, M40, M46 y M47 (7/5 y 3/2) ya existe. Pregunta que decide: ¿hay en alguna un elemento de orden dos con Q y u impares y sin taquión? Es la única combinación en la que las fuerzas medidas casan *sin* partículas de más. Si no lo hay, la cuerda de trabajo sigue siendo supersimétrica por el taquión, no por el top.
