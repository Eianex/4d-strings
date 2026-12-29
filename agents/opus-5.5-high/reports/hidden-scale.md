**Decisión en 4D que cambia: el E6 oculto y puro de M30 y M31 deja de ser una ventaja. Fija la escala de la supersimetría, sí, pero demasiado alta. El desplazamiento que se añada a M30 tiene que romper ese E6; si es de orden 3 puede dejarlo en SU(3)³ o en SU(5) × SU(2), que sí caben.**

# HIDDEN-SCALE: ¿fija la cuerda la masa de las supercompañeras?

> **Nota (integración 53, 29 de diciembre de 2026).** Registrado como R10260 a R10268. Pasa otra vez `hidden_scale_test.py`. **Corregido (R10301, R10307, [dilaton-target.md](dilaton-target.md)):** «C de 5 o menos» habla de la escala con **un** grupo, y un grupo solo no fija el acoplo. En una carrera de dos vale para el menor; con una constante en W, el tope baja a 4. Romper el E6 de M30 es necesario y no basta.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10260 a R10268 (R10269 a R10279 libres). Rama `opus-5.5-high/hidden-scale`. Un autor, sin revisar.

**Notación.** m_S: masa común de las supercompañeras. x: inversa del acoplo de la cuerda, 1/α de un grupo de nivel 1. C: número de Coxeter del grupo oculto (N para SU(N), 12 para E6). M_s: escala de la cuerda, entre 4 y 9·10¹⁷ GeV aquí. c: cociente desconocido entre m_S y la masa del gravitino. «Pareja extra»: materia de más, fuera de las tres familias. «Vev»: valor de un campo en el vacío. W: superpotencial. 56 es la cuerda SU(5) × SU(2) número 56 (torsión 48, 60).

## 1. Resultado

**Ninguna de las cinco cuerdas pasa las cuatro pruebas con la escala que da su propio grupo oculto.**

| cuerda | grupo oculto que condensa | m_S que da, c = 1 | ¿cuánto falla? | veredicto |
|---|---|---|---|---|
| **M30** | E6 de nivel 1, sin materia | 4·10¹⁶ GeV o más si las fuerzas se juntan | **5 órdenes** por encima del límite habitual del Higgs (5·10¹¹); 2 órdenes en el caso más favorable imaginable | no; el E6 estorba |
| **M31** | el mismo | las fuerzas no se juntan en ningún punto | 5 unidades de 1/α, aun con todas las masas extra libres | no |
| **M2** | ninguno en su vacío | no hay escala | – | m_S sigue siendo elegida |
| **M6** | ninguno con su simetría de orden 4 | no hay escala | – | m_S sigue siendo elegida |
| **56** | SU(3) de nivel 1; su materia recibe masa con dos vevs | 10¹² a 2·10¹³ GeV en sus seis puntos | **0,4 a 1,6 órdenes** por encima del Higgs; las fuerzas fallan entre 3,4 y 5,3 | la más cercana, pero no pasa |

1. **La idea funciona como mecanismo:** el entero C fija la escala casi solo. No favorece a M30. *(heuristic: el tamaño del condensado es una estimación.)*
2. **En M30 y M31 el E6 no se puede quitar con vevs.** Ningún campo sin masa lleva carga suya. Los otros grupos ocultos no sirven de contrapeso: conservan demasiada materia ligera. *(numerical)*
3. **Una cota que no depende de ninguna masa extra:** con k_Y = 3, la hipercarga sola obliga a x ≤ 19,6. Con E6 eso da una masa de gravitino de al menos 4·10¹³ GeV. *(heuristic por el prefactor)*
4. **Un filtro para la próxima cuerda:** con la materia de M30 y c = 1, un grupo oculto puro cabe en las fuerzas y el Higgs solo si C es 5 o menos.

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| m_S = c · masa del gravitino, con c entre 0,01 y 100 | IMPUESTO | – | Una W total que se cancele casi exactamente da menos; es otro número elegido |
| Un lazo, sin umbrales de cuerda | IMPUESTO | – | Para salvar M30 el umbral del E6 tendría que ser de unas 21 unidades de 1/α |
| Paridad de materia de M30 y M31, la guardada | IMPUESTO | – | Solo esa paridad |
| El E6 de M30 y M31 tiene nivel 1 y cero materia | DEDUCIDO | numerical, espectro exacto | – |
| Ningún otro grupo oculto entero de M30 o M31 condensa | DEDUCIDO | numerical, por cargas | Subgrupos menores, no mirados: condensarían mucho más bajo |
| m₃/₂ ≥ 4·10¹³ GeV con E6 y k_Y = 3 | DEDUCIDO | heuristic | Un prefactor 80 veces menor que el estimado |
| La materia del SU(3) de la 56 pesa con dos vevs | DEDUCIDO | numerical, regla exacta | El coeficiente, de orden uno, está supuesto |
| Grupos que deja un desplazamiento de orden 2 o 3 dentro de E6 | DEDUCIDO | symbolic, lista completa | No dice si la cuerda conserva tres familias |

## 2. Los grupos ocultos

b = 3C − T mide la fuerza: positivo quiere decir que crece a baja energía. T cuenta la materia.

| cuerda | grupo (nivel 1) | T | b con toda la materia | T que queda sin masa si el grupo se conserva | ¿condensa? |
|---|---|---:|---:|---:|---|
| M30, M31 | E6 | 0 | **36** | 0 | sí, siempre |
| M30 | SU(2), SU(2)′ | 23; 27 | −17; −21 | 14,5; 23 | no |
| M30 | SU(4) | 24 | −12 | 22 | no |
| M31 | SU(2), SU(2)′ | 30; 33 | −24; −27 | 2; 14 | no: el mejor queda con C efectivo 0 |
| M31 | SU(4) | 24 | −12 | 8 | no |
| 56 | SU(3) | 2 | 7 | 0, y b = 9 | sí |

- La columna de la derecha es el caso **más favorable**: cuenta como pesada toda pareja que las cargas permitan, a cualquier orden, con D = 0 y sin romper el grupo.
- Conservar uno de esos grupos en M30 deja además al menos 39 parejas del Modelo Estándar sin masa. En M31, al menos 3.
- En la 56, el SU(2) de nivel 3 lo rompen los propios vevs. La materia del SU(3) son dos parejas neutras. En los seis puntos pesan 0,12 M_s cada una (E1·E6), y eso reduce el condensado cuatro veces.
- **M2 y M6, de tareas anteriores (R7260 a R7268):** el vacío de M2 rompe todos sus grupos ocultos. Uno de sus SU(2) solo puede quedar si se pierde la paridad que protege el protón. En M6 ninguno sobrevive a la simetría de orden 4 (R7268, solo subgrupos regulares simples).

## 3. La escala

Para un grupo puro de nivel k, con P la reducción por masas ocultas:

    m₃/₂ ≈ P · 0,14 · (C/2) · e^(−2πkx/C) · M_P / √(x/2π)

El 0,14 es el mismo prefactor de `hidden-condense`. Lo importante es el exponente: cuánto baja m₃/₂ cuando x crece en una unidad.

| grupo | C/k | órdenes por unidad de x | m₃/₂ en x = 7,5 (GeV) |
|---|---:|---:|---:|
| SU(2)₁ | 2 | 1,36 | 2·10⁷ |
| SU(3)₁ | 3 | 0,91 | 7·10¹⁰ |
| SU(5)₁ | 5 | 0,55 | 6·10¹³ |
| E6₁ | 12 | 0,23 | 4·10¹⁶ |

**Lo que no sabemos: c.** Va de 0,01 (supercompañeras más ligeras que el gravitino por un lazo) a 100. Si una constante en W frena el dilatón, m₃/₂ sube 4πkx/C veces: ocho en M30 con x = 7,5. Un umbral de una unidad en 1/α mueve el E6 solo 0,23 órdenes. El μ del Higgs es del mismo orden que m₃/₂ si solo viene del condensado. En M30 no: μ ya está permitido en W con seis vevs.

## 4. Las cuatro pruebas

**Cómo se hace.** x y m_S no se eligen por separado: m_S sale de x, y x tiene que ser el acoplo donde llegan las tres fuerzas medidas con ese m_S. En M30, M31, M2 y M6 dejo libres las masas de las parejas extra, entre 1 TeV y M_s. Así un «no» vale para cualquier reparto de masas, y un «sí» solo dice que existe alguno. En la 56 las masas son las de sus seis puntos.

### M30

| prueba | resultado |
|---|---|
| (b) fuerzas, c = 1 | se juntan solo con x ≤ 7,5, y entonces m_S ≥ 4·10¹⁶ GeV. Piden **11 parejas o más** por debajo de m_S; alguna, a 1 TeV si x = 7,5 y nunca por encima de 3·10⁵ GeV |
| (b) sin parejas por debajo de 10⁻⁴ M_s | fallan en 10 unidades de 1/α |
| (b) c = 0,01 | se juntan con x ≤ 12,25 y m_S ≥ 3·10¹³; bastan 2 parejas ligeras |
| (a) Higgs, solo el Modelo Estándar bajo m_S | hay que bajar c hasta 10⁻³·⁴ en el mejor punto y 10⁻⁶·⁸ en el peor. **No** |
| (a) Higgs, con esas parejas ligeras | posible: sus fermiones mantienen positivo el cuártico. Las 105 muestras de masas dan un valor compatible con algún tan β |
| (c) protón | dimensión 5: sin peligro a esa m_S. Dimensión 6: si las 13 parejas d pesan M_s las fuerzas fallan en 7; con seis ligeras, en 0,6. u u d e sigue permitido |
| (d) neutrinos | 3·10¹³/m_S eV por y²: 0,03 eV a 10¹⁵ GeV y 7·10⁻⁴ a 4·10¹⁶, con y = 1. Corto con c = 1 |

La cuarta fila es una **corrección a la lectura habitual**: «m_S no puede pasar de 5·10¹¹ GeV» supone que bajo m_S solo está el Modelo Estándar. Con muchas parejas ligeras no vale. M30 no queda descartada por el Higgs en ese rincón. Pero ese rincón pide once o más masas pequeñísimas elegidas a mano, y sus vacíos conocidos no las dan.

### M31

Con c = 1 el menor fallo de las fuerzas es 5,3; con c entre 0,01 y 100, 3,6. Tiene más dobletes y menos parejas de color que M30, y no puede compensar un m_S tan alto.

### 56, los seis puntos con F = D = 0

El último octeto no tiene masa hasta diez vevs. Lo pongo en m_S, que es lo que daría la ruptura de la supersimetría. **Aquí solo queda c sin fijar**, además de lo que ya se eligió al construir los puntos.

| juego | x | m_S (GeV), c = 1 | fallo, octeto en m_S | fallo, octeto libre | m_S que preferirían las fuerzas (fallo) |
|---|---:|---:|---:|---:|---|
| 1 | 5,1 | 3·10¹² | 3,9 | 2,5 | 10^10,2 (2,2) |
| 2 | 4,3 | 2·10¹³ | 5,3 | 2,3 | 10^7,5 (0,7) |
| 7 | 5,5 | 10¹² | 3,7 | 1,8 | 10^9,2 (1,3) |
| 9 (a) | 4,5 | 10¹³ | 3,4 | 0,85 | 10^9,5 (0,35) |
| 9 (b) | 4,3 | 2·10¹³ | 3,7 | 0,9 | 10^9,5 (0,3) |
| 11 | 5,2 | 3·10¹² | 4,9 | 1,7 | 10^7,2 (0,2) |

- **Higgs:** el límite es 5·10¹¹. Con c = 1 sobran de 0,4 a 1,6 órdenes. Con c = 0,01, m_S baja a 6·10¹⁰–10¹² y cuatro puntos entran o quedan en el borde, con fallos de 2,0 a 3,6 en las fuerzas.
- **Fuerzas:** preferirían m_S entre 10⁷ y 10¹⁰ GeV. Faltan de 2 a 6 órdenes.
- **Protón, dimensión 5:** QQQL iba 4·10⁷ veces por encima del límite a 3 TeV. Baja como 1/m_S, así que a 10¹² GeV queda por debajo. Esta m_S **arregla** ese fallo. *(heuristic)*
- **Neutrinos:** con neutrinos derechos a m_S harían falta acoplos de 0,04 a 0,2. No calculado.
- Los fallos de charm y strange de la 56 (R10087) no cambian.

### M2 y M6

- **M2.** Sin paridad de materia, su SU(2) daría cualquier m_S entre 10³ y 10¹¹ GeV según las masas extra, y las fuerzas cierran: compatible, sin predicción. Pero sin esa paridad cae la protección del protón.
- **M6.** Aunque su SU(2) de nivel 1 sobreviviera, las fuerzas fallarían en 2,8 o más, con m_S de unos TeV.

## 5. El punto débil: nada frena el dilatón

Un condensado solo empuja el acoplo hacia cero. Lo que tiene cada cuerda:

- **M30, M31:** un solo grupo que condense. No hay carrera entre dos condensados. Queda una constante en W o una corrección de K, ninguna calculada. La constante sube m₃/₂. **El «no» de M30 aguanta** con las dos, salvo que W se cancele a una parte en 10³ o más, que sería un número elegido.
- **56:** un solo grupo. En sus puntos W vale cero en los órdenes resueltos: sin constante. La estimación de m_S se mueve con x, 0,9 órdenes por unidad, y no hay nada calculado que fije x. Aquí sale de las fuerzas, no de la dinámica.
- **M2, M6:** ningún condensado, así que tampoco esta vía.

La energía del vacío no está calculada en ninguna: si es negativa hace falta además una subida.

## 6. Qué hacer con la próxima cuerda

Con la materia de M30 y masas extra libres, qué grupos ocultos puros caben a la vez en las fuerzas (0,3) y en el Higgs con solo el Modelo Estándar debajo:

| C del grupo | c = 0,01 | c = 1 | c = 100 |
|---:|---|---|---|
| 2 | sí | sí | sí |
| 3 | sí | **sí**, m_S de 10⁷ a 2·10¹¹ | sí |
| 4 | sí | sí, 10⁹ a 4·10¹¹ | por poco |
| 5 | sí | **sí**, 5·10¹⁰ a 3·10¹¹ | no |
| 6 | sí | no (sí con margen 3) | no |
| 8 | en un solo punto | no | no |
| 12 | no | no | no |

Un desplazamiento añadido que actúe dentro del E6 deja, según su orden (lista completa, *symbolic*):

- **orden 2:** SU(6) × SU(2) o SO(10). C = 6 y 8: fuera, salvo con c pequeño;
- **orden 3:** **SU(3)³**, **SU(5) × SU(2)**, SU(6), SO(8) o SO(10).

Los dos marcados tienen C = 3 y 5. **Son también los dos que R10184 admite con la simetría de orden 4 que protege el Higgs y el protón** (C impar). Dos cuentas independientes apuntan al mismo sitio. No es una prueba: el desplazamiento trae materia nueva y puede cambiar las familias, y la SU(2) que acompaña a SU(5) tendría que romperse.

## 7. Cuenta de números

| Elegidos | Reproducidos | Reservados, sin usar en ningún ajuste |
|---|---|---|
| c; el prefactor; todas las masas extra de M30, M31, M2 y M6; en la 56, los puntos de su5su2-b (4 tamaños, 1 ajuste, coeficientes al azar) y el octeto en m_S | **ninguno**. Las tres fuerzas entran como dato para obtener x | Higgs: falla en M30 y M31 sin parejas ligeras, y por 0,4 a 1,6 órdenes en la 56. Protón dimensión 5: pasa en la 56 y en M30. Neutrinos: sin decidir |

m_S deja de ser elegida a cambio de c. Es un avance solo si c se llega a calcular.

## 8. Límites

- El tamaño del condensado es de teoría de campos. En M30 con x ≤ 7,5 el E6 se hace fuerte a 0,3 M_s o más: apenas queda sitio para esa teoría, y los números son órdenes de magnitud.
- Un lazo para las fuerzas y ningún umbral de cuerda. Para la tabla de C uso un paso de 0,5 en x y de una década en m_S.
- «Se junta» significa que existe un reparto de masas, no que un vacío lo dé. Las muestras de masas de la prueba del Higgs son 24 por punto, con semilla fija.
- Las reglas de masa ocultas de M30 y M31 son de cargas; no aplico la regla del lado derecho, que solo podría quitar masas.
- No he buscado vacíos ni cuerdas nuevas. No he mirado otras paridades de M30.

## 9. Comprobaciones hechas

- `hidden_scale_test.py`, pasa: prefactor igual al de `hidden_condense_min` (3,9·10⁵ GeV en su control), E6 sin materia y de nivel 1, la cota de la hipercarga, el borde x = 7,5 de M30 y la lista de subgrupos de E6.
- La 56 con m_S = 3 TeV reproduce los fallos de `su5su2b_forces` (allí se da la diferencia mayor entre fuerzas, el doble del error de aquí).
- `ruff check agents/opus-5.5-high`: limpio. Sin pytest completo ni Lean.
- **Correcciones propias en el camino:** la primera tabla contaba T al doble (normalización de las raíces); los signos de b y el veredicto no cambiaron. Un cálculo en la 56 tardó demasiado y lo reescribí.

Órdenes, desde `scripts/` con `PYTHONPATH=../../../src:.` (diez minutos en total):

```
python hidden_scale_groups.py groups.json
python hidden_scale_window.py groups.json window.json      # 6 min
python hidden_scale_floor.py groups.json floor.json
python hidden_scale_higgs.py groups.json higgs.json
python hidden_scale_56.py s56.json
python hidden_scale_test.py
```

Datos: `data/hidden_scale.json`.

## 10. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10260 | numerical | In M30 and M31 the hidden E6 has level one and no massless matter, so no neutral value can break it; kept whole, the hidden SU(2) and SU(4) factors always keep too much light matter to condense |
| R10261 | heuristic | With k_Y = 3 the hypercharge alone bounds 1/alpha at the string scale by 19.6, so a pure level-one E6 gives a gravitino mass of at least 4e13 GeV for any masses of the extra pairs |
| R10262 | heuristic | In M30, with m_S equal to the gravitino mass of its E6, the forces join at one loop only for 1/alpha up to 7.5 and m_S of at least 4e16 GeV, with eleven or more pairs lighter than m_S |
| R10263 | heuristic | In M31 the forces never join on the curve of its E6: least miss 5.3 in 1/alpha, 3.6 with a factor between 0.01 and 100 |
| R10264 | numerical | In string 56 the two pairs of the hidden level-one SU(3) get masses with two values at the six points, which leaves a pure SU(3) |
| R10265 | heuristic | At the six points of string 56 the hidden SU(3) gives m_S of 1e12 to 2e13 GeV; the forces then miss by 3.4 to 5.3 with the last octet at m_S |
| R10266 | heuristic | With the pairs of M30 free, a pure hidden group of level one meets the forces and the Higgs mass only for Coxeter number 5 or less (6 or 8 only with a factor 0.01) |
| R10267 | symbolic | An inner element of order 2 leaves SU(6) x SU(2) or SO(10) of E6; one of order 3 leaves SU(3)^3, SU(5) x SU(2), SU(6), SO(8) or SO(10), up to U(1) factors |
| R10268 | numerical | The limit of 5e11 GeV on m_S from the Higgs mass needs only the Standard Model below m_S: in 105 samples of M30 with fourteen or more light pairs the quartic stays positive up to m_S |

## 11. Mapa

- **M30: candidato, con una condición nueva:** su E6 oculto debe romperse. Con él entero, m_S sale 5 órdenes alta.
- **M31: en reserva.** El mismo E6, y las fuerzas no cierran con él.
- **M2: candidato,** sin cambio; su vacío no fija m_S.
- **M6: apartado,** sin cambio.
- **56: en reserva.** Es la única con un condensado de tamaño razonable; siguen charm, strange y las fuerzas.
- **«m_S fijada por el grupo oculto»: abierto.** El mecanismo reduce la elección a c; falla en las cinco.

## 12. Siguiente paso

En la lista de `sixth-shifts`, poner primero los desplazamientos de orden 3 sobre M30 que actúan dentro del E6 y lo dejan en SU(3)³ o SU(5) × SU(2). Contar en ellos tres familias, T de cada grupo oculto y si su materia puede pesar. Si alguno pasa, repetir `hidden_scale_window.py` con su C y sus parejas: son dos minutos y dice si m_S, fuerzas y Higgs coinciden sin elegir la escala.
