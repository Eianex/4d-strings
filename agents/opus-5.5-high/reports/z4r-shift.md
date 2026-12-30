**Decisión del 4D que esta nota cambia:** la protección exacta del Higgs y del protón (Z4R, igual para las tres familias) **sí cabe** en una cuerda nuestra, con un solo desplazamiento más de orden 3. No hace falta conformarse con una protección aproximada por principio. Pero ninguna de las once cuerdas encontradas sirve aún de base: la mejor, **M45**, falla porque su fuerza oculta no puede romper la supersimetría. La próxima búsqueda debe pedir ese grupo oculto desde el principio.

# Z4R-SHIFT: la simetría exacta con un desplazamiento más

> **Nota del 30 de diciembre de 2026, integración 86.** El saldo de equilibrio de M45 contaba solo raíces simples; con todas es −2 (R13731). Las filas 390 y 438 pasan a reserva: se apartaron por pedir un SU(3) oculto entero, que no se observa, y sin pedirlo tienen saldo +6. Fallan el charm y las fuerzas (R13720 a R13733).

> **Nota (integración 57, 29 de diciembre de 2026).** Registrado como R10480 a R10487. **M45** es la fila 159, en reserva; las otras diez, apartadas. **Precisión:** no son las primeras cuerdas nuestras con esta simetría: M6 y el contenido 10 la tenían ya (R7384, R7440, R8288), sin masa directa para ningún quark up. Lo nuevo es que sale de las cinco cuerdas de un giro, donde antes había 0 de 207, y que M45 sí da esa masa. Donde el informe dice «vivo», el mapa dice **abierto**: ninguna cuerda pasa todas las pruebas. Las madres 2, 3 y 4 las mira `z4r-mothers`. No se han repetido las búsquedas al integrar.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10480 a R10487 (R10488-R10499 libres). Rama `opus-5.5-high/z4r-shift`. Sitios 1 y 3. Un autor, sin revisión.

**Palabras.** W es el superpotencial: de él salen las masas. «Clase» = fracción de vuelta que da un campo bajo la simetría; pedimos materia 1/4, Higgs 0 y W 1/2 (W cambia de signo). «Valor» = campo neutro encendido. «Pareja extra» = materia de más, fuera de las tres familias. m_S = masa común de las supercompañeras. k_Y = peso de la hipercarga al nivel de la cuerda (5/3 en SU(5)). «Número de Coxeter» = N para SU(N).

## 1. Resultado

**Lo que falla, primero.**

1. **El grupo oculto de M45.** Con W → −W, un grupo oculto puro que condense debe tener número de Coxeter impar (R10184). M45 tiene SU(4), que se puede romper a SU(3). Pero ese SU(3) no es puro: le quedan cuatro tripletes de carga eléctrica ±1/2 frente a cuatro antitripletes neutros. La carga eléctrica les prohíbe la masa a cualquier orden. *Numérico*, por cargas.
   - Con cuatro sabores ligeros, SU(3) no da el condensado que necesitamos, y quedan partículas ligeras de carga ±1/2. *Heurístico.*
   - Si se rompe el SU(4) entero, esa materia puede pesar, pero no queda fuerza oculta que dé masa a las supercompañeras.
2. **F = 0 no está resuelto en M45.** Con el SU(3) entero hay como mínimo dos ecuaciones más que incógnitas. Una paridad de más las iguala, pero deja una familia sin masas de tipo d y parejas con color sin masa. *Numérico*, es una cuenta y no una demostración.
3. **Las otras diez cuerdas** caen antes: tabla del apartado 3.
4. **k_Y nunca baja de 5/3** en las cinco listas. El intervalo de `low-ky` (1,05 a 1,4) no aparece aquí.

**Lo que sale bien, y es nuevo.**

5. **Once cuerdas tienen la simetría exacta pedida:** tres familias iguales, un solo par de Higgs protegido y todas las parejas extra con masa permitida por la clase. Antes había 0 de 207. *Numérico.*
6. **En siete de ellas las tres fuerzas pueden juntarse** con m_S ≥ 10⁹ GeV (un bucle, masas libres, error 0,5).
7. **M45 pasa casi todo lo demás a la vez** (apartado 2).

## 2. M45, prueba por prueba

SU(3) × SU(2) × U(1) con k_Y = 5/3; oculto SU(4) × SU(2) × SU(2) de nivel 4. Parejas extra: 5 de tipo d, 5 de Higgs, 4 tripletes de hipercarga 1/6, 6 dobletes de hipercarga 0 y 32 singletes de carga 1/2. Red `66622`; los vectores h y s están en el fichero de datos (fila 159).

| Prueba | Resultado | Estado |
|---|---|---|
| Simetría exacta | sí; 968 elementos; 298 de 298 acoplos de tres campos la respetan | *numerical* |
| Fuerzas, masas libres | hasta m_S = 4·10¹² GeV | *numerical* |
| Fuerzas, con las parejas que ya pesan a tres campos puestas arriba | hasta 2,5·10¹¹ GeV (8·10¹¹ si pesan 100 veces menos que la cuerda) | *numerical* |
| D = 0 | sí, con 39 valores | *numerical* |
| U(1) de más | ninguno | *numerical* |
| Top | un solo quark up con acoplo de tres campos al Higgs que sigue ligero | *numerical* |
| Mezcla de quarks | las cargas permiten todas las entradas; tamaños sin calcular | *numerical* (cargas) |
| Neutrinos | masa de Majorana de tres campos para 18 a 24 de los 41 a 47 de clase 1/4 | *numerical* |
| Color | de 9 parejas con color, solo 1 pesa a tres campos; las 9 pueden pesar a órdenes altos | *numerical* |
| Grupo oculto con número de Coxeter impar | **falla**: SU(3) con materia que no puede pesar | *numerical* + *heuristic* |
| F = 0 | sin resolver; faltan dos incógnitas | *numerical* (cuenta) |

La prueba de color es la que tumbó a M34. Aquí sale al revés, y bien: las parejas con color, que ayudan a las fuerzas, son las que pueden quedarse ligeras.

## 3. Las once cuerdas

| Fila | Oculto | Mayor m_S con masas libres | Dónde cae |
|---|---|---|---|
| **159 (M45)** | SU(4), SU(2), SU(2)₄ | 4·10¹² | SU(3) oculto con materia de carga ±1/2 |
| 802 | SU(3), 3 SU(2), 2 SU(2)₄ | 4·10¹³ | lo mismo; además faltan masas de Higgs y de los tripletes de hipercarga 1/6 |
| 493 | SU(4), SU(3), SU(2)₄ | 5·10¹¹ | sin D = 0 si se deja un SU(3) entero |
| 94 | SU(4), SU(2)₄ | 4·10⁹ | con un SU(3) entero sobra siempre un U(1) |
| 390 | SU(3), 4 SU(2), 2 SU(2)₄ | 4·10⁹ | SU(3) con materia de carga ±1/2 y sin top de tres campos (muestra) |
| 438 | 2 SU(3), 2 SU(2), 2 SU(2)₄ | 4·10⁹ | un SU(3) lleva carga ±1/2; el otro deja sin masa a los quarks d y a los leptones, y las fuerzas no se juntan (muestra) |
| 460 | SU(4), SU(2), 2 SU(2)₄ | 4·10⁹ | sin D = 0 si se deja un SU(3) entero |
| 244, 461 | con SU(4) y SU(3) | – | las fuerzas no se juntan |
| dos de la quinta cuerda madre | SU(4) de nivel 2 | – | las fuerzas no se juntan; sin top de tres campos |

Los grupos ocultos no incluyen el SU(2) débil. «SU(2)₄» es de nivel 4. m_S en GeV.

**Qué parte falla, en un párrafo.** La simetría ya no es el problema. El problema es la fuerza oculta. Los SU(3) ocultos que quedan enteros llevan materia de carga eléctrica ±1/2 descompensada, así que ni se vacían ni condensan. En las otras cuerdas, dejar entero un SU(3) impide D = 0 o deja un U(1). La única excepción vista, el segundo SU(3) de 438, pierde las masas de los quarks d. No añado un segundo desplazamiento, como pide el encargo.

## 4. Impuesto y deducido

| Enunciado | Tipo | Contraejemplo que lo tumbaría |
|---|---|---|
| Las cinco cuerdas de `z4r-build`; un desplazamiento de orden 3 | IMPUESTO | otra cuerda madre |
| Clases de Z4R y parejas extra con masa de W | IMPUESTO | – |
| Color y débil del mismo nivel | IMPUESTO | – |
| Existen once cuerdas con la simetría | DEDUCIDO | un acoplo de tres campos que la viole: 0 en las once |
| El SU(3) oculto de M45 no puede quedarse sin materia | DEDUCIDO, por cargas | una masa entre triplete y antitriplete con carga total 0: no hay ninguna |
| **Contraejemplo** a «la simetría exacta no cabe en estas cuerdas»: M45 | | – |

## 5. Qué se ha mirado y qué se ha cortado

El desplazamiento tiene dos formas: con giro derecho (1/3, −1/3, 0), como en M6, o sin giro.

| Forma y cuerda madre | Desplazamientos con SU(3) y SU(2) | Hipercargas con tres familias y k_Y ≤ 2,75 | Examen de clases |
|---|---|---|---|
| Con giro, 1 | 458 703 | 1 936 | 212 casos: 9 limpios, 20 sin decidir |
| Con giro, 2 | 686 421 | 8 346 | **cortado** |
| Con giro, 3 | 458 703 | 5 317 | **cortado** |
| Con giro, 4 | 275 292 | 1 293 | **cortado** |
| Con giro, 5 | 5 589 | 23 | 21 casos: 2 limpios |
| Sin giro, 5 | – | – | 37 casos: 0 limpios |
| Sin giro, 1 a 4 | – | – | **cortado** |

**No es una lista completa ni una exclusión.** Otros cortes:

- Con k_Y mayor que 5/3 solo he examinado las cuerdas cuyas fuerzas se juntan y k_Y ≤ 7/3.
- Las hipercargas con un parámetro libre no están leídas (69 en la primera cuerda), y 329 búsquedas de hipercarga se pararon por tamaño.
- Una cuerda por cada firma de espectro.
- Los 20 casos sin decidir de la primera cuerda: en 17 la simetría levantada viola algún acoplo y en 3 no se pudo levantar. No cuentan como limpios ni como fallos.
- Solo elementos de orden 4, y solo medias vueltas que no intercambian los planos 1 y 2.
- «Permitido por cargas» es condición necesaria: no he aplicado las reglas de sector a órdenes altos. Las prohibiciones por carga sí son firmes.
- Las filas 390 y 438 tienen miles de elementos; en ellas he mirado los primeros que cumplen D = 0.

## 6. Comprobaciones

- Contador rápido frente al índice independiente: 0 diferencias en 36 casos por cada cuerda madre.
- Espectro de cada cuerda examinada: índice y motor de 18 elementos dan los mismos números netos, con la misma torsión.
- Simetría: exacta en todos los acoplos de tres campos de las once cuerdas; un elemento plantado aparece siempre; con la clase de W alterada falla.
- `ruff` limpio. No he lanzado pytest ni Lean.

## 7. Cuentas

- **Elegidos:** la cuerda madre, el desplazamiento, la hipercarga, el elemento de simetría y el conjunto de valores encendidos.
- **Reproducidos:** ninguna medida. Tres familias, un Higgs y un solo quark pesado vienen de haber elegido la cuerda.
- **Reservados** (no usados para elegir): masas de los quarks ligeros, mezcla, masas de neutrinos y vida del protón. Sin calcular.

## 8. Mapa y siguiente paso

- **M45: en reserva.** Vuelve si aparece otra forma de romper la supersimetría sin ese SU(3).
- **Z4R exacta con un desplazamiento más: vivo.** Es la primera vez que las tres familias salen iguales con el Higgs protegido.
- **Las otras diez: apartadas.**

**Siguiente paso exacto.** Quedan sin examinar las listas de las cuerdas madre 2, 3 y 4 (1 350, 736 y 267 hipercargas con k_Y = 5/3). Antes del examen de clases, que es lo caro, hay que poner un filtro de segundos: un SU(3) o SU(5) oculto cuya materia esté compensada carga a carga. Ese filtro habría quitado M45 y la 802 antes de empezar.

## 9. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10480 | numerical | One more order-3 shift on two of the five one-turn A2^3 strings gives eleven strings with an exact Z4R: three families alike, one protected Higgs pair, all extra pairs allowed a mass by class |
| R10481 | numerical | In seven of the eleven the three forces can meet for m_S of at least 1e9 GeV at one loop with free pair masses |
| R10482 | numerical | M45 has D = 0 without extra U(1), one cubic up coupling with the light Higgs, and forces up to 2.5e11 GeV with its cubic pair masses at the string scale |
| R10483 | numerical | The hidden SU(3) of M45 keeps four flavours that electric charge forbids to get a mass at any order |
| R10484 | heuristic | Hence the hidden SU(3) of M45 gives no condensate with W -> -W and leaves light states of charge 1/2 |
| R10485 | numerical | With that SU(3) whole, the F conditions of M45 exceed the free class-0 values by at least two; one more parity balances them but forbids the down masses of one family |
| R10486 | numerical | No hypercharge below k_Y = 5/3 appears with three families in the turned shifts of the five strings |
| R10487 | numerical | Shifts without a right turn on the fifth string: 37 cases examined, none clean |

Programas: `z4r_shift_list.py`, `z4r_shift_scan.py`, `z4r_shift_count.cpp`, `z4r_shift_index.py`, `z4r_shift_classes.py`, `z4r_shift_hit.py`, `z4r_shift_vacuum.py`. Datos: `data/z4r_shift.json`.

## Nota al integrar (29 de diciembre, integración 58)

El conjunto de 39 valores de M45 no se comprobó con la parte de D = 0 de las raíces ocultas, ni se buscaron en él términos F solos. Con las dos condiciones queda un caso, de 19 valores y 4 escalas libres, que rompe el SU(4) oculto (R10647).
