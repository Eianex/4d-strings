**Decisión del 4D que esta nota cambia:** el grupo oculto que le faltaba a M45 no es raro: 359 cuerdas de las madres 2, 3 y 4 tienen un SU(3) o SU(5) oculto con la materia compensada carga a carga. Lo que no sé todavía es si alguna conserva además la simetría exacta (Z4R): de las 52 examinadas, ninguna. **No hay base nueva.** Trabajo cerrado a mitad por cambio de prioridades.

# Z4R-MOTHERS: buscar primero el grupo oculto

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10620 a R10624 propuestos (R10625-R10639 libres). Rama `opus-5.5-high/z4r-mothers`. Un autor, sin revisión.

**Palabras.** W es el superpotencial; Z4R exacta: materia 1/4 de vuelta, Higgs 0, W → −W. «Compensada»: por cada estado del grupo oculto con unas cargas dadas hay otro con las opuestas, así que la carga no prohíbe su masa. «Madre»: cuerda de partida, numeradas 1 a 5 como en [z4r-shift.md](z4r-shift.md) (en el código, 0 a 4). x = 1/α de la cuerda.

## 1. Resultado

1. **Ninguna cuerda pasa todo.** 52 de las 132 candidatas de la madre 4 tienen hecho el examen de Z4R: 0 limpias, 42 sin solución y 10 sin decidir (la simetría levantada viola algún acoplo de tres campos, y eso puede ser fallo del levantamiento). *Numérico.*
2. **El filtro del grupo oculto funciona y tarda 0,1 s por cuerda.** *Numérico*, solo con k_Y = 5/3:

| Madre | Espectros distintos | Con SU(3) o SU(5) compensado | De ellos, con SU(5) | Examen de Z4R |
|---|---|---|---|---|
| 1 | 138 | 36 | 2 | ya hecho en `z4r-shift` |
| 2 | 501 | 146 | 6 | **sin hacer** |
| 3 | 309 | 81 | 6 | **sin hacer** |
| 4 | 170 | 132 | 58 | 52 hechas, 80 sin hacer |

3. **En la madre 4 las pruebas baratas casi no descartan nada:** 130 de 132 cumplen a la vez D = 0, ningún U(1) de más, masa permitida por carga para toda la materia extra, y fuerzas compatibles con la escala del condensado. *Numérico*; la última, *heurístico*. No se ha pedido ahí la clase de Z4R: los valores usados podrían romperla.

## 2. De dónde salen las cargas ±1/2 de M45

1. Sumo a la hipercarga el centro del color y el de la fuerza débil. Ese número es entero si la carga eléctrica es normal, y semientero si es fraccionaria.
2. En M45, los 374 campos siguen una regla sin excepción: **semientero en los sectores con un número impar de giros de un sexto, entero en los pares.** El 1/2 viene del desplazamiento h de la madre. *Numérico.*
3. **El desplazamiento nuevo no puede arreglarlo ni causarlo.** Es de orden 3, y tres veces un semientero sigue siendo semientero: su aportación solo repite la de la red. *Simbólico*, si las cargas son múltiplos de 1/2.
4. En las 1118 cuerdas del filtro: en 204 el 1/2 viene solo de h (108 compensadas), en 900 también de la red (281 compensadas) y 14 tienen cargas que no son múltiplos de 1/2.
5. En M45 los cuatro tripletes cargados salen de sectores impares y los antitripletes neutros de pares. Compensar pide que cada grupo se anule **por separado**. Es una condición sobre el desplazamiento, pero no una fórmula: por eso el filtro cuenta.

## 3. Salidas que permitía M45

| Salida | Veredicto | Estado |
|---|---|---|
| SU(3) confinado con sus 4 sabores | No sirve: con N + 1 sabores, W = (B M B̄ − det M)/Λ⁵ y en el vacío neutro W = 0. No hay condensado. Los mesones de carga ±1/2 solo ganan masa ~Λ²/M_s | *literature* (hep-th/9509066, ec. 4.20) + *heuristic* |
| SU(2) de nivel 4 | La simetría lo permite (nivel par, número de Coxeter par), pero su fuerza es 4 veces menor y condensa a una escala inútil | *symbolic* + *heuristic* |
| Los SU(2) de nivel 1 | Prohibidos si son puros (R10184) | *symbolic* |
| Otra hipercarga con el mismo desplazamiento | No hay otra en la lista guardada, que corta en k_Y = 2,75 | *numerical* |

**Aviso para cualquier candidata.** Un solo condensado no fija x: se escapa (R10300 a R10309). Con Z4R exacta hacen falta dos grupos de Coxeter impar y distinto, SU(3) × SU(5). No he visto ninguna cuerda con los dos compensados a la vez en factores distintos; las que tienen dos factores compensados dan SU(3) y SU(3).

## 4. Impuesto y deducido

| Enunciado | Tipo |
|---|---|
| Madres, un desplazamiento de orden 3, k_Y = 5/3, tres familias | IMPUESTO |
| SU(3) o SU(5) oculto de nivel impar, entero o dentro de un grupo mayor | IMPUESTO por W → −W (R10184, R10305) |
| Origen del ±1/2 en h o en la red, nunca en el desplazamiento de orden 3 | DEDUCIDO |
| 359 cuerdas nuevas con grupo compensado | DEDUCIDO (numérico) |
| Contraejemplo a «compensado basta»: las 42 sin solución de Z4R | – |

**Cuentas.** Elegidos: madre, desplazamiento, hipercarga. Reproducidos: ninguna medida. Reservados: masas ligeras, mezcla, neutrinos y protón; sin calcular.

## 5. Límites y comprobaciones

- No es una exclusión: quedan sin examen de Z4R 80 cuerdas de la madre 4 y las 227 de las madres 2 y 3; de estas últimas tampoco están hechas las pruebas baratas. No he leído k_Y > 5/3 ni las hipercargas con un parámetro libre. Una cuerda por firma de espectro.
- Las 52 examinadas son todas cuerdas con un SU(5) compensado, que iban primero en la cola: la muestra no es al azar. Las que solo tienen SU(3) no están examinadas.
- «Compensada» es necesario, no suficiente: no mira las clases de Z4R ni las reglas de sector.
- La x de cada condensado extrapola la tabla de `dilaton-target.md`, con un margen de 1.
- Las pruebas del apartado 3 del encargo (top, color, neutrinos, F = 0, parejas d frente a `mass-relation`) no se han hecho: no hubo cuerda a la que hacérselas.
- Control del filtro: reproduce los 4 tripletes de carga ±1/2 y 4 antitripletes neutros de M45, y el fallo de 802 y 390.
- Control del examen: un elemento plantado aparece en los 70 casos. La versión rápida del levantamiento da la misma imagen y las mismas fases que la original en una cuerda. Desde la séptima cuerda, la segunda media vuelta solo se mira si la primera falla o viola acoplos.
- `ruff` limpio. Sin pytest ni Lean. `z4r_mothers_vacuum.py` está escrito y **no se ha ejecutado**.

## 6. Siguiente paso, si se retoma

`z4r_mothers_cheap.py` sobre las madres 2 y 3 y después `z4r_mothers_classes.py` (unos 15 s por cuerda) sobre lo que falta. Las listas están en `data/z4r_mothers.json`.

**Mapa.** M45: en reserva, con las salidas propias cerradas. Z4R exacta con un desplazamiento más: abierto. Madre 4: abierta, 0 de 52.

## 7. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10620 | numerical | At k_Y = 5/3, 359 spectra of parents 2, 3 and 4 have a hidden SU(3) or SU(5) of odd level whose matter is balanced charge by charge |
| R10621 | numerical | In M45 a massless state has half-integral charge class exactly when it lies in an odd sector of the one-sixth turn |
| R10622 | symbolic | An order-3 shift cannot by itself create or remove charges +-1/2 |
| R10623 | heuristic | The hidden SU(3) of M45 with its four flavours confines with W = 0 at the neutral vacuum, so it gives no condensate |
| R10624 | numerical | Partial class test on parent 4: 52 of 132 strings examined, none with a clean Z4R, ten undecided |
