# NOSUSY-CLASS: masas para todos los quarks y estabilidad no se excluyen, pero caben juntas en una sola cuerda, y esa rompe el color

> **Nota (integración 48, 29 de diciembre de 2026).** **Corregido (R9886):** la paridad de las mitades es exacta en teoría de perturbaciones. Los instantones la respetan solo si el número de modos cero en una mitad es par, y es impar en 1800 de las 5509 cuerdas. Ninguna decisión cambia. Las masas a un lazo de (9,13,105,1,22), y que su vacío rompe el color, están confirmadas con un segundo código (R9880, R9885).

> **Nota (integración 47, 28 de diciembre de 2026).** Registrado como R9820 a R9833. Repetidas las 9 pruebas dirigidas y los recuentos de las tablas sobre los datos guardados (664, 495; 24, 10, 2 y 1): coinciden. **Precisado al integrar (R9823):** «la mitad con los quarks lleva también leptones» pide un número impar de familias de quarks y un número par de dobletes **más tripletes** extra. **Bajado** R9828 a *heuristic*. En C el freno de las raíces importa mucho: contando solo cargas el mayor campo valdría 1,5 M_s, y con todo vale 0,62. Ese aviso afecta a los tamaños de R9588, que solo cuentan cargas. **No repetido:** el barrido (38 min) ni los vacíos. «Ninguna cuerda pasa todo» vale para dos retículos de los 31 de la clase.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R9820 a R9833. Continúa [nosusy-nine.md](nosusy-nine.md). Un autor, sin revisar.

**Resultado.** No hay teorema de exclusión. De 5509 cuerdas con tres familias, 495 permiten masa a todos los quarks y leptones cargados. De esas 495, **una** es estable a un lazo: (9, 13, 105, 1, 22), la cuerda C de `nosusy-htypes`. Su vacío rompe el color y el electromagnetismo, así que no es nuestro universo. La obstrucción de los quarks es exacta: es una simetría de gauge que ningún escalar ligero puede romper. Y esa misma propiedad es la que asegura que la energía de árbol nunca sea negativa. Para quitar una hay que renunciar a la garantía de la otra, y eso solo se hace cambiando el lado derecho de h.

**Palabras.** Todas las cuerdas tienen D = 4, un giro derecho de orden 3 y ninguna supersimetría. *h* es el elemento que quita la supersimetría: cambia el signo de los fermiones y desplaza las cargas izquierdas. Las *mitades* son los estados sin girar por h (mitad 0) y girados por h (mitad 1). El *conteo* es el número neto de fermiones izquierdos de cada color y carga eléctrica en una mitad. *Conteo cero*: cero para los quarks de 2/3, los de −1/3 y los leptones cargados. *Pendiente*: masa² media a un lazo a lo largo de una dirección que el árbol no frena, en unidades de g²M_s²/(96π²). *Estable*: ninguna pendiente negativa. M_s es la escala de cuerda.

## Impuesto, deducido y contraejemplo

| Qué | Impuesto o deducido | Contraejemplo que lo tumbaría | ¿Buscado? |
|---|---|---|---|
| D = 4, giro (⅓, ⅓, ⅓) solo derecho, h de orden 2, punto E₆ del toro | Impuesto | — | — |
| SU(3) × SU(2) × U(1), tres familias netas, k_Y ≤ 17/3, fraccionarias atadas o ausentes | Impuesto, es el filtro de la lista | — | — |
| La paridad de las mitades es una simetría de gauge intacta en todo vacío hecho con escalares sin masa | Deducido, simbólico; vale para todo retículo de la clase | Un escalar sin masa girado por h | Sí: 5509 cuerdas, ninguno |
| Los números netos de cada mitad son múltiplos de 3 | Deducido, simbólico | Un neto que no lo sea | Sí: 35 798 soluciones, ninguno |
| Con conteo cero, la mitad que lleva los quarks lleva también leptones, salvo dobletes extra en número impar | Deducido, simbólico | Quarks solos en una mitad | Sí: 0 en 495 cuerdas |
| Masas para todos y estabilidad se excluyen | **Falso** | Una cuerda con las dos cosas | Sí: C |
| Ninguna cuerda de la lista tiene conteo cero, estabilidad y además color y electromagnetismo intactos | Deducido, numérico, un lazo | Una que las tenga | Sí: lista completa de N(E₆⁴) − A₂ y de E₈ × E₈ × E₆ |
| Ningún cambio del lado izquierdo de h quita la paridad | Deducido, simbólico | Un escalar impar sin masa con h derecho puro | Es demostración |

## 1. El conteo, revisado

**Por qué es exacto.** Sea ξ un vector del retículo izquierdo L con ξ·δ semientero, donde δ es el desplazamiento de h. Existe siempre: si no, δ estaría en el dual de L y h sería trivial en la izquierda. Tomo η = 3ξ. Para un estado de carga p, el número e(p·η) vale +1 en la mitad 0 y −1 en la mitad 1. Las tres piezas de p dan entero, entero y a/2. *Simbólico; comprobado en las 5509 cuerdas.*

Tres consecuencias, que responden a la pregunta de la revisión:

- **¿Es h una simetría de gauge?** La paridad de las mitades, sí: es una rotación del propio grupo de gauge. Los instantones y la gravedad no la rompen.
- **¿La rompen los campos girados?** Los escalares girados por el orden 3 son de la mitad 0 y no la tocan. Los únicos impares son los girados por h. El más ligero tiene masa² = ⅔ M_s² a nivel árbol. A un lazo la corrección es unas mil veces menor por unidad, y en C la más negativa es −31 unidades frente a 632/g² que harían falta. No se encienden cerca del punto.
- **¿Qué pasaría si se encendieran?** Haría falta un campo de tamaño M_s, fuera de este cálculo. No vuelve la supersimetría: no hay ningún gravitino sin masa que recuperar. *Argumento físico.*

La salida que queda es un condensado de una fuerza oculta fuerte que una un fermión de cada mitad. Da masas del orden de Λ³/M_s², inútiles para quarks (`nosusy-nine`).

**De tres en tres.** Cada materia quiral viene en tres copias, y las tres caen en la misma mitad. Los gauginos no cuentan, porque traen su contrario. Así, cada especie se reparte entre las mitades en bloques de tres familias: nunca 2 + 1.

**Quarks y leptones, atados por una anomalía.** La suma de los índices de los fermiones de una mitad tiene la misma paridad para **todas** las fuerzas simples. Es la anomalía de la simetría de las mitades, y a nivel 1 es universal. *Simbólico; 5509 de 5509.* Con conteo cero queda

    q + l + (dobletes extra) + (tripletes extra) = par

con q y l el número neto de familias de quarks y de leptones en una mitad. Se cumple en las 2359 soluciones con conteo cero (cuerda e hipercarga). La única cuerda con q + l impar tiene dobletes extra impares. Lectura: si en una mitad hay tres familias de quarks y ningún doblete extra suelto, tiene que haber también leptones. Entonces la paridad **no puede proteger al protón** en esas cuerdas. Es una relación entre masas y protón que no buscaba. La encontré después, no estaba reservada.

## 2. Qué cuerdas dan conteo cero

| condición, lista N(E₆⁴) − A₂ | cuerdas |
|---|---:|
| con SU(3) × SU(2) × U(1) | 15 906 |
| índice 3 en los quarks (3, 2) | 11 137 |
| tres familias y sin taquión | 5509 |
| conteo cero de quarks | 664 |
| conteo cero de leptones cargados | 1714 |
| **los dos, con la misma hipercarga** | **495** |
| y también cero en las cargas fraccionarias | 471 |

En E₈ × E₈ × E₆ hay 204 cuerdas con índice 3 y ninguna con tres familias. El conteo no llega a plantearse.

Reparto en la mitad 0, en número neto de familias; una cuerda puede aparecer en varias filas:

| quarks, leptones | cuerdas |
|---|---:|
| 3, 3 o 0, 0: todo junto | 389 |
| 3 o 0 quarks, y leptones de más compensados en la otra mitad | 349 |
| 6 o −3 quarks | 6 |

k_Y más frecuentes: 17/3 sin fraccionarias, 14/3 con un SU(2) oculto y 11/3 con SU(2)² o SU(4). 5/3 no aparece entre las ocho primeras ni en las estables.

**Otros retículos: no cerrado.** La clase tiene 31 retículos. Cada cuerda tiene cuatro madres, y las cuatro son equivalentes: son las cuatro direcciones del plano afín de nueve puntos. Por eso esta lista contiene toda cuerda con **alguna** madre N(E₆⁴) − A₂. En las 495 aparecen 19 retículos distintos como madres. Las cuerdas sin ninguna madre E₆⁴ quedan fuera. No las listé: sería otro censo. Lo que sí vale para los 31 es la sección 1.

## 3. Con estabilidad

Masas exactas a un lazo (`higgs_zero_counting.json`).

| | conteo cero en todo | solo en quarks | resto, una de cada nueve |
|---|---:|---:|---:|
| cuerdas | 495 | 169 | 539 |
| ninguna pendiente negativa en una clase | 24 | 14 | 105 |
| hasta dos | 10 | 6 | 67 |
| hasta tres | 2 | 3 | 44 |
| **en las cuatro** | **1** | **3** | 18 |
| factores activos por cuerda | 5,4 | 4,0 | 3,9 |

Un *factor activo* es una fuerza de una madre con tres escalares cuyas cargas suman cero. En la lista entera son estables 193 de 5509, el 3,5 %. Con esa proporción esperaría 17 entre las 495, y hay una. La razón es la misma de `nosusy-htypes`: el contenido que permite masas tiene más direcciones por las que caer, y cada factor activo sale negativo más o menos la mitad de las veces. *Es una explicación estadística, no un teorema.* La hipótesis H3, que se pudiera señalar un tipo de h culpable, no la he demostrado, y C la tumba en su forma fuerte.

### Las tres mejores

**1. C = (9, 13, 105, 1, 22).** Pendiente mínima +10,2. k_Y = 34/15, grupo oculto SU(2) × SU(5).

- Las tres familias están enteras en una mitad. Quedan 54 fermiones fraccionarios sin pareja en su mitad: solo el grupo oculto podría atarlos.
- Se encienden 26 pesos, el mayor con 0,62 M_s.
- **El color se rompe del todo y el electromagnetismo también.** Queda SU(4) × SU(2)² × U(1)², y ese SU(4) sale de un SU(5) oculto, no del color.
- Ganan masa 168 de 528 fermiones.
- Es un mínimo: ningún valor propio negativo, y el mismo valor en cuatro arranques. Pero no alcanza la cota inferior, así que no puedo asegurar que sea el más bajo.

**2. (13, 24, 137, 0, 23).** Sube en una, dos y tres clases. Con las cuatro cae, por muy poco: −0,244.

- La dirección que cae usa un campo de cada clase, y su energía cuártica es cero. Solo la frena el acoplo W = a b c x, que no he calculado.
- Con un tamaño común para los 168 acoplos permitidos, el mínimo sale igual para κ²g² de 0,1 a 1: 30 pesos encendidos, el mayor con 0,58 M_s, y **color, fuerza débil y electromagnetismo rotos**. *Heurístico.*

**3. (23, 123, 123, 3, 23).** Conteo cero de quarks, pero quedan al menos seis leptones cargados sin masa. Pendiente +7,0 y k_Y = 13/3. Alcanza la cota inferior, luego es el mínimo global. Es la única de las cinco que **conserva el color**: rompe la fuerza débil, como debe, pero también el electromagnetismo.

Las otras dos estables con conteo cero de quarks, (23, 23, 26, 8, 11) y (24, 44, 136, 5, 1), rompen el color y el electromagnetismo.

**Enunciado final de la lista.** *Conteo cero, estabilidad, color y electromagnetismo intactos: ninguna cuerda.* Números en cada paso: 495, 1, 0.

## 4. Qué hipótesis soltar

**El argumento.** Mira solo el lado derecho de h.

1. Si h actúa a la derecha como el signo de los fermiones, sin más, los sectores girados por h tienen energías −½, ⅙ y ⅙. Ninguna es cero, así que no hay escalares impares sin masa. Eso no depende de lo que h haga a la izquierda.
2. Por tanto **no sirven**: intercambiar factores izquierdos, un giro izquierdo dentro de h, ni bajar el rango. Pueden cambiar los números, pero la paridad sigue siendo exacta.
3. Subir h a orden 4 no basta por sí solo: en 24 de las 132 elecciones derechas sigue sin haber escalares impares sin masa, por ejemplo media vuelta de un solo plano o de los tres. En las otras 108 sí los hay, y ninguna baja de riesgo: la peor energía derecha va de −⅙ a −⅓.
4. **Con orden 2 solo hay otra opción a la derecha: media vuelta en dos planos**, con el signo que no comparte supersimetría con el giro de orden 3. Es una lista completa de ángulos múltiplos de 1/12. Hay una elección por cada pareja de planos.

*Simbólico, enumeración exacta (`nosusy_class_right.py`).*

**Qué da esa opción.**

| | h = signo de los fermiones | h = media vuelta de dos planos |
|---|---|---|
| escalares impares sin masa | nunca | sí; el sector de h conserva una supersimetría distinta |
| peor energía derecha | −½ | −⅙ |
| copias de la materia girada | 3 | **2 + 1**, y 1 en los sectores mezclados |
| existe en el punto E₆ | sí | sí: conmuta con el giro, y los recuentos de puntos fijos son enteros |
| energía de árbol nunca negativa | garantizada (R9606) | **no garantizada** |

El 2 + 1 es el reparto que mejor encaja con el top separado (`copies-masses`). No lo busqué; sale de la aritmética.

**El precio.** «Ningún escalar impar sin masa» implica a la vez que los quarks quedan contados por mitades y que la energía de árbol es la de una cuerda supersimétrica. Soltar la primera suelta la segunda. En el giro (¼, ¼, ½), con escalares impares, cayeron ya a nivel árbol 40 de 40 en un punto. Intenté decidir por cargas derechas si aquí hay términos cúbicos. Mi criterio es demasiado ancho: también los permite en el control supersimétrico, donde no los hay. **No está decidido.**

**Lo que ningún cambio de h arregla.** El conteo es necesario, no suficiente. Con todo fijado a un lazo, lo que se enciende vale décimas de M_s. Un Higgs a 10⁻¹⁶ M_s no sale de aquí, con conteo cero o sin él (R9706).

## 5. Observables reservados: resultado

| Reservado | Resultado |
|---|---|
| 1. ¿Paridad en el grupo de gauge? | Sí, 5509 de 5509 |
| 2. Cuántas con conteo cero | 664 quarks, 1714 leptones, 495 los dos |
| 3. Reparto k | 0 y 3 casi siempre; 6 y −3 en seis filas |
| 4. Tipos de h y k_Y | k_Y en la sección 2. De los tipos solo tabulé los factores activos: A₅ negativo el 83 % de las veces, D₅ el 14 % |
| 5. Pendientes | 24, 10, 2 y 1 |
| 6. E₈ × E₈ × E₆ | Ninguna con tres familias |
| 7. Cuántos retículos lo admiten | 19 como madres en las 495. La cuenta sobre los 31 no está hecha |

| Hipótesis | Resultado |
|---|---|
| H1: la paridad es de gauge en toda la clase | Aguanta, demostrada |
| H2: ninguna con conteo cero es estable | **Cae**: C |
| H3: hay un tipo de h culpable | **Cae** en su forma fuerte: C no tiene ninguna pendiente negativa |
| H4: el reparto es siempre 3 + 0 | **Cae**: también 6 y −3. Lo que aguanta es «de tres en tres» |
| H5: igual en los demás retículos | Sin comprobar |

**Números elegidos frente a reproducidos.** Elegidos: ninguno en las listas; κ en la heurística de la segunda cuerda. Reproducidos: ninguno.

## 6. Correcciones a informes anteriores

- **`nosusy-nine`, conteo.** Decía que de las 193 estables ninguna tiene los dos conteos a cero. **C los tiene.** Aquel guion sumaba las cargas fraccionarias a los leptones cargados. Lo de «cuatro con conteo cero de quarks» se confirma.
- **`nosusy-nine`, masas de fermiones.** A los acoplos fermión-fermión-escalar les faltaba un signo que depende de la carga total. Lo delató la invariancia gauge con campos al azar. Corregido en `nosusy_nine_matter.py`. Los nueve recuentos, 0, 16, 36, 116, 28, 66, 62, 0 y 30, no cambian. Cambian 10 valores de masa² de (17, 23, 125, 2, 19), hasta un 12 %; regeneré `nosusy_nine_matter.json`.

## 7. Comprobaciones

- La búsqueda rehecha reproduce 11 137 cuerdas con índice 3 y 3343 de cargas enteras (R9205).
- Los acoplos son covariantes bajo los 76 generadores de C, en las dos mitades y las cuatro clases.
- El álgebra que queda en cada vacío se cierra (1e-14) y deja invariantes los campos y las masas.
- `nosusy_class_test.py`: 9 pruebas pasan. `nosusy_nine_test.py`: 6 pasan. `ruff` limpio. No he lanzado pytest completo ni Lean.

## 8. Límites

- Un lazo, dilatón suelto. La lista usa k_Y ≤ 17/3 y un solo punto del toro.
- La exclusión final es una lista de dos retículos, no un teorema de clase.
- El conteo cero dice que la masa no está prohibida por las mitades. Otras cargas U(1) sin romper pueden prohibirla.
- La cuerda C puede tener otro mínimo más bajo.
- La sección 4 mira qué permite el lado derecho. No he construido ninguna cuerda con la media vuelta de dos planos.
- La universalidad de anomalías discretas a nivel 1 es un hecho conocido en general; no he abierto referencias y no afirmo novedad.

## 9. Registro propuesto (títulos en inglés)

| ID | Título | Estado |
|---|---|---|
| R9820 | The parity of the halves is a gauge transformation e(p.3 xi) in every string of the class and no massless scalar breaks it, so the index of quarks and leptons in each half is exact, also non-perturbatively unless a condensate joins the halves | symbolic |
| R9821 | Net numbers in each half are multiples of three for every species | symbolic |
| R9822 | The Z2 anomaly of the halves is the same for every simple gauge factor at level 1 | symbolic, checked in 5509 strings |
| R9823 | If all quarks and charged leptons can pair, a half with net quark families and no odd extra doublets also holds net lepton families, so this parity cannot forbid proton decay by itself | symbolic, checked in 495 strings |
| R9824 | On N(E6^4) minus A2, 664 of 5509 three-family strings have zero quark index, 1714 zero charged-lepton index and 495 both | numerical |
| R9825 | Of these 495 strings 24, 10, 2 and 1 have no negative one-loop slope on up to one, two, three and four classes | numerical |
| R9826 | Masses for all quarks and charged leptons and one-loop stability do not exclude each other: string (9,13,105,1,22) has both; corrects the count in nosusy-nine | numerical |
| R9827 | The vacuum of (9,13,105,1,22) leaves SU(4) x SU(2)^2 x U(1)^2 and breaks colour and electromagnetism | numerical |
| R9828 | String (13,24,137,0,23) falls only along a four-class direction with slope -0.244; with a common quartic superpotential coupling its minimum breaks colour | numerical (slope), heuristic (minimum) |
| R9829 | On the two lattices listed no string has zero index, no negative slope and unbroken colour and electromagnetism | numerical |
| R9830 | If h acts on the right only as (-1)^F no massless scalar is odd, whatever h does on the left | symbolic |
| R9831 | With the right turn (1/3,1/3,1/3) the only other right action of order 2 without supersymmetry is a half turn of two planes; it allows massless odd scalars and lowers the worst right energy from -1/2 to -1/6 | symbolic |
| R9832 | That half turn exists in W(E6), commutes with the turn and splits the three twisted copies into 2 + 1 | symbolic |
| R9833 | Sign correction of the fermion couplings of nosusy-nine: the nine counts of massive fermions stay, ten masses squared of one string change by up to 12 percent | numerical |

R9834 a R9839 quedan libres. Dependencias: R9820 usa R9206; R9825 usa R9484 y R9706; R9830 usa R9606.

## 10. Estado para el mapa

- Clase «giro (⅓)³, h = signo de los fermiones»: **en reserva**. Masas y estabilidad caben juntas una vez, con el color roto; faltan los retículos sin madre E₆⁴.
- C = (9, 13, 105, 1, 22): **descartado** como nuestro universo; su vacío rompe el color.
- (13, 24, 137, 0, 23): **apartado**; cae con −0,244 y su mínimo probable rompe el color.
- (23, 123, 123, 3, 23): **apartado**; mínimo global con color, sin electromagnetismo y con seis leptones sin masa.
- Clase «giro (⅓)³, h = media vuelta de dos planos»: **abierto**. Sin construir.

## 11. Siguiente paso exacto

Construir **una** cuerda con giro derecho de orden 6, ángulos (⅚, ⅚, ⅓) y el signo sin supersimetría, en el punto E₆ y con un desplazamiento izquierdo de orden 6. Antes de mirar el contenido, calcular los acoplos cúbicos entre dos escalares impares y uno par, con los estados de los tres puntos fijos. Si esos cúbicos no se anulan nunca, la opción cae a nivel árbol y la clase entera sin supersimetría con este giro queda cerrada para quarks con masa y vacío cercano.

## 12. Archivos

Guiones en `agents/opus-5.5-high/scripts/`: `nosusy_class_count.py`, `_slopes`, `_vacuum`, `_group`, `_quad`, `_anomaly`, `_right`, `_cubic`, `_test`. Datos en `agents/opus-5.5-high/data/`: `nosusy_class_strings.json` (las 664), `_vacua`, `_anomaly`.

```
python nosusy_e6_list.py scan LIST.json
python nosusy_confine_scan.py E6E6E6A2A2 LIST.json SCAN.json        # 38 min
python nosusy_class_count.py E6E6E6A2A2 SCAN.json COUNT.json        # 4 min
python nosusy_class_slopes.py E6E6E6A2A2 COUNT.json OUT.json quarks # 3 min
python nosusy_class_anomaly.py E6E6E6A2A2 COUNT.json OUT.json
python nosusy_class_vacuum.py 9,13,105,1,22 OUT.json
python nosusy_class_quad.py SCAN.json
python nosusy_class_right.py
```

## Declaración previa (escrita antes de calcular, copia literal; commit 0f37bc5c)

Ya conocido, y por tanto no reservado: los nueve vacíos tienen conteo distinto de cero; de las 193 estables con tres familias, cuatro tienen conteo cero de quarks y ninguna los dos; 0 de 211 cuerdas de cargas enteras con contenido limpio son estables.

Conteo: en cada mitad, número neto de fermiones izquierdos de cada color y carga eléctrica. «Cero» quiere decir cero para (3, 2/3), (3, −1/3) y (1, 1) a la vez. Los exóticos con carga fraccionaria se cuentan aparte.

### Observables reservados

1. La paridad de las mitades: ¿es un elemento del grupo de gauge, y lo deja intacto todo escalar sin masa, en todas las cuerdas?
2. Cuántas cuerdas de la lista E₆⁴ con tres familias tienen conteo cero de quarks, de leptones cargados y de los dos.
3. Cómo se reparten las familias en ellas: k en una mitad y 3 − k en la otra; qué k aparecen.
4. Tipo de h en las cuatro madres de las cuerdas con conteo cero, y su k_Y.
5. Pendientes: cuántas pasan una, dos o tres y cuatro clases; la peor pendiente de cada una.
6. Lo mismo en E₈ × E₈ × E₆.
7. Cuántos retículos de la clase admiten un punto con el grupo del Modelo Estándar, índice 3 y conteo cero, y con qué tipos de h.

### Hipótesis que se pueden tumbar

- H1. La paridad de las mitades está en el grupo de gauge en toda la clase. Falsador: una cuerda donde ningún vector del retículo la reproduzca.
- H2. En E₆⁴ ninguna cuerda con los dos conteos a cero tiene todas las direcciones planas hacia arriba. Falsador: una.
- H3. La exclusión no es solo estadística: toda cuerda con conteo cero tiene activa alguna dirección con pendiente negativa que se puede señalar por tipo de h. Falsador: una con conteo cero y tipos de h todos positivos.
- H4. El reparto es siempre 3 + 0. Falsador: un k distinto de 0 y 3.
- H5. Lo que pase en E₆⁴ pasa en los demás retículos. Falsador: un retículo con conteo cero y pendientes positivas.
