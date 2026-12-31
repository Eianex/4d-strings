**Qué se ha construido:** la lista completa de reglas de orden 2 y 3 que impiden dar masa a los siete tripletes de M72, y un punto con D = 0 donde esa masa llega tarde (cuatro campos) y la del par u pronto (dos).
**Qué predicción cambia:** el Higgs de 124,2 GeV de M72 *deja de contar por ahora*. Pedía siete tripletes a 1,6 · 10¹⁰ GeV, y en ningún punto calculado con ellos ligeros se encuentran las tres fuerzas: el fallo mínimo es 5,65 con regla y 10 sin ella.
**Qué es nuevo y qué es comprobación:** nuevo, que hay reglas de orden 3 para los siete tripletes, que las que dejan pesar casi todo lo demás dejan siempre dos U(1) o más, y que lo que estorba son 43 parejas de carga 1/2. Comprobación: los límites del protón y la suma de las fuerzas a un lazo.

# build-m72: los siete tripletes de M72

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18031 a R18039, solo propuestas. Un autor, sin lector, nivel árbol. Viene de [build-pureworld](build-pureworld.md). La sección A se escribió y subió antes de calcular (93e2c175) y no se ha tocado.

## Para el propietario

**Paso 1. Qué hacía falta.** M72 tiene ocho partículas de color de más, por parejas. Siete deben pesar 1,6 · 10¹⁰ GeV, lo mismo que las supercompañeras. Así se encuentran las tres fuerzas. La octava debe pesar mucho más.

**Paso 2. Cómo reciben masa.** Unos campos neutros toman un valor x, medido en unidades de la cuerda. Una masa hecha con n campos vale unos 5 · 10¹⁷ GeV · xⁿ. Con todos los campos encendidos, las ocho parejas reciben masa con dos campos. *Entonces ningún x separa siete de una.*

**Paso 3. Apagar campos las separa.** He encontrado 54 campos que cancelan las fuerzas de más y dejan solo B − L. Ahí los siete tripletes esperan a cuatro campos y la octava pareja pesa con dos. Con x = 0,013 los primeros tripletes caen en 1,6 · 10¹⁰ GeV. *Hasta aquí iba bien.*

**Paso 4. Lo que lo mata.** M72 tiene además 43 parejas sin color con carga eléctrica 1/2. Con un x tan pequeño se quedan ligeras. Entonces la hipercarga crece demasiado deprisa. Las fuerzas fallan por 10 unidades de 1/α; mi margen era 0,5. Para que esas 43 no estorben, x debe rondar 0,5. Los tripletes piden 0,013. *Las dos cosas no caben con un solo tamaño.*

**Paso 5. Una regla que los proteja.** Con una regla, x podría ser grande y los tripletes seguirían ligeros. He mirado todas las reglas de orden 2 y 3:

| Orden de la regla | ¿Protege los siete? | ¿Deja pesar el resto? | Fuerzas |
|---|---|---|---|
| 2 | sí, 4 maneras | no: menos de 43 parejas pesadas | no calculado |
| 3 | sí, 252 maneras | casi: 34 a 38 de 43, y sobra una fuerza U(1) además de B − L | fallan por 5,65 o más en las calculadas |

*Las reglas existen, pero ninguna de estas basta.*

**Paso 6. El protón.** La paridad que deja B − L no basta: tres de las cuatro parejas de color tipo d son pares, como un Higgs. Cuatro choques de primer orden las unen a u y d. El otro choque que hace falta para romper el protón llega con seis campos en el punto del paso 3. Queda cerca del límite, no claramente fuera.

**Qué decide esto.** El punto de M72 ha muerto, por las fuerzas. La cuerda M72 no está excluida del todo, pero solo vive con una regla de orden mayor que no he encontrado. *Su Higgs correcto no debe presentarse como un acierto.*

## 1. Reglas (`symbolic` en las cargas, `numerical` en las listas)

**No hay regla R diagonal.** El término W lleva a la derecha la cantidad (0;1,1,1). En este punto, con giro (1,1,2)/6, esa cantidad es una suma con números enteros de los cambios de imagen. Así toda fase que respete los cambios de imagen vale 0 en W. *La idea de la sección A2 cae: solo quedan reglas de carga corrientes.* No cubro las rotaciones que mezclan las copias.

**Reglas de carga** (orden `guard`). Son los elementos de orden p de las U(1) que dejan quietos el color y la fuerza débil: 15 generadores, de los que los tripletes ven 10. Los campos encendidos son los de carga 0.

- *Orden 2:* 4 elementos protegen los siete; 128 con los generadores que ellos no ven. Ninguno permite masa a las 43 parejas.
- *Orden 3:* 252 (sin contar múltiplos); 61 236 completados. Con al menos 38 de las 43 parejas permitidas y la pareja u pesada quedan 14 499, con 4 629 conjuntos distintos. **Con D = 0 ninguno deja menos de dos U(1)** (19 dejan dos). Mi margen pedía como mucho una, B − L.
- *Orden 5:* incompleto por el reloj. *Orden 4 y mayores:* no hecho.

De los 19, 8 dan 34 parejas pesadas, 6 dan 35, 3 dan 37 y 2 dan 38. Calculé las fuerzas en ocho: seis de 34 (idénticas), una de 35 y una de 38. *Las de 37 no están hechas.* Sin mover nada salvo x, hasta 1:

| Regla | Carga 1/2 pesadas | Pareja u | Fallo mínimo |
|---|---|---|---|
| orden 3, primera | 34 de 43 | ligera | 8,39 |
| orden 3, segunda | 35 de 43 | pesada | 5,65 |
| orden 3, tercera | 38 de 43 | pesada | 6,00 |

En la segunda, incluso quitando a mano las parejas ligeras de carga 1/2 quedan 3,63: también los tripletes y dobletes están mal repartidos.

## 2. Masas (`numerical`, nivel árbol, cuentas exactas en las cargas)

Punto de 54 campos encendidos (`lazy 3 5`, `world`), D = 0, solo B − L además de nuestras fuerzas y SO(8):

| Parejas | Cuántas | Con masa hasta 1, 2, 3, 4, 5 campos | A algún orden |
|---|---|---|---|
| d de más | 4 | 0, 0, 0, 1, 1 | 4 |
| 3 con hipercarga 1/6 | 3 | 0, 0, 0, 2, 2 | 3 |
| u de más | 1 | 0, 1, 1, 1, 1 | 1 |
| H y L | 7 | 2, 2, 2, 5, 5 | 7 |
| carga 1/2 | 43 | 18, 28, 31, 33, 33 | 43 |

"A algún orden" es una condición necesaria: admite números con signo. F = 0 **no está resuelto**: hay 2 términos de tres campos y 116 de cuatro. No gasté ahí la única solución permitida, porque el punto ya fallaba por las fuerzas.

Bottom y tau reciben su choque con un campo. Con x entre 0,006 y 0,013 salen del tamaño medido: es el mismo x que piden los tripletes. *Es una coincidencia en un punto elegido y que falla, no un resultado.*

## 3. Fuerzas (`numerical`, un lazo, freno `heuristic`)

- **En el punto** (`meet`): fallo mínimo 10,1 con x = 0,1; 12,8 con x = 0,013. Sin las parejas de carga 1/2, 3,9.
- **Con un solo tamaño x, en la cuerda** (`bound`): cada pareja de carga 1/2 con su producto más corto, todos los campos encendidos, y las parejas con color o fuerza débil con masa libre. Es lo mejor que puede dar.

| x | 0,01 | 0,03 | 0,1 | 0,3 | 0,5 |
|---|---|---|---|---|---|
| fallo mínimo, con paridad | 7,2 | 5,6 | 3,9 | 2,3 | 1,6 |

Con un factor 2 por campo, el último baja a 0,55. *Hace falta x de 0,5 o más.*

- **Con dos tamaños** (`most`): de 18 a 20 campos grandes bastan para las 43 parejas, con D = 0 y solo B − L. Pero en las 11 respuestas del reloj los tripletes vuelven a tener masa con 4 a 6 campos grandes. Con x = 0,5 harían falta unos 25.

## 4. Protón (`numerical` en los choques, `heuristic` en el tamaño)

- Los tres tripletes de hipercarga 1/6 son inofensivos por su carga.
- De los cuatro de tipo d, tres son pares y uno impar en la paridad que deja B − L. Los cuatro choques u d d de primer orden llevan un triplete par.
- En el punto de 54, Q L D y u e T aparecen con seis campos. Con x = 0,008, el producto de los dos choques es unas 10⁻¹⁰ por la mezcla de las familias ligeras; el límite es 5 · 10⁻¹². Pide una mezcla de un 5 % o menos. *Dudoso, no excluido.*
- Las reglas primera y segunda prohíben u e T a todos los órdenes, pero no Q L D.

## 5. Contra los márgenes de A4

| Margen | Resultado |
|---|---|
| regla: como mucho B − L, D = 0, siete protegidos | falla en orden 2 y 3 |
| protón: dos choques por encima de 10⁻¹² en todas las paridades | no decidido, cerca del límite |
| fuerzas: menos de 0,5 | falla: 10,1 |
| masas: el que debe ser ligero con 5 campos o menos y otro pesado con más | falla: tripletes con 4, y 10 parejas de carga 1/2 con más de 5 |

**Elegidos:** los 54 campos encendidos y x. **Reproducidos:** ninguno.

## 6. Límites, errores y comprobaciones

- Un lazo por encima de m, sin umbrales de la cuerda. El tamaño ν de cada producto es una estimación.
- *Error corregido 1:* las listas rápidas perdían los productos con un solo campo neutro. Rehechos `world`, `bound`, `lazy` y `meet`. `choose` y `mass` son anteriores y solo sirvieron de guía.
- *Error corregido 2:* di por hecho que ninguna regla protegía a los siete, porque no la hallé por otra vía. La lista completa de orden 3 lo desmintió.
- *Error corregido 3:* la primera lista de campos de `guard` mezclaba dos numeraciones. Lo delataron dos recuentos de U(1) distintos (0 y 2). Tras corregir coinciden los dos: 2 y 34 parejas.
- Comprobado: listas rápidas contra lentas, 441 choques, 9 masas de cuatro campos y 3 698 parejas, iguales. `ruff` limpio. Sin pytest, Lean ni CI.
- `shield 6` se cortó antes de su última línea, la de las fuerzas sin las parejas ligeras.

Programa: [build_m72.py](../scripts/build_m72.py). Salidas: [build_m72.txt](../data/build_m72.txt).

## 7. Títulos propuestos

| ID | Título | Estado |
|---|---|---|
| R18031 | At the turn (1,1,2)/6 of the E6 point the right charge of W is a whole-number sum of picture changes: no diagonal R rule for any set of fields that are on | symbolic |
| R18032 | M72: with every neutral field on, all eight triplet pairs get a mass with two fields | numerical |
| R18033 | M72: a D-flat set of 54 fields leaves only B−L; the seven triplet pairs wait for four fields, the u pair gets its mass with two; F = 0 not solved | numerical |
| R18034 | M72: that point misses the meeting of the forces by at least 10, because of 43 pairs of charge 1/2 | numerical, one loop |
| R18035 | M72: with one size x for all values the forces miss by at least 1.6 at x = 0.5 and 7.2 at x = 0.01 (one unit of strength for each field) | numerical, one loop |
| R18036 | M72: charge rules of order 2 or 3 protect all seven triplet pairs, but those of order 3 with the u pair and 38 or more pairs of charge 1/2 heavy by the rule leave two U(1) or more at D = 0 | numerical, complete list |
| R18037 | M72: three of the four extra d pairs are even under the parity that leaves B−L, and four first-order u d d terms carry one | numerical |

## 8. Mapa y siguiente paso

| Modelo | Estado | Razón |
|---|---|---|
| M72, punto de 54 campos | muerto | fuerzas a 10; F = 0 sin resolver |
| M72, cuerda | aparcada | necesita una regla de orden 4 o mayor que proteja siete tripletes y deje pesar 43 parejas |

**Siguiente paso exacto.** Antes de otra cuerda con SO(8) pura, contar sus parejas de carga 1/2: es la cuenta barata que mata a M72. Empezar por M73. Si M73 tiene decenas, buscar en la lista de build-pure8 la que tenga menos. Volver a M72 solo para acabar el orden 5 de `guard` y hacer el 4.

## A. A mano, antes de calcular

### A1. Con productos largos

Un par recibe masa de un producto de n campos encendidos de tamaño x, en unidades de la cuerda: m ≈ M · xⁿ, con M = 5 · 10¹⁷ GeV. Para 1,6 · 10¹⁰ GeV hace falta xⁿ = 3 · 10⁻⁸:

| n | 1 | 2 | 3 | 4 | 5 | 8 |
|---|---|---|---|---|---|---|
| x | 3 · 10⁻⁸ | 0,0002 | 0,003 | 0,013 | 0,03 | 0,11 |

Los pares que sí deben pesar mucho (el par u de más y los solteros de carga 1/2) recibirían masa con uno o dos campos: con x = 0,03, de 10¹⁴ a 10¹⁶ GeV. *Un mismo x puede servir a los dos grupos solo si los siete tripletes tienen todos el mismo n.* Con n distinto en una unidad, la masa cambia un factor 10 a 300. **Es un ajuste de siete números, no una explicación.**

### A2. Con una regla

La regla buscada es una simetría R de orden finito. Cada campo lleva una fase. Los encendidos llevan fase 0. El término de masa W lleva una fase que no es 0. Entonces:

- Paso 1. Ningún producto de campos encendidos cabe en W. *F = 0 se cumple a todos los órdenes, sin resolver nada.*
- Paso 2. Un par de tripletes cuya fase total sea 0 no puede tener masa en W, a ningún orden. Solo la recibe al romperse la supersimetría.
- Paso 3. Un par cuya fase total sea la de W sí pesa en la cuerda.

Es la regla que se usa para el término μ del Higgs. Protegería a la vez tripletes, Higgs y F = 0.

**Un aviso que la idea simple olvida.** Las cargas ocultas del par no suman cero. Hacen falta otros campos encendidos para compensarlas. Entonces la masa no es m sino m · xⁿ, *menor que m*. El par escalar pesa m, pero su fermión pesa menos. Para las fuerzas eso no estorba: un triplete más ligero baja más el 1/α del color, y es lo que falta en M72 (0,55). *Puede incluso cerrar el fallo.*

**Lo que la regla debe separar:** siete tripletes y seis dobletes sin hipercarga, ligeros; el par u y los solteros cargados, pesados. Si protege también a los solteros, la hipercarga crece de más y las fuerzas no cierran.

*Estimación.* La regla existe solo si en los encendidos no cabe ningún término de W. Con 93 encendidos casi seguro que cabe. Con menos, puede existir, pero tienen que quedar solo nuestras fuerzas.

### A3. El protón

Un triplete T de hipercarga −1/3 puede unir dos quarks por un lado, y un quark y un leptón por el otro. Si hace las dos cosas con fuerza y₁ y y₂, el protón se rompe con y₁ y₂ ÷ m². El límite equivale a g² ÷ (10¹⁶ GeV)². Con m = 1,6 · 10¹⁰:

- y₁ y₂ tiene que ser menor que unos 10⁻¹².

Con choques de primer orden, y vale g: *la cuerda moriría por un factor 10¹¹.*

Los tripletes de hipercarga 1/6 llevan carga eléctrica fraccionaria. No pueden unirse a dos partículas nuestras. *Los tres son inofensivos.* El peligro está en los cuatro pares d. La paridad los separa en dos clases:

- impares, como el quark d: con B − L no unen dos quarks ni un quark y un leptón de forma peligrosa;
- pares, como un Higgs de color: *sí los unen*.

Los cuatro choques u d d de primer orden llevan u y d impares, así que alguno puede llevar un triplete par.

### A4. Márgenes, puestos ahora

- *Regla:* vale si deja solo nuestras fuerzas, SO(8) y como mucho B − L, con D = 0, y si protege los siete tripletes.
- *Protón:* M72 muere si en todas sus paridades un triplete par que deba ser ligero tiene los dos choques permitidos con tamaño por encima de 10⁻¹².
- *Fuerzas:* menos de 0,5 sin mover nada.
- *Masas:* si no hay regla, muere si algún par que debe ser ligero recibe masa con cinco campos o menos y otro que debe ser pesado pide más campos que él.
