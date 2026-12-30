**Decisión en 4D que cambia: M56 sigue siendo la cuerda de trabajo de la versión B, con la supersimetría a 10⁷–10⁹ GeV y no a 10¹⁰. Fuerzas, protón, D = 0 y F = 0 hasta cuatro campos caben en un mismo juego de valores. Los 12 juegos guardados no sirven para las fuerzas. La hija 110 queda de reserva fuerte.**

# core-m56: ¿puede M56 ser nuestro mundo en un solo sitio a la vez?

> **Nota del 30 de diciembre de 2026, integración 78.** **CORRECCIÓN** (`core-forces56`, `core-baryon60`): los errores 0, 0 y 0,32 exigen masas libres hasta m_S (R12582). El equilibrio sigue en pie.

> **Nota del 30 de diciembre de 2026, integración 75.** El «margen de 3» de aquí es 3 hacia arriba y sin límite hacia abajo, hasta m_S. Con las masas del punto de 28 valores y un margen de 3 en los dos sentidos las fuerzas no se juntan (R12407, R12408). El juego de 27 valores no se ha rehecho con esa regla.

> **Nota del 30 de diciembre de 2026, integración 74.** Con los coeficientes calculados el juego de 27 valores sigue resolviendo D = 0 y F = 0 hasta cuatro campos (R12086). Casi todos los productos sueltos de seis campos que aquí se contaban por cargas son cero, entre ellos el del campo 93 (R12085); los «ninguno, demostrado» que dependían de esa cuenta no valen. Quedan cuatro que no lo son, en las ecuaciones de 216, 217, 267 y 268. El punto de 28 valores de `core-point56` no tiene ninguno (R12088).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-56. IDs R11800 a R11816, solo propuestas. Rama `opus-5.5-high/core-m56`. Un autor, un programa, sin revisar, a nivel árbol y con supersimetría. Programa: [core_m56.py](../scripts/core_m56.py). Salidas: [core_m56.txt](../data/core_m56.txt) y [core_m56.json](../data/core_m56.json).

## 1. En una página

**El problema.** M56 es la cuerda que deja el paso 3 en la versión B, con una operación 2 × 3. Trae cientos de campos de más. Para que se parezca a nuestro mundo hay que encender algunos escalares neutros, es decir, darles un valor en el vacío, como hace el Higgs. Con esos mismos valores tienen que salir bien cuatro cosas a la vez. Hasta ahora se habían mirado por separado.

**La cuenta, por pasos.**

1. **Reposo de las cargas (D = 0).** Las cargas de los valores encendidos se equilibran.
2. **Reposo de las interacciones (F = 0).** Cada ecuación es una suma de productos de valores que debe dar cero. Un producto solo no puede cancelarse con nada, así que hacen falta al menos dos.
3. **Las fuerzas se juntan.** Las parejas de más pesan lo que pesa su producto de valores. Con tres valores pesan menos que con uno. Esas masas cambian cómo corren las tres fuerzas. Pedimos que 1/α coincida a la escala de la cuerda con error menor que 0,5.
4. **El protón vive.** Los mismos valores y masas dan los productos que lo destruyen.

**Qué sale.**

- Las 192 paridades buenas son **un solo caso**: las simetrías ocultas llevan unas a otras. No hay 192 mundos que probar.
- Si las masas usan solo productos de hasta 5 valores, **no hay ningún juego**, ni a 10⁹ ni a 10¹⁰ GeV. Está demostrado por el programa para las intensidades probadas.
- Con productos más largos **sí hay un juego**, de 27 valores. Todas las parejas de más tienen masa y el protón aguanta.
- En ese juego, F = 0 hasta cuatro campos se resuelve a la vez que D = 0. Entonces las fuerzas se juntan con error 0 a 10⁷ y 10⁸ GeV, 0,32 a 10⁹ y **0,84 a 10¹⁰**. Este último no pasa.
- **Lo primero que falla** es F = 0 con seis campos: varias ecuaciones tienen un único producto de cinco valores.

**Qué frena.** No es el tercer par de quarks d, como se había escrito. Son las 25 parejas de carga eléctrica ±1/2. No sienten el color ni la fuerza débil, pero sí la hipercarga, y si son ligeras la desvían. Para darles masa hay que encender muchos valores. Cuantos más se encienden, más ecuaciones F quedan con un producto solo. Ese es el tira y afloja de M56.

**Qué añade a la ley 26 → 10 → 4.** Nada a la ley en sí. Dice que la cuerda que deja el paso 3 pasa junta cuatro pruebas de nuestro mundo, dentro de un orden limitado, y señala el punto exacto donde deja de pasar.

## 2. Qué se calcula y qué se supone

**Convenio de tamaños, uno solo en todo el informe.** Un término con n valores pesa |v| · g · (0,317 g)ⁿ⁻¹ · √(X₁ X₂ … Xₙ), con |v| = 1,94·10¹⁷ · g · √X GeV. X mide el tamaño de cada valor al cuadrado, de 0,01 a 6. X = 6 es un valor del tamaño de la escala de la cuerda. El coeficiente del término se toma igual a 1.

| Se calcula | Se supone |
|---|---|
| Campos, cargas y reglas de selección de M56 y de la 110 | Los coeficientes de las interacciones valen 1 |
| D = 0 para todo el grupo | Una masa puede ser hasta 3 veces mayor que el convenio, o menor |
| Qué productos existen, hasta el orden que se indica | Gauginos y higgsinos a 3 TeV |
| Corrida de las fuerzas a un lazo, sin umbrales de la cuerda | Un Higgs ligero afinado a mano |
| Soluciones de F hasta cuatro campos, con esos coeficientes | m_S y la intensidad 1/α se eligen |

El convenio corrige el de core-forces, que tomaba 10¹⁷ · 0,56ⁿ GeV y un tope de orden 5 para las parejas sin término.

## 3. Punto 1: la prueba barata, y hasta dónde es completa

**Paso 1, contar los casos.** De 256 paridades distintas, 192 son buenas (recuento repetido). Las reflexiones del grupo oculto las agrupan en 5 clases, de 12, 48, 72, 48 y 12. Con el SO(8) entero queda un único problema: 50 campos neutros con 40 cargas distintas.

**Paso 2, encenderlo todo.** Con los 50 campos a X = 1, el error es 0,28 a 10⁹, 0,57 a 10¹⁰ y 1,5 a 10¹¹ GeV. Con X = 6 es 0. Esto es una cota: ningún juego tiene más parejas pesadas.

**Paso 3, pedir también D = 0 y F = 0.** Un programa entero decide todo junto. Da un juego o la demostración de que no lo hay.

| Condiciones | m_S (GeV) | 1/α probadas | Resultado |
|---|---|---|---|
| F a 4 campos, masas hasta 5 valores | 10¹⁰ | 18 a 24 | ninguno, demostrado |
| Lo mismo, masas hasta 6 valores | 10¹⁰ | 20, 21, 22 | ninguno, demostrado |
| F solo a 3 campos, masas hasta 5 | 10¹⁰ | 20, 21, 22 | ninguno, demostrado |
| F a 4 campos, masas hasta 5 | 10⁹ | 19, 20, 21 | ninguno, demostrado |
| Versión amplia, 5 clases, SO(8) puede romperse | 10¹⁰ | 20 a 23 | ninguno, demostrado |
| Paridad de orden cuatro (sección 6) | 10¹⁰ | 20 a 23 | ninguno, demostrado |
| Sin pedir F | 10¹⁰ | 21 | hay juego |

*Alcance.* «Demostrado» quiere decir que el programa entero cerró el caso con aritmética de coma flotante, para esos valores de 1/α y con las parejas sin término puestas en m_S. No es una prueba formal. Con masas de 7 valores o más la búsqueda no es completa: encuentra juegos, no los agota.

## 4. Punto 2: fuerzas y protón con las mismas masas

### 4.1 El mejor juego

Tiene 27 valores, con 14 tamaños libres tras D = 0. Los números están en el JSON.

| m_S (GeV) | Error, solo D = 0 | Error, D = 0 y F = 0 a 4 campos | 1/α |
|---|---|---|---|
| 10⁷ | 0,00 | 0,00 | 15 |
| 10⁸ | 0,00 | 0,00 | 17,5 |
| 10⁹ | 0,00 | 0,32 | 19 a 19,5 |
| 10¹⁰ | 0,46 | **0,84, falla** | 21 a 21,5 |

El margen importa. Sin el factor 3 por masa, la primera columna da 0,43 a 10⁸ y 0,85 a 10⁹.

**Las parejas de más.** Todas tienen masa.

- Quarks d de más: dos parejas a 2,9·10¹⁷ GeV y una a 4·10¹⁵, con 8 valores.
- Pareja de color con carga 1/6: 2,3·10¹⁵ GeV, con 6 valores.
- Cargas ±1/2: de 1 a 11 valores. La más ligera es un doblete a 4·10¹⁴ GeV.

**El protón.**

- *Intercambio de quarks d de más:* cero exacto. La paridad los hace impares y nunca se acoplan de uno en uno a la materia ordinaria.
- *QQQL directo:* no aparece hasta 6 valores.
- *uude directo:* no aparece hasta 9 valores.
- *Límite:* pide m_S ≥ 3,2·10⁶ GeV con gauginos a 3 TeV, o 2,2·10⁶ con los tamaños que resuelven F. Si los gauginos pesan m_S, sube a unos 3–5·10⁹.

Las cuatro cosas caben juntas entre 10⁷ y 10⁹ GeV. A 10⁸ sale 1/α = 17,5, dentro de la zona que da [core-hidden56](core-hidden56.md) para el SO(8): m_S de 10⁷ a 4·10⁸ y 1/α de 17,5 a 18,5.

### 4.2 Los 12 juegos guardados: no pasan las fuerzas

Con las masas de verdad, el error va de 6,5 a 26 en las cuatro escalas, para 1/α ≥ 14. En 11 de los 12 quedan entre 1 y 21 entradas de carga ±1/2 sin ningún término hasta 24 valores. core-forces les había puesto un tope de orden 5, como si lo tuvieran.

| Juego (desde 0) | Entradas de carga ±1/2 sin término hasta 24 valores | Error a 10¹⁰ GeV | La más ligera con término de hasta 8 valores (GeV) |
|---|---|---|---|
| 0 | 18 | 12,5 | 1,2·10¹² |
| 1 | 8 | 7,5 | 3,9·10⁷ |
| 2 | 5 | 8,8 | 3,7·10¹² |
| 3 | 7 | 7,0 | 2,2·10¹¹ |
| 4 | 8 | 6,5 | 5,4·10¹⁰ |
| 5 | 13 | 7,3 | 1,6·10¹⁴ |
| 6 | 14 | 7,7 | 8,8·10¹² |
| 7 | 0 | 9,0 | 5,5·10¹² |
| 8 | 4 | 8,7 | 8,5·10¹² |
| 9 | 7 | 9,1 | 7,6·10¹¹ |
| 10 | 21 | 11,2 | 1,1·10¹⁴ |
| 11 | 1 | 9,3 | 5,5·10¹³ |

En el JSON están los órdenes, componente a componente, de las que no sienten ninguna fuerza oculta no abeliana. Son de 16 a 21 entradas por juego. El protón sí aguanta en los 12: el intercambio es cero y QQQL pide m_S entre 3,7·10⁵ y 2,8·10⁶ GeV. Eso incluye la zona de core-hidden56.

### 4.3 El juego 5, el mejor de core-charm56

Con la pareja de Higgs 60 y 18, el protón pasa y las fuerzas no.

| m_S (GeV) | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ |
|---|---|---|---|---|
| Error de las fuerzas | 10,6 | 9,0 | 7,4 | 7,1 |

- *Protón:* intercambio cero. QQQL sale a 6 valores y pide m_S ≥ 2,1·10⁶ GeV.
- *Por qué fallan las fuerzas:* una pareja de quarks d, la de color con carga 1/6, dos parejas de dobletes y varias de carga ±1/2 no tienen masa hasta 30 valores.
- *F = 0:* hay productos solos a 5 valores (campo 192), 6 (104, 258, 285) y 9 (122, 126).

El juego que da bien las familias y el que da bien las fuerzas son **distintos**. Juntarlos queda por hacer.

## 5. Punto 3: ¿hay una simetría que haga F = 0 a todos los órdenes?

Una simetría podría prohibir de golpe todos los productos malos. Se han contado todas las de orden 2 y 3.

- **Orden 2:** ninguna. La energía de interacción W nunca cambia de signo.
- **Orden 3, 50 campos:** 14 759 juegos con D = 0 y solo nuestras fuerzas sobre la materia. En ellos W = 0 a todos los órdenes. Pero todos dejan al menos dos parejas de más sin masa para siempre.
- **Orden 3 con la paridad de la sección 6, 56 campos:** 49 220 juegos. Solo 4 dejan masa a todas las parejas. En esos 4 quedan 14 u 11 ecuaciones F de otros campos, frente a 11 o 10 tamaños libres, y algunas tienen un producto solo de dos valores. No hay solución.

La misma regla que protege F = 0 prohíbe las masas. No se ha mirado orden 9 ni mayor, ni si la cuerda respeta esas simetrías más allá del nivel árbol.

**El tira y afloja, visto de otra manera.** Hay un juego de 21 valores donde ninguna ecuación F tiene un producto solo en su orden más bajo, hasta 9 valores. En él el Higgs queda ligero sin ajuste hasta 24 valores. Pero el error de las fuerzas es de 6 a 9, porque varias parejas de carga ±1/2 se quedan sin masa.

**En el mejor juego:**

- *Hasta cuatro campos:* 8 ecuaciones con dos productos cada una, que son 7 condiciones independientes. Resueltas con D = 0 a 4·10⁻¹⁴, con coeficientes 1. Las fases se cuentan aparte y no se han resuelto.
- *A seis campos:* productos solos, por ejemplo en la ecuación del campo 93. Aquí se rompe. Harían falta otros campos encendidos que den un segundo producto.
- *Energía propia:* hay un término de W de los valores solos a 6 campos.

## 6. Punto 4: la fuerza oculta que queda

- **¿Es anómala?** No. Las sumas de q, q³, q·Y² y q²·Y dan cero.
- **¿Quién la siente?** Nadie de la materia ordinaria. La sienten con carga impar exactamente los estados de carga eléctrica fraccionaria.
- **¿Se puede romper?** Sí. Hay seis singletes neutros con q = ±2, impares bajo la paridad del protón. Si se usa la paridad junto con un cuarto de vuelta de esa fuerza, pasan a ser pares y la materia ordinaria no nota el cambio. Es una paridad de orden cuatro.
- **¿Qué se vería si no se rompe?** Un fotón oculto sin masa. Solo lo sienten partículas de más de 10¹⁴ GeV.
- **¿Se mezcla con la hipercarga?** A nivel árbol no: los dos generadores son perpendiculares. La suma de q·Y sobre los estados sin masa vale 2, no 0. Con las masas del mejor juego, la mezcla a un lazo es de unos 0,007 (*heuristic*: usa logaritmos medios). Sin partículas ligeras con carga q, esa mezcla se absorbe redefiniendo los campos y no se nota en la materia ordinaria.

Es inofensiva para lo que hoy se mide. Como mucho añade algo de radiación oscura, que no he calculado.

## 7. La hija 110, con la misma prueba

| | M56 (hija 51) | Hija 110 |
|---|---|---|
| Paridades buenas | 192, 5 clases | 32, 5 clases |
| Juego a 10¹⁰ GeV con masas cortas | ninguno hasta 5 valores | sí, con productos de hasta 4 |
| Error de las fuerzas, solo D = 0 | 0 a 0,46 | 0 de 10⁷ a 10¹⁰, incluso sin margen |
| Pareja de carga ±1/2 más ligera | 4·10¹⁴ GeV | 9·10¹⁴ GeV |
| Pares extra de d | impares: intercambio cero | pares: el intercambio pide m_S ≥ 6,4·10⁷ GeV |
| Si los gauginos pesan m_S | m_S ≥ unos 3–5·10⁹ GeV | m_S ≥ unos 1,4·10¹² GeV |
| Tamaños que resuelven F | sí, hasta 4 campos | no mirado |

La 110 tiene más sitio en las fuerzas y menos protección del protón. No he mirado allí las familias ligeras. **Reserva fuerte**, no cambio.

## 8. Punto 5: elegido y reproducido

| Elegido | Cuántos |
|---|---|
| Cuerda, traslación y paridad | 3 elecciones |
| m_S; gauginos y higgsinos | 2 números |
| Qué 27 campos se encienden | 1 elección entre muchas |
| Tamaños libres | 14; F a cuatro campos fija 7 y quedan 7 |
| Higgs ligero afinado | 1 número |
| Margen de cada masa | un factor de hasta 3 por pareja |

**Reproducido como predicción: nada.** Las tres fuerzas se juntan con muchos más números libres que datos. Es una prueba de que cabe, no de que salga. Lo que sí sale sin ajustar es que los pares extra de d no destruyen el protón, una vez elegida la paridad.

## 9. Punto 6: impuesto, observado, deducido y primer fallo

| Impuesto | Observado que se usa | Deducido | Primer fallo |
|---|---|---|---|
| M56, paridad con los pares extra de d impares, una operación 2 × 3 | Solo 12 portadores sobre la materia | Un juego apaga las demás; queda una fuerza oculta inofensiva | Ninguno aquí |
| D = 0 | | Resuelto a 10⁻¹³ | Ninguno |
| F = 0 a 4 campos, coeficientes 1 | | Resuelto a la vez que D = 0 | **F a 6 campos** |
| Tamaños hasta la escala de la cuerda, gauginos a 3 TeV | Las tres intensidades medidas | Error 0, 0, 0,32 a 10⁷, 10⁸, 10⁹ | 0,84 a 10¹⁰ |
| Las mismas masas | Vida del protón | m_S ≥ 3,2·10⁶ GeV | Ninguno desde 10⁷ |
| Un Higgs ligero | Un doblete ligero | Permitido desde 2 valores | Hay que afinarlo |

Un fallo dentro de esta prueba generosa no es una demostración de imposibilidad.

## 10. Correcciones a trabajos anteriores

1. **R11732 (core-forces).** «Siete de los 12 juegos se juntan a 10⁹ GeV» no se sostiene con las masas de verdad. No pasa ninguno, y el menor error es mayor que 6. Propongo marcarlo como sustituido.
2. **core-hidden56.** El encuentro «10 de 12» usa las mismas masas con tope y cae con ellas. La zona de m_S y 1/α no depende de eso. El juego nuevo cae dentro de ella.
3. **core-forces, sección 5.** Lo que frena las fuerzas son las parejas de carga ±1/2 y los dobletes, no el tercer par de d.
4. **core-forces, paridades.** «12 paridades con juego» son imágenes de un mismo caso.

## 11. Límites

- Un solo programa. No hay segunda comprobación de estos resultados.
- Los coeficientes de los productos no se han calculado. Con otros, los tamaños que resuelven F cambian y el error de las fuerzas también.
- Un lazo, sin umbrales de la cuerda. El margen 3 y el límite 0,5 son elecciones.
- La búsqueda con masas de 7 valores o más no es completa.
- En el juego de 27 valores **no se han mirado** charm, las familias ligeras ni los neutrinos.
- Encender 27 campos cerca de la escala de la cuerda está en el borde de lo que el orden árbol permite.
- El dilatón y la rotura de la supersimetría no se tocan.

## 12. Propuestas para el registro

| ID | Título propuesto | Estado |
|---|---|---|
| R11800 | The 192 good parities of M56 fall into 5 classes under hidden Weyl reflections, and with SO(8) whole they are one neutral-field problem | numerical |
| R11801 | With all 50 even neutral fields of M56 on at X = 1 the forces miss by 0.28, 0.57 and 1.5 at 1e9, 1e10 and 1e11 GeV; the half-charged pairs bind, not the third d pair | numerical |
| R11802 | M56 has no set with D = 0, no lone F term to four fields and forces within 0.5 at 1e9 or 1e10 GeV if masses use at most five values (stated sizes, sampled couplings) | numerical |
| R11803 | The same holds at 1e10 GeV with SO(8) free to break in all five classes, and with the parity of order four | numerical |
| R11804 | A set of 27 values of M56 gives every extra pair a mass, D = 0 and forces within 0.5 from 1e7 to 1e10 GeV (slack 3) | numerical |
| R11805 | With unit coefficients that set also solves F to four fields; the forces then miss by 0, 0, 0.32, 0.84 at 1e7, 1e8, 1e9, 1e10 GeV | numerical |
| R11806 | In that set exchange of extra d pairs is zero and direct QQQL needs m_S above 3.2e6 GeV with gauginos at 3 TeV | numerical |
| R11807 | Its first obstruction is F at six fields: lone terms of five values | numerical |
| R11808 | The 12 stored sets of M56 miss the forces by more than 6 with their true masses; eleven leave half-charged entries without a term to 24 values (replaces R11732) | numerical |
| R11809 | Stored set 5 with Higgs pair 60 and 18 passes the proton and misses the forces by 7 to 11 | numerical |
| R11810 | No symmetry of order two charges W on the even neutral fields of M56 | numerical |
| R11811 | Every order-three symmetry that forbids W on the 50 even fields keeps at least two extra pairs of M56 massless | numerical |
| R11812 | With 56 fields four such sets leave no extra pair massless, but F has lone terms at two values | numerical |
| R11813 | The leftover hidden U(1) of M56 is anomaly free, absent from ordinary matter and odd exactly on fractional charges | numerical |
| R11814 | It can be broken by singlets of charge two while a parity of order four still protects the proton | numerical |
| R11815 | Its tree mixing with hypercharge is zero and its one-loop mixing is about 0.007 in the 27-value set | heuristic |
| R11816 | Daughter 110 meets the forces with 31 values from 1e7 to 1e10 GeV, but its extra d pairs are even and exchange needs m_S above 6.4e7 GeV | numerical |

R11817 a R11819 quedan libres.

**Para el mapa.** M56: candidata, cuerda de trabajo, m_S de 10⁷ a 10⁹ GeV; falla primero F a seis campos. Hija 110: reserva fuerte; falta resolver F y mirar las familias.

## 13. Siguiente paso exacto

Buscar en M56 un juego con m_S = 10⁸ GeV y 1/α de 17 a 18 que cumpla a la vez:

1. ninguna ecuación F con un producto solo hasta seis campos;
2. todas las parejas de carga ±1/2 con masa, contando productos de 7 y 8 valores;
3. los 56 campos de la paridad de orden cuatro permitidos;
4. la segunda familia más ligera, con el Higgs mezclado de core-charm56.

Con masas de hasta 6 valores y los 50 campos ya está demostrado que no hay ninguno, a 1/α de 17 y 18. Si con 7 y 8 tampoco, toca aplicar la misma lista a la 110. Antes de dar por buenos los tamaños hay que calcular los coeficientes de las 8 ecuaciones de cuatro campos.
