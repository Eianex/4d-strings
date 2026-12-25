# B565D9970A05, clase 18: descenso conjunto sobre el conjunto plano

Tarea `b565-descent`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7590 a R7599 (solo propuestas). Un solo código y un solo autor. Los criterios se subieron antes de calcular (7ea51b88) y están al final sin cambios; las desviaciones, todas, en §7.

## Resultado

**Abierto. Ningún punto pasa los doce a la vez. El mejor punto certificado pasa 6 de los 12 en todos los sorteos de masas (7 en la mitad); con las masas del octete y del triplete débil elegidas a mano, 6 seguros y hasta 8. Lo que sigue fallando: charm/top (0,13 a 0,15 contra 0,03), el protón de dimensión 6 (entre 10² y 10⁶ veces el límite según el sorteo de los coeficientes que no conocemos), las fuerzas si no se elige ninguna masa (1,2 contra 0,5) y el neutrino. Además, fuera de los doce, las familias ligeras de tipo down y el electrón salen casi sin masa y la mezcla de quarks sale mal (el bottom queda en el doblete del charm).** *Numerical, búsqueda local; «no encontrado» no es «imposible».*

1. **Coeficientes.** Los 21 cúbicos y los 62 cuárticos de W de esta clase ya eran exactos; los 36 cuárticos sin valor no entran en W. La regla de ceros anula **830 términos de W de grado 6 a 8** (546 de los 706 de grado 7) y 905 términos de masas y acoplos. Los grados 9 y 10 quedaron sin mirar. Siguen al azar 23 238 de los 23 321 monomios de W.
2. **El vacío de grado 10 sigue ahí con los ceros puestos.** Los tres puntos guardados se llevan a los coeficientes nuevos en cinco sorteos: 15 de 15 son ceros con V ≤ 7·10⁻⁶⁰ en 113 bits, y_t = 0,79, peso del H_u del top 1,00, los 24 generadores ocultos y los 14 U(1) rotos. En el vacío de partida el par L más ligero queda justo en el umbral de masa en 2 de los 5 sorteos.
3. **Cuenta.** En el vacío y en el mejor punto hay 66 campos encendidos, 64 direcciones planas reales, 24 de ellas gauge: **20 módulos complejos (40 números reales) que nada fija.** Las cantidades que fallan se mueven de forma independiente a primer orden (rango 7 de 7 en el vacío, 5 de 5 en el mejor punto): **pasar los doce a la vez no está excluido por cuenta.** Pero charm/top es rígido: su mayor pendiente es 0,12 décadas por unidad de paso, doce veces menor que la del protón de dimensión 6.
4. **Descensos.** El método de los criterios se atasca a los 5 minutos en una arista del coste. Con Gauss-Newton sobre los mismos términos, desde el final del descenso anterior (A): coste 13,6 → 4,1 en 8 minutos y 3,6 tras 15 minutos de patadas. Desde el vacío (B) y desde el final del descenso de fuerzas (C) no se llega: 25,5 → 20,6 y 22,4 → 17,1, todavía bajando al acabar el tiempo.
5. **Dos avisos sobre el mejor punto.** (a) Llevado a otros dos sorteos de los coeficientes desconocidos sigue siendo un cero y conserva casi todo, **pero el protón de dimensión 6 pasa de 2 décadas sobre el límite a 4 y a 6**: esa mejora está ajustada al sorteo. (b) Su mayor vev es 0,53 (diez vevs por encima de 0,3), en el borde del tope de 0,5.
6. **Cuenta pedida por el propietario** (mejor punto): **40 números reales elegidos** (los 20 módulos complejos) contra **6 de 12 umbrales cumplidos**. Con dos masas más elegidas (octete y triplete débil, que en el vacío valen 3·10¹⁴ GeV y deberían valer cerca de 10¹³ y 5·10¹⁴): **42 elegidos contra 6 a 8 de 12.**

## 1. Coeficientes: qué es exacto, qué es cero y qué sigue al azar

`b565_descent_zeros.py`. Tabla de la clase 18 con W hasta grado 10 y masas hasta 8 vevs (74 campos, 156 437 términos; la misma de `b565-degree9`).

**(a) Los 36 cuárticos sin valor no afectan a W.** Los 36 llevan uno de los cuatro estados de giro con oscilador (los pesos cero del octete y del triplete débil y un singlete), y esos cuatro estados no están entre los 74 campos. Los 21 cúbicos y los 62 cuárticos de W de esta clase ya eran todos exactos. En la tabla los 36 solo tocan 3 términos de masa (2 de N N y 1 de L H_u N). El método de `twist-phase` no trata estados de giro con oscilador: **esos 3 siguen al azar.** La fase fijada en `twist-phase` es la de los cuárticos con cuatro campos de giro, y este contenido no tiene ninguno (los cuárticos tienen cero o dos).

**(b) Regla de ceros.** Control previo: sobre los 520 cuárticos exactos del contenido la regla de imágenes anula 21 de los 27 que son cero y ninguno que no lo sea. *Aviso:* los 21 son todos de dos campos de giro; de los 151 cuárticos sin campos de giro ninguno es cero y la regla no anula ninguno, así que **la regla sin campos de giro no tiene en este contenido ningún cero exacto contra el que comprobarse.**
Aplicada por grado con el tope de 20 minutos (los criterios permitían 25):

| términos de W | total | exactos | cero por la regla | al azar | sin mirar |
|---|---|---|---|---|---|
| grado 3 | 21 | 21 | – | 0 | – |
| grado 4 | 62 | 62 | – | 0 | – |
| grado 5 | 10 | 0 | 0 | 10 | 0 |
| grado 6 | 236 | 0 | **90** | 146 | 0 |
| grado 7 | 706 | 0 | **546** | 160 | 0 |
| grado 8 | 2584 | 0 | **194** | 2390 | 0 |
| grado 9 | 5479 | 0 | – | 5479 | 5479 |
| grado 10 | 17 725 | 0 | – | 17 725 | 17 725 |

- De los 830 ceros de W, 812 son de términos sin campos de giro, 8 de dos y 10 de cuatro (sumas por nivel). **En grado 7 se anulan 546 de 706**: casi todo el grado 7 desaparece.
- Tras quitar los ceros y proyectar otra vez sobre las combinaciones invariantes ocultas quedan 23 321 monomios con coeficiente (21, 62, 10, 146, 160, 2346, 5443, 15 133 de grado 3 a 10). Al azar: 23 238.
- Tensores de masas, Yukawas, protón y neutrinos (grado total = campos + vevs): grado 5, 1 cero de 189; grado 6, 92 de 1930; grado 7, 614 de 5455; grado 8, 198 ceros entre los 3225 mirados (quedan 23 759 sin mirar); grados 9 y 10 sin mirar (92 991). 2060 términos llevan un estado con oscilador y no se pueden mirar. En total salen de la tabla **1735 términos**.
- La regla es una cota inferior: «no cero por la regla» sigue al azar.

**(c) Valores exactos de cinco campos.** W no tiene ningún término de grado 5 con cuatro campos de giro (8 sin giro y 2 con dos), así que la forma cerrada de `twist-phase` no da ningún coeficiente de W. En los tensores hay 3 términos de grado total 5 con cuatro T y un E: una entrada de la Yukawa de los leptones con dos vevs y dos del acoplo u d D̄ con dos vevs. Calculados al final, con una sola malla (la gruesa) y un reparto cada uno: la entrada de leptones vale μ = −0,966 (integral directa y continuada iguales, margen de convergencia 1,33); las dos de u d D̄ dan 3,533 las dos, pero con margen cero, así que no las doy por determinadas. **No están puestas en la tabla** (llegaron después de los descensos) y son 3 términos entre más de cien mil al azar. *Numerical, malla gruesa, sin segunda malla.*

## 2. El vacío de grado 10 con la tabla nueva

`b565_descent.py carry`. Los puntos guardados son ceros de los coeficientes viejos. Se siguen hasta los nuevos en once pasos (coeficientes (1 − t)·viejos + t·nuevos, los dos proyectados sobre las combinaciones invariantes que quedan), resolviendo en cada paso; luego `sharp` + `fine` en 113 bits.

- Quitar los monomios nulos cambia las combinaciones invariantes: algunos coeficientes viejos se mueven hasta 0,21 ya en t = 0.
- **Los 15 seguimientos (3 puntos × 5 sorteos, semillas 2000 a 2004) acaban en un cero**: V entre 8·10⁻⁶⁸ y 7·10⁻⁶⁰, residuo relativo de F ≤ 4·10⁻²³ y de D ≤ 4·10⁻³⁴ (los dos en 113 bits), 24 de 24 generadores ocultos, rango 14 de los U(1), sin apagar ningún campo en el camino. En el sorteo 2004 dos puntos quedan con 65 campos: un vev por debajo de 10⁻⁹ que `fine` pone a cero.
- No es el mismo punto: algún vev pequeño cambia hasta 3,4 décadas. Los grandes casi no se mueven (mayor vev 0,59 en A, 0,23 en B y C, como antes).
- **Vacío de partida (B), masas a orden consistente:** y_t = 0,79 y peso 1,00 en los cinco sorteos; μ entre 6·10³ y 4·10⁴ GeV; fuerzas 2,9 a 3,1; up/top 10⁻¹⁴; dimensión 6 a 10¹⁸ veces el límite. Lo mismo que en `b565-degree9`. **El par L más ligero pesa unos 10⁶ GeV, justo en el umbral de masa (10⁻¹² en unidades de cuerda): en los sorteos 2000 y 2004 la mediana lo cuenta como sin masa.**
- Segundo código: el certificado del sorteo 2000 (`data/b565_descent_cert_draw2000.json.gz`, con nombres de campo y los 23 321 coeficientes) pasa `b565_degree9_check.py check` con `mpmath` a 40 cifras en sus tres puntos: V = 1,4·10⁻⁶³, 1,6·10⁻⁶⁴ y 5,3·10⁻⁶⁰; mayor F relativa 10⁻²⁹, 10⁻²⁸ y 2·10⁻²²; mayor D relativa 3·10⁻³⁴ (`data/b565_descent_check_draw2000.txt`). Es otro programa, del mismo autor.

## 3. Cuenta en el conjunto plano

`b565_descent.py jac`, sorteo 2000. Diferencias centradas de paso 0,03 a lo largo de cada dirección plana, resolviendo otra vez; las 64 direcciones se resolvieron en los dos sentidos. *Numerical, primer orden, local.*

| | vacío de grado 10 (B) | mejor punto (segunda columna) |
|---|---|---|
| campos encendidos | 66 | 66 |
| direcciones planas reales | 64 | 64 |
| de ellas gauge | 24 | 24 |
| **módulos complejos** | **20** | **20** |
| rango de las 13 cantidades de los doce puntos | 12 (el peso del top está clavado en 1,00) | 13 con cada cantidad en su propia escala; 9 sin escalar, porque el neutrino domina |
| cantidades que fallan | 7: masa de L, fuerzas, dim 6, up, charm, bottom/top, neutrino | 5: fuerzas, dim 6, up, charm, tau/bottom |
| **rango de las que fallan** | **7 de 7** | **5 de 5** |
| menor valor singular de las que fallan (escaladas) | 1,02 | 0,40 |
| rango de las 15 masas de pares (corte 10⁻³ / 10⁻²) | 13 / 12 | 15 / 12 |

Mayor pendiente de cada cantidad a lo largo de una dirección plana de norma 1 (décadas, o unidades de 1/α para las fuerzas):

| | fuerzas | dim 5 | dim 6 | up/top | charm/top | bottom/top | tau/bottom | neutrino | μ | y_t |
|---|---|---|---|---|---|---|---|---|---|---|
| vacío | 0,37 | 0,65 | 0,24 | 0,20 | 0,06 | 0,24 | 0,23 | 2,5 | 0,53 | 10⁻⁴ |
| mejor punto | 0,55 | 0,21 | 1,50 | 0,18 | 0,12 | 0,42 | 0,28 | 18 | 0,24 | 0,006 |

Lectura:
- **Por cuenta no está excluido.** Los doce puntos son desigualdades y las cantidades que fallan tienen rango completo: a primer orden se pueden mover todas a la vez en la dirección buena.
- **Lo que la cuenta no ve es la distancia.** Bajar charm/top de 0,13 a 0,03 son 0,64 décadas; con pendiente 0,12 hacen falta más de 5 unidades de paso en log v, es decir, cambiar muchos vevs por factores grandes. En el vacío de partida charm/top vale 0,010 (pasa) pero up/top vale 10⁻¹⁴. El up sale de seis vevs y el charm de dos: lo que sube el up sube el charm. Es la tensión que queda.
- **y_t y el peso del top no se mueven** en el conjunto plano (pendientes 10⁻⁴ a 10⁻² y 0): el top es robusto.
- **Las masas de los pares sí se pueden mover casi todas** (12 a 15 de 15 independientes a primer orden): elegir masas de pares es elegir módulos, no números nuevos. Pero las pendientes son 0,05 a 0,6 décadas por unidad de paso, y el octete tendría que bajar un factor 30 (§4).
- Las segundas diferencias no son pequeñas (hasta 0,16 y 0,56): el primer orden vale para pasos menores que 0,03.

## 4. Descensos

`b565_descent.py descend | seek | hop | cross`. Coste, restricciones duras y arranques: los de los criterios. Cada punto de esta sección está certificado (V < 10⁻⁵⁰ y residuos relativos en 113 bits, 24 de 24 generadores) y sus masas contadas otra vez en el punto certificado, a orden consistente, con seis sorteos de los términos de masa.

**El método de los criterios se atasca.** A: 24 pasos, 5,3 minutos, coste 13,6 → 5,3; B: 9 pasos, 1,8 minutos, 25,5 → 22,2. Los dos paran por «cuatro intentos sin paso aceptado» con pendiente proyectada 6. El coste es una suma de bisagras; en el punto de parada el tope de vev tira contra las fuerzas, el charm y el protón, y el gradiente apunta fuera de la arista. Con diferencias centradas y pasos al azar avanza, pero a 0,03 por cada 150 s.

**Gauss-Newton sobre los mismos términos** (suma de cuadrados; mismas restricciones). Medianas de seis sorteos de masas; «coste» es el de los criterios con el primer sorteo de masas.

| sorteo 2000, arranque A | A llevado | columna 1: Gauss-Newton (7,6 min, se para solo) | **columna 1: + 6 patadas (15 min)** | columna 2: Gauss-Newton (10 min) | **columna 2: + 6 patadas (15 min)** |
|---|---|---|---|---|---|
| coste (columna 2: con octete y W3 elegidos) | 13,6 | 4,13 | **3,64** | 1,97 | **1,89** |
| fuerzas, sin elegir nada | 2,1 | 1,3 | **1,2** | 1,4 | 1,4 |
| fuerzas, octete y W3 elegidos | 0,20 | 0,11 | 0,19 | 0,19 | **0,15** |
| protón dim 5, log m_S necesaria | 13,0 | 11 | 10,5 | 10 | 10,0 |
| protón dim 6, log (ritmo / límite) | 6,3 | 2,9 | 2,1 | 2,0 | 2,5 |
| up/top | 1,7·10⁻⁵ | 1,1·10⁻⁶ | 1,1·10⁻⁶ | 6,0·10⁻⁷ | 5,2·10⁻⁷ |
| charm/top | 0,30 | 0,13 | 0,15 | 0,13 | 0,13 |
| bottom/top | 0,0025 | 0,12 | 0,098 | 0,093 | 0,095 |
| tau/bottom | 1,1 | 1,7 | 1,8 | 1,5 | 1,2 |
| neutrino más pesado, eV | 3·10⁻⁵ | 0,0023 | 0,0015 | 0,0056 | 0,0061 |
| μ, GeV | 2·10¹⁰ | 8·10⁷ | 1,4·10⁸ | 8·10⁷ | 9·10⁷ |
| y_t | 0,79 | 0,73 | 0,73 | 0,75 | 0,75 |
| mayor vev | 0,594 | 0,517 | 0,530 | 0,513 | 0,511 |
| sin masa | nada | nada | nada | nada | nada |
| V | 8·10⁻⁶⁵ | 2·10⁻⁶⁴ | 2·10⁻⁶⁵ | 2·10⁻⁵⁹ | 8·10⁻⁶⁸ |

- **Primera columna (ninguna masa elegida).** El Gauss-Newton desde A se para solo a los 7,6 minutos: cuatro iteraciones seguidas sin paso aceptado, incluidos diez pasos al azar en cada una. Es un mínimo local de la suma de cuadrados, con el vev en el tope. Las patadas (un paso al azar por el conjunto plano y otro Gauss-Newton corto) lo mejoran poco: 3 de 6 se quedan.
- **Segunda columna (octete y triplete débil elegidos).** El término de fuerzas desaparece del coste (0,15 a 0,19 contra el umbral 0,5) y el descenso baja el protón: dimensión 5 en el umbral y dimensión 6 a 2 décadas (0,7 en el mejor sorteo de masas). Charm/top no baja de 0,11.
- **Qué significa «elegidos».** En el punto el octete pesa 3,6·10¹⁴ GeV y el triplete débil 3,5·10¹⁴. Con todas las masas de pares libres las fuerzas se juntan (fallo 0,03) si el octete pesa cerca de 10¹³ GeV y el triplete 4 a 7·10¹⁴, con los demás pares cerca de donde están. **Hay que bajar el octete un factor 25 a 40.** El conjunto plano deja mover esa masa (pendiente 0,2 décadas por unidad de paso), pero ningún punto encontrado la tiene ahí: en la segunda columna esas dos masas son una hipótesis, no un resultado.
- **Arranques B y C** (sorteos 2001 y 2002; cuatro minutos primero solo sobre el up y luego conjunto, 15 minutos; después 8 minutos de segunda columna):

| | B, sorteo 2001 | C, sorteo 2002 |
|---|---|---|
| coste, columna 1 | 25,5 → 20,6 | 22,4 → 17,1 |
| coste, columna 2 | 16,7 → 8,7 | 13,5 → 11,6 |
| al final de la columna 2: fuerzas elegidas / dim 5 / dim 6 | 0,57 / 14 / 12 | 0,19 / 13 / 13 |
| up/top, charm/top | 3·10⁻⁸, 0,16 | 10⁻⁸, 0,23 |
| mayor vev, campos | 0,515, 64 | 0,535, 65 |
| paró por | tiempo (34 de 34 pasos aceptados) | tiempo (62 de 62) |

  No llegan a la región de A en ese tiempo. Seguían bajando: no son puntos parados.
- **El mejor punto en otros sorteos de los coeficientes desconocidos** (`cross`: mismo seguimiento que en §2, del sorteo 2000 a los sorteos 2001 y 2002, sin descender allí; medianas):

| | columna 1: sorteo 2000 | → 2001 | → 2002 | columna 2: sorteo 2000 | → 2001 | → 2002 |
|---|---|---|---|---|---|---|
| V | 2·10⁻⁶⁵ | 2·10⁻⁶⁶ | 2·10⁻⁶⁵ | 8·10⁻⁶⁸ | 5·10⁻⁶⁵ | 6·10⁻⁶⁸ |
| fuerzas / elegidas | 1,2 / 0,19 | 1,3 / 0,14 | 1,3 / 0,21 | 1,4 / 0,15 | 1,4 / 0,23 | 1,2 / 0,13 |
| **dim 6** | **2,1** | **4,4** | **6,0** | **2,5** | **5,3** | **7,3** |
| dim 5 | 10,5 | 10 | 11 | 10,0 | 10 | 10 |
| up/top | 1,1·10⁻⁶ | 1,1·10⁻⁶ | 1,2·10⁻⁶ | 5·10⁻⁷ | 5,5·10⁻⁷ | 5·10⁻⁷ |
| charm/top | 0,15 | 0,15 | 0,15 | 0,13 | 0,13 | 0,13 |
| bottom/top | 0,098 | 0,19 | 0,053 | 0,095 | 0,057 | 0,014 |
| tau/bottom | 1,8 | 1,9 | 1,6 | 1,2 | 1,4 | 8,9 |
| coste por sorteo de masas | 3,6 a 8,6 | 3,7 a 11,5 | 4,7 a 7,9 | 3,7 a 6,6 (col. 1) | 5,1 a 8,0 | 5,9 a 8,2 |

  **El punto existe en los tres sorteos** y top, up, charm y fuerzas no cambian. **El protón de dimensión 6 sí: 2 décadas → 4 → 6.** El descenso lo había bajado usando los coeficientes al azar de ese sorteo. Lo mismo, en menor medida, bottom/top y tau/bottom. Lo que se puede afirmar para coeficientes genéricos es «dimensión 6 entre 10² y 10⁷ veces el límite», no «a 10² ».

## 5. Tabla del mejor punto

Mejor = menor coste entre los finales certificados: **primera columna**, «A + Gauss-Newton + patadas», sorteo 2000 (`data/b565_descent_table_column1.json`); al lado el de la segunda columna (`…column2.json`). Seis sorteos de los términos de masa: mínimo – mediana – máximo. Los dos están en el certificado del sorteo 2000 con nombres de campo.

| | mejor punto, columna 1 | mejor punto, columna 2 | medido o límite |
|---|---|---|---|
| V (113 bits), residuo relativo de F | 2·10⁻⁶⁵, 7·10⁻³⁰ | 8·10⁻⁶⁸, 4·10⁻³⁰ | – |
| campos encendidos, mayor vev, vevs > 0,3 | 66, 0,530, 10 | 66, 0,511, 5 | serie en vevs: ≤ 0,5 |
| y_t | 0,66 – 0,73 – 0,85 | 0,71 – 0,75 – 0,84 | ≈ 0,5 a 1 |
| peso del H_u del top | 1,00 | 1,00 | – |
| charm/top | 0,078 – **0,15** – 0,18 | 0,068 – **0,13** – 0,15 | ≈ 0,003; umbral 0,03 |
| up/top | 8·10⁻⁷ – 1,1·10⁻⁶ – 1,2·10⁻⁶ | 4·10⁻⁷ – 5·10⁻⁷ – 5·10⁻⁷ | ≈ 10⁻⁵ |
| bottom/top | 0,049 – 0,098 – 0,21 | 0,060 – 0,095 – 0,19 | ≈ 0,02; umbral 0,001 a 0,1 |
| strange/bottom | 10⁻⁶ – **10⁻⁵** – 2·10⁻⁵ | 3·10⁻⁷ – 3·10⁻⁶ – 5·10⁻⁶ | ≈ 0,02 |
| down/bottom | 2·10⁻¹¹ – **10⁻⁹** – 7·10⁻⁹ | 2·10⁻¹¹ – 7·10⁻¹⁰ – 4·10⁻⁹ | ≈ 10⁻³ |
| tau/bottom | 0,44 – 1,8 – 5,5 | 0,53 – 1,3 – 3,6 | ≈ 0,6 a 1 |
| mu/tau | 0,019 – 0,12 – 0,17 | 0,029 – 0,081 – 0,56 | 0,06 |
| e/tau | 9·10⁻¹² – **3·10⁻¹¹** – 6·10⁻¹⁰ | 10⁻¹² – 4·10⁻¹² – 2·10⁻¹¹ | 3·10⁻⁴ |
| mezcla de quarks \|V\| (primer sorteo) | V_cb ≈ 1, V_ts ≈ 1, V_tb = 0,003, V_us = 0,002 | igual: V_tb = 0,001 | V_tb ≈ 1, V_cb = 0,04, V_us = 0,22 |
| μ, GeV | 9·10⁷ – 1,4·10⁸ – 3·10⁸ | 2·10⁷ – 9·10⁷ – 2·10⁸ | umbral 10¹⁰ |
| neutrino más pesado, eV | 6·10⁻⁴ – 0,0015 – 0,043 | 5·10⁻⁴ – 0,006 – 0,031 | 0,03 a 0,5 |
| N sin masa, N más ligero | 0, 5·10⁷ GeV | 0, 10⁷ GeV | – |
| protón, dimensión 4 | prohibido: la paridad de materia es exacta (todos los vevs son pares) | igual | – |
| protón, dimensión 5: log m_S necesaria | 9,6 – 10,5 – 11,4 | 9,3 – 10,0 – 10,4 | ≤ 10 |
| protón, dimensión 6: log (ritmo / límite) | 1,6 – **2,1** – 6,1 (4,4 y 6,0 en otros sorteos de W) | 0,7 – 2,5 – 4,7 (5,3 y 7,3) | ≤ 0 |
| tripletes que median: masas, GeV | 1,4·10¹⁴, 6·10¹³, 1,6·10¹² | 1,6·10¹⁴, 3·10¹³, 6·10¹¹ | – |
| escala M / √(acoplos), GeV | 2·10¹⁴, 2·10¹⁴, 10¹⁵ | 2·10¹⁴, 10¹⁴, 6·10¹⁴ | ≈ 10¹⁵ |
| fuerzas, masas reales de los pares | 1,09 – **1,25** – 1,43 (m_S = 2500 GeV) | 1,12 – 1,37 – 1,40 | ≤ 0,5 |
| fuerzas, octete y W3 elegidos | 0,17 – 0,19 – 0,27 | 0,11 – **0,15** – 0,19 | ≤ 0,5 |
| fuerzas, todas las masas de pares libres | 0,03 | 0,03 | ≤ 0,5 |
| pares extra, GeV (primer sorteo) | Q 4·10¹⁷; d 1,6·10¹² a 1,2·10¹⁵; e 4·10¹⁷ (dos); L 7·10¹¹ a 10¹⁵; W3 3,5·10¹⁴; octete 2,7·10¹⁴ | Q 4·10¹⁷; d 6·10¹¹ a 3·10¹⁴; L 2·10¹¹ a 8·10¹⁴; W3 y octete 3,6·10¹⁴ | – |
| grupos ocultos que quedan | ninguno: 24 de 24 generadores y los 14 U(1) rotos | igual | – |
| **números elegidos a mano** | **20 módulos complejos = 40 reales** | **40 + 2 masas** | – |
| puntos que pasan de 12 (en los seis sorteos de masas) | 6 siempre, 7 en tres | 6 siempre, 7 u 8 en cuatro | – |

**Los doce, uno por uno, en el mejor punto** (fracción de los seis sorteos de masas; columna 1 / columna 2 con las fuerzas elegidas):

| nº | punto | columna 1 | columna 2 |
|---|---|---|---|
| 2 | μ | 6 de 6 | 6 de 6 |
| 3 | H_u del top | 6 de 6 | 6 de 6 |
| 4 | Q, d, octete con masa | 6 de 6 | 6 de 6 |
| 5 | e con masa | 6 de 6 | 6 de 6 |
| 6 | L, W3 con masa | 6 de 6 | 6 de 6 |
| 7 | fuerzas | **0 de 6** (1,1 a 1,4) | 6 de 6 **con dos masas elegidas** |
| 8 | protón dim 5 | 1 de 6 (roza en 4) | 3 de 6 |
| 9 | protón dim 6 | **0 de 6** | **0 de 6** |
| 10 | jerarquía up | **0 de 6** (charm demasiado grande) | **0 de 6**; además up/top < 10⁻⁶ |
| 11 | bottom/top | 3 de 6 | 4 de 6 |
| 12 | tau/bottom | 6 de 6 | 2 de 6 (en 4 el electrón baja de 10⁻¹² y el punto cuenta rango 2) |
| 13 | neutrino | 1 de 6 | 1 de 6 |

**Cuenta pedida: N elegidos contra M reproducidos.**
- **Elegidos: 40 números reales** (20 módulos complejos). Nada en este cálculo los fija: supersimetría sin romper, potencial plano. En la segunda columna, **42**: se añaden las masas del octete y del triplete débil, que el punto no da.
- **Reproducidos dentro del umbral, en todos los sorteos de masas: 6 de 12** (μ por debajo de su cota, H_u ligero del top con y_t = 0,73, las tres condiciones de pares con masa y tau/bottom). **En la mitad de los sorteos, 7** (bottom/top). En la segunda columna: 6 seguros (con las fuerzas), y 7 u 8 contando protón de dimensión 5 y bottom/top.
- **De esos, cantidades medidas de verdad** (no cotas ni ausencias): la masa del top, tau/bottom y, en la mitad de los sorteos, bottom/top; en la segunda columna además la unión de las tres fuerzas, pagada con dos números. **3 cantidades medidas contra 40 números elegidos, o 4 a 5 contra 42.**
- **Umbrales que fallan:** charm/top (factor 4 a 5 por encima), protón de dimensión 6 (10² a 10⁶), fuerzas sin elegir masas (1,2 contra 0,5), neutrino (0,0015 eV contra 0,03), protón de dimensión 5 (roza). **Fuera de los doce y también mal:** strange/bottom 10⁻⁵, down/bottom 10⁻⁹, electrón/tau 10⁻¹¹ y la mezcla de quarks (el bottom es compañero del charm, no del top).
- **¿Algo fija los módulos?** En este cálculo no. Los fijaría la rotura de supersimetría, que no está.

**Comparación** (números de sus informes, sin recalcular):

| | B565D9970A05 clase 18, este punto | E62FC0CF2572 (`e62f-check`) | contenido 28, punto antiguo (`a2cubed-28-joint`) |
|---|---|---|---|
| vacío resuelto hasta | grado 10, 113 bits, cinco sorteos | grados 8, 9 y 10 con más campos | grado 8; al subir a 9 se estropea |
| mayor vev | 0,53 | 1,2 a 1,4: serie sin control | – |
| pares extra a orden consistente | todos con masa | sobran dos pares d sin masa | con masa a grado 8 |
| top | y_t 0,73, H_u del top | falla a grado 9 (up de rango 2 a su orden) | pasa a grado 8 |
| fuerzas | 1,2; 0,15 con dos masas elegidas | 5 o más | 4,9 a 6,3; 6 → 11 a grado 9 |
| protón | dim 4 prohibida; dim 5 en el umbral; dim 6 falla | protegido | dim 6 vuelve a fallar a grado 9 |
| neutrino | 0,0015 eV, bajo | masa de Dirac enorme | – |
| puntos de 12 | 6 seguros, 7 a 8 | – | 8 a grado 8, no estable |
| veredicto de su informe | abierto | abierto | no encontrado; inestable al subir de grado |

Es el único de los tres con vacío certificado a grado 10, top bueno, todos los pares con masa a orden consistente y fuerzas a una unidad. Sigue sin describir las familias ligeras.

## 6. Estado de cada afirmación

| afirmación | estado |
|---|---|
| Cúbicos y cuárticos de W de la clase 18 exactos; los 36 cuárticos sin valor no entran en W | *symbolic* (cuenta de la tabla) |
| 1735 términos nulos por las reglas (830 de W) | *symbolic* el argumento de las reglas; *numerical* su control (21 de 27 ceros exactos, ningún cero falso, solo con dos campos de giro). Sin campos de giro y con campos E, sin cero comprobado por integración |
| El vacío sigue con los ceros puestos, cinco sorteos, 15 de 15 | *numerical*, V ≤ 7·10⁻⁶⁰ en 113 bits; tres puntos comprobados con un segundo programa (`mpmath`) |
| 20 módulos complejos; rango completo de las cantidades que fallan | *numerical*, primer orden, dos puntos, un sorteo |
| El gradiente proyectado se atasca en una arista | *numerical* (pendiente 6 al parar; el Gauss-Newton sigue bajando desde ahí) |
| Mejor punto y su tabla | *numerical*, certificado, seis sorteos de masas, un sorteo de W; llevado a otros dos sorteos de W |
| La dimensión 6 del mejor punto depende del sorteo de W (2 → 4 → 6 décadas) | *numerical*, tres sorteos |
| Charm/top no baja de 0,11 con up/top ≥ 5·10⁻⁷ | *numerical*, búsqueda local: no encontrado, no imposible |
| Las fuerzas se juntan con las masas de pares libres (0,03) y con octete y W3 elegidos (0,15) | *numerical*; que el conjunto plano tenga un punto con esas masas, *idea to check* |
| Mezcla de quarks y familias ligeras mal | *numerical*, primer y segundo sorteo de masas; no entraban en el coste |
| Valores de cinco campos de tres términos de masa | *numerical*, malla gruesa, un reparto; dos con margen cero |
| Los coeficientes de grado ≥ 5 que quedan son los verdaderos | **no**: sorteos |

## 7. Desviaciones de los criterios (todas)

1. **Regla de veredicto cambiada por el propietario a las 14:46, con los criterios ya subidos y el primer descenso en marcha** (mensaje del coordinador y párrafo nuevo de las reglas comunes): un vacío no se aparta ni pasa a reserva por el número de cantidades elegidas a mano; hay que dar la cuenta «N números elegidos contra M cantidades medidas reproducidas» y añadir una segunda columna en la que las masas de los pares que piden las fuerzas se toman como elegidas. Hecho: segunda columna con las masas del octete y del triplete débil elegidas (§4), cuenta en §5. Mis criterios no ponían «en reserva» por ese número, así que solo cambia lo añadido.
2. **El método de descenso de los criterios (gradiente proyectado, el de `b565_degree9_three.descend`) se paró solo a los 5 minutos** en los dos arranques que llegó a correr (A, 24 pasos, coste 13,6 → 5,3; B, 9 pasos, 25,5 → 22,2), por su regla de «cuatro intentos sin paso aceptado», con pendiente proyectada 6 (no cero). **No es un punto estacionario:** el coste es una suma de bisagras y el gradiente se atasca en la arista entre el tope de vev (0,5) y los demás términos. El tercero (C) lo corté yo al verlo. Según la letra de los criterios eso contaría como «descenso parado»; no lo cuento así y lo digo.
3. **Optimizador cambiado después de ver eso** (decisión tomada a mitad del cálculo, no antes): Gauss-Newton amortiguado sobre la suma de los cuadrados de los *mismos* términos del coste, con diferencias centradas a lo largo de las direcciones planas sin las gauge, pasos al azar antes de dar un punto por parado, y las mismas restricciones duras. El coste que se da y todos los «pasa / falla» son los de los criterios. Para los arranques lejanos B y C, cuatro minutos primero solo sobre el término del up (la ruta del informe anterior).
4. **Tiempos.** Con el optimizador nuevo: A 25 minutos pedidos (se paró solo a los 7,6), B y C 15 minutos cada uno; segunda columna 10 + 8 + 8 minutos; después, patadas al azar seguidas de Gauss-Newton, 15 minutos por columna desde el mejor punto. Total de descenso unas dos horas, no una hora por sorteo en cinco sorteos.
5. **Sorteos.** Los descensos son sobre los sorteos 2000, 2001 y 2002. Los sorteos 2003 y 2004 solo tienen el vacío llevado y certificado. La regla de «dos sorteos» se mira llevando el mejor punto del sorteo 2000 a los sorteos 2001 y 2002 (§4).
6. **Tope de la regla de ceros:** 20 minutos, no 25; llegó a todo W hasta grado 8 y a los tensores hasta parte del grado 8.
7. **Fallo de proceso mío:** al reorganizar la cadena de trabajos tuve que parar tres veces procesos míos (por número de proceso, nunca por nombre). No hubo dos cálculos a la vez; sí hubo pequeños guiones de segundos (cuentas de la tabla) mientras corría un descenso.

## 8. Límites

- Un solo código y un solo autor. El control con `mpmath` es otro programa del mismo autor y solo mira F = D = 0, no las masas.
- 23 238 de 23 321 coeficientes de W siguen al azar, y casi todos los de masas. Todo vale «para coeficientes genéricos con los ceros que la regla ve». La dimensión 6 del mejor punto no aguanta el cambio de sorteo.
- La regla de ceros sin campos de giro (812 de los 830 ceros de W) no tiene en este contenido ningún cero exacto con el que compararse; con campos E tampoco hay ninguno comprobado por integración. Si la regla anulara de más, el vacío seguiría (está certificado con esa tabla), pero la tabla sería otra.
- Grados 9 y 10 de W sin mirar con la regla: 23 204 términos.
- Búsqueda local desde tres arranques heredados. Solo el de A llega a coste bajo; B y C se cortaron bajando. No hay arranques nuevos.
- El descenso usa un sorteo de masas (semilla 100); con los otros cinco el coste del mismo punto va de 3,6 a 8,6. Parte de la mejora es ajuste a ese sorteo.
- Mayor vev 0,53 y diez vevs por encima de 0,3: la serie en vevs converge despacio. Grado 10 es el techo calculado.
- «Fuerzas» es un lazo más el desplazamiento medio de dos lazos de `b565_walk.py`, con umbrales en las masas de los pares; no es una integración completa a dos lazos.
- La mezcla de quarks y las familias ligeras no estaban en el coste: nadie ha intentado arreglarlas.
- Supersimetría sin romper, sin Kähler, sin correcciones de umbral de cuerdas.

## 9. Títulos propuestos para el registro (solo propuestas)

- R7590: `B565D9970A05 class 18: cubic and quartic terms of W are all exact; the 36 unknown quartics carry oscillator states outside the 74 fields` — symbolic.
- R7591: `B565D9970A05 class 18: zero rules remove 830 terms of W of degrees 6 to 8 (546 of 706 at degree 7) and 905 mass and coupling terms; degrees 9 and 10 not examined` — symbolic rule, numerical control.
- R7592: `B565D9970A05 class 18: the degree-10 vacuum survives the zero terms in five draws of the remaining coefficients (15 of 15 carried points, V <= 7e-60 in quadruple precision)` — numerical.
- R7593: `B565D9970A05 class 18: 20 complex moduli at the degree-10 vacuum; the failing scores have full rank along the flat set (7 of 7, 5 of 5): passing all twelve is not excluded by a count` — numerical.
- R7594: `B565D9970A05 class 18: best certified point passes 6 of 12 thresholds in every mass draw (unification miss 1.2, charm/top 0.15, dimension-6 proton 1e2 above the limit, largest vev 0.53)` — numerical.
- R7595: `B565D9970A05 class 18: with octet and weak-triplet masses chosen by hand the unification miss is 0.15 and 6 to 8 of 12 thresholds pass; the octet would have to be 25 to 40 times lighter than at the point` — numerical.
- R7596: `B565D9970A05 class 18: the best point exists in three draws of the unknown coefficients, but its dimension-6 proton rate moves from 1e2 to 1e4 and 1e6 times the limit` — numerical.
- R7597: `B565D9970A05 class 18: charm/top stays at 0.11 to 0.15 wherever up/top is above 5e-7 (largest slope 0.12 decades per unit step); not found, not excluded` — numerical.
- R7598: `B565D9970A05 class 18, best point: strange/bottom 1e-5, down/bottom 1e-9, electron/tau 1e-11, and the bottom quark sits in the doublet of the charm` — numerical.
- R7599: `B565D9970A05 class 18: projected-gradient descent of a sum of hinge terms stops on a ridge with slope 6; Gauss-Newton on the squares continues (method note)` — numerical.

## 10. Siguiente paso exacto

1. **Charm contra up, de forma exacta.** Contar qué vevs entran en el término dominante del charm (dos vevs) y cuáles en el del up (seis) y en la masa de los tripletes (seis), con `b565_degree9_three.up_rank` por monomio. Pregunta: ¿comparten los dos vevs del charm? Si no, hay una dirección que baja el charm sin tocar el up y el descenso debe partir de ahí; si sí, charm/top ≥ (up/top)^(1/3) por coeficientes y la clase 18 no puede pasar el punto 10.
2. **Meter en el coste lo que faltaba:** strange/bottom, down/bottom, electrón/tau y V_tb. Sin eso el descenso no los ve.
3. **Regla de ceros en grados 9 y 10 de W** (23 204 términos; unas horas con un proceso) y comprobar por integración un cero sin campos de giro de grado 6.
4. **Arranques nuevos** en la región de A (vevs 0,3 a 0,5) en lugar de heredar tres puntos: `b565_degree9_solve.py fresh` con la tabla nueva.
5. Segundo código para las masas del mejor punto (el certificado ya permite comprobar F = D = 0).

## 11. Cómo repetirlo

```
P=local/.venv/bin/python; export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
cd agents/opus-5.5-high/scripts
# control sin tabla, solo mpmath:
$P b565_degree9_check.py check ../data/b565_descent_cert_draw2000.json.gz
# tabla (25 min, 2 GB), campos del contenido, ceros y tabla sin ellos:
$P b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6
$P b565_top_rule_walk.py exact T.pkl X.pkl
$P b565_top_rule_couplings.py fields F.pkl
$P b565_descent_zeros.py control F.pkl
$P b565_descent_zeros.py zeros X.pkl F.pkl zeros.json 1200 10
$P b565_descent_zeros.py apply X.pkl ../data/b565_descent_zeros.json Z.pkl
# vacío y arranques en cinco sorteos:
$P b565_descent.py carry Z.pkl ../data/b565_degree9_cert_seed1_degree10.json.gz ../data/b565_degree9_three.json carry.jsonl 2000 2001 2002 2003 2004
# descensos (segundos; "chosen" = segunda columna; "- 240" = cuatro minutos primero sobre el up):
$P b565_descent.py descend Z.pkl carry.jsonl "draw 2000 | A" 2700 desc.jsonl
$P b565_descent.py seek Z.pkl carry.jsonl "draw 2000 | A" 1500 seek.jsonl
$P b565_descent.py seek Z.pkl carry.jsonl "draw 2001 | B" 900 seek.jsonl - 240
$P b565_descent.py seek Z.pkl carry.jsonl "draw 2002 | C" 900 seek.jsonl - 240
$P b565_descent.py seek Z.pkl seek.jsonl "draw 2000 | A" 600 seek2.jsonl chosen
$P b565_descent.py hop Z.pkl seek.jsonl "draw 2000 | A" 900 hop.jsonl
$P b565_descent.py hop Z.pkl seek2.jsonl "draw 2000 | A" 900 hop2.jsonl chosen
$P b565_descent.py cross Z.pkl hop.jsonl "draw 2000 | A" cross.jsonl 2001 2002
$P b565_descent.py jac Z.pkl carry.jsonl "draw 2000 | B" jac_vacuum.json
$P b565_descent.py jac Z.pkl hop2.jsonl "draw 2000 | A" jac_best.json
$P b565_descent.py table Z.pkl hop.jsonl "draw 2000 | A" table1.json
$P b565_descent.py store Z.pkl best.jsonl 2000 cert.json.gz
```

Datos: `data/b565_descent_zeros.json` (ceros), `b565_descent_points.jsonl` (todos los puntos certificados con sus vevs, por orden: arranques llevados, primer método, Gauss-Newton, segunda columna, patadas, otros sorteos), `b565_descent_jac_vacuum.json` y `…jac_best.json`, `b565_descent_table_column1.json` y `…column2.json`, `b565_descent_cert_draw2000.json.gz` con `b565_descent_check_draw2000.txt`, `b565_descent_five.json`. *Aviso sobre `points.jsonl`:* las líneas de los arranques y de los primeros descensos no llevan los seis sorteos de masas por separado (un fallo mío al escribir, corregido a media tarde); sí llevan las medianas.

Comprobaciones corridas: las de este informe y `ruff check` sobre los ficheros nuevos. No se ha corrido pytest ni Lean. Un proceso de cálculo a la vez, `nice -n 10`, memoria por debajo de 2,5 GB.

---

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/b565-degree9.md` (@ 729e9827), `reports/twist-phase.md` (@ 9da8d1e7), `b565_walk.py`, `b565_top_rule_walk.py`, `b565_top_rule_true.py`, `b565_top_rule_couplings.py`, `b565_degree9_{solve,three,count,check}.py`, `twist_phase_zeros.py`, y el programa de la regla de imágenes para cero y dos campos de giro (`e16b_couplings_zeros.py`, rama `e16b-couplings`). Lo único calculado antes de escribir esto es una cuenta de la tabla ya existente (cuántos términos de W hay por grado y por número de campos de giro); ningún descenso, ningún vacío.

**Lo que ya se sabe de esa cuenta** (tabla de la clase 18 con W hasta grado 10, 74 campos): los 21 cúbicos y los 62 cuárticos de W son exactos; no hay ningún cuártico de W sin valor. Los 36 cuárticos sin valor del contenido llevan un estado con oscilador (cuatro estados que no están entre los 74 campos); en la tabla solo tocan 3 términos de masa (2 de N N, 1 de L H_u N). W no tiene ningún término de grado 5 con cuatro campos de giro (8 sin giro, 2 con dos): la forma cerrada de cinco campos (cuatro T y un E) no se aplica a W en esta clase.

## 1. Coeficientes

* (a) **Cuárticos que faltan.** Se dice cuáles de los 36 entran en la tabla y si el método (que no trata estados de giro con oscilador) los da. Si no los da, quedan al azar y se cuentan.
* (b) **Regla de ceros.** Para cada término de la tabla de grado total ≥ 5 (W y tensores de masas, Yukawas y protón): con cero o dos campos de giro, la regla de imágenes (`Closure.zero`); con cuatro, la regla de sumas por nivel (`Levels.zero`). Por orden de grado, con un tope de tiempo total de 25 minutos y de 60 s por término; se dice hasta qué grado llegó y cuántos términos quedan sin mirar. Un término que la regla anula se quita de la tabla; las combinaciones invariantes ocultas de W se calculan otra vez sobre los monomios que quedan (una combinación que necesita un monomio nulo desaparece). La regla es una cota inferior de los ceros: «no cero por la regla» sigue siendo al azar.
* (c) **Valores exactos de cinco campos** (cuatro T y un E): se buscan en W y en los tensores; solo se calculan los repartos sin estado excitado donde la integral directa converge (el informe twist-phase no se fía de la continuación). Si no hay ninguno aplicable, se dice.
* (d) Se da la tabla: términos por grado, exactos, cero por regla, al azar. **Cinco sorteos** de los que quedan al azar (semillas 2000 a 2004 para grado ≥ 5 de W; los términos de masa, seis sorteos 100 a 105 como antes).
* (e) **Vacío de grado 10 otra vez:** el primer punto de `data/b565_degree9_cert_seed1_degree10.json.gz` se resuelve con la tabla nueva en cada sorteo (mínimos cuadrados en log v, apagando el campo más pequeño que sea factor de una ecuación que no cierre, como en `b565_degree9_solve.reduce`). Cuenta solo con V < 10⁻⁵⁰ en 113 bits (`sharp` + `fine`), residuo relativo < 10⁻⁹ en F y en D calculado en 113 bits, los 24 generadores ocultos y los 14 U(1) rotos, y masas contadas a orden consistente (grado total ≤ 10), con umbral de masa max(10⁻¹², 10 √V).

## 2. Los doce puntos y sus umbrales (fijados aquí)

Los de `b565_walk.points`, sin cambios, con las masas a orden consistente:

| nº | punto | pasa si |
|---|---|---|
| 2 | μ | μ ≤ 10¹⁰ GeV |
| 3 | H_u ligero es el del top | peso ≥ 0,9 |
| 4 | Q, d y octete extra con masa | ninguno por debajo del umbral de masa |
| 5 | e extra con masa | ninguno |
| 6 | L y triplete débil extra con masa | ninguno |
| 7 | fuerzas | fallo en 1/α ≤ 0,5 (un lazo más desplazamiento medio de dos, umbrales con las masas reales de los pares) |
| 8 | protón, dimensión 5 | log₁₀ m_S necesaria ≤ 10 |
| 9 | protón, dimensión 6 | log₁₀(ritmo / límite) ≤ 0 |
| 10 | jerarquía up | rango 3, charm/top ≤ 0,03 y up/top ≤ 10⁻³ |
| 11 | bottom/top | entre 10⁻³ y 0,1 |
| 12 | tau/bottom | entre 0,1 y 10 |
| 13 | neutrino más pesado | entre 0,03 y 0,5 eV |

Añadidos, que no cambian los doce pero se exigen para llamar a un punto «candidato»: **up/top ≥ 10⁻⁶** (el punto 10 de `points` da por bueno un up de 10⁻¹²; la falta señalada era justo esa), **y_t ≥ 0,4**, **mayor |vev| ≤ 0,5**. Un punto «pasa los doce» si los pasa en el primer sorteo de masas (semilla 100) y en al menos 4 de 6.

## 3. Cuenta en el conjunto plano

En el vacío certificado de grado 10 (y, si hay tiempo, al final del mejor descenso):
* direcciones planas reales = núcleo de la jacobiana de F y D (ecuaciones relativas, variables log v) menos las direcciones gauge; módulos complejos = la mitad.
* **Jacobiana de las doce cantidades contra las direcciones planas**, por diferencias finitas resolviendo otra vez tras cada paso (paso 0,03 en log v). Cantidades continuas: log μ, peso del top, log de la masa más ligera de los grupos 4, 5 y 6, fallo de fuerzas, log m_S de dimensión 5, log ritmo de dimensión 6, log up/top, log charm/top, log bottom/top, log tau/bottom, log neutrino; aparte log y_t. Se dan los valores singulares, el rango (corte 10⁻³ del mayor) de la matriz entera y de la restringida a las cantidades que fallan.
* **Qué puede decir la cuenta.** Los doce puntos son desigualdades: no gastan direcciones. La cuenta **excluye** solo si las cantidades que fallan dependen entre sí en el punto (rango menor que su número) *y* la misma dependencia se repite en los puntos de los descensos, de forma que la combinación fijada queda fuera de su ventana. Si el rango iguala o supera el número de cantidades que fallan, pasar todas a la vez **no está excluido por cuenta** (primer orden, local). Es *numerical*, no una demostración.

## 4. Descenso conjunto

* **Coste** (suma, cada término cero dentro de su ventana; q = cantidades de un sorteo de masas, semilla 100, a orden consistente):
  2·max(0, fuerzas − 0,5) + 0,7·max(0, dim5 − 10) + 0,5·max(0, dim6) + max(0, −6 − log up/top) + max(0, log up/top + 3) + 2·max(0, log(charm/top / 0,03)) + max(0, −3 − log bottom/top) + 2·max(0, log bottom/top + 1) + max(0, |log tau/bottom| − 1) + 0,5·[max(0, log(0,03/ν)) + max(0, log(ν/0,5))] + 0,6·max(0, log μ − 10) + 10·max(0, mayor |vev| − 0,5).
  Restricciones duras en cada paso aceptado: y_t ≥ 0,4, peso del top ≥ 0,9, ningún par sin masa más que al empezar, mayor |vev| ≤ 0,6, mismo número de campos encendidos, residuo relativo < 10⁻⁹.
* **Método:** el de `b565_degree9_three.descend` (gradiente por diferencias finitas, proyectado sobre las direcciones planas, resolver otra vez en cada paso, paso al azar cuando el gradiente proyectado no baja).
* **Arranques:** A = segundo punto de `data/b565_degree9_cert_seed1_degree10.json.gz` (fin del descenso anterior); B = primer punto del mismo fichero (vacío de grado 10); C = fin del «descent on forces» de `data/b565_degree9_three.json`. Cada uno se resuelve primero con la tabla nueva.
* **Desviación declarada de antemano:** el encargo pide una hora por sorteo; el presupuesto total son cuatro horas, así que: sorteo 0 desde A, 40 minutos; sorteo 1 desde B, 30 minutos; sorteo 2 desde C, 30 minutos. Sorteos 3 y 4: solo se resuelve y certifica en ellos el vacío y el mejor punto final (sin descenso largo). Si el tiempo no llega ni a eso, se dice.
* **Todo punto que se dé** lleva su certificado: V < 10⁻⁵⁰ en 113 bits, residuos relativos de F y D en 113 bits, generadores rotos, y las masas contadas otra vez a orden consistente en el punto certificado.

## 5. Tabla del mejor punto

Mejor = menor coste entre los finales certificados. Para él: cocientes de masas de quarks y leptones (seis sorteos de masas: mínimo, mediana, máximo), mezcla de quarks si sale sin más código (ángulos de la matriz entre los estados propios de up y down), μ, neutrinos, protón de dimensión 4, 5 y 6 (la paridad de materia exacta prohíbe la dimensión 4: se dice, no se calcula), fuerzas con las masas reales de los pares (el cálculo de `b565_walk.py`: un lazo más desplazamiento medio de dos lazos; se dice que no es una integración de dos lazos completa si no lo es), grupos ocultos que quedan, y el **número de cantidades elegidas a mano**: los módulos complejos del conjunto plano en ese punto, porque nada en el cálculo (supersimetría sin romper) los fija. Comparación con E62FC0CF2572 y con el punto antiguo del 28 con los números de sus informes, sin recalcular.

## 6. Veredicto

* **Vivo, candidato:** un punto certificado que pasa los doce con los añadidos de §2 en al menos dos sorteos de los coeficientes al azar. Es solo «candidato» hasta que un segundo código lo compruebe; se guarda con nombres de campo para `b565_degree9_check.py check`.
* **Abierto:** ningún punto pasa los doce, pero la cuenta de §3 no lo excluye y algún descenso seguía bajando al acabarse el tiempo, o quedan arranques sin probar.
* **En reserva:** los tres descensos se paran (cuatro intentos seguidos sin paso aceptado, incluidos los pasos al azar) con al menos dos puntos fallando en todos los sorteos, o las cantidades que fallan solo pasan con algún |vev| > 0,6; o la cuenta de §3 excluye.
* «No encontrado» no es «imposible»: una búsqueda vacía da como mucho «en reserva», nunca «apartado».

**Límites conocidos de antemano.** Un solo código y un solo autor. Los coeficientes de grado ≥ 5 que la regla no anula siguen al azar. La regla de ceros con campos E no tiene ningún cero comprobado por integración. Supersimetría sin romper, sin Kähler. Un proceso, `nice -n 10`, ≤ 2,5 GB, sin pytest ni Lean.
