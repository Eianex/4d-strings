# build-vac34: la cuerda 34 no tiene un vacío en la dirección buena

- **Qué se ha construido:** el entorno a un lazo de la dirección de la cuerda 34 donde la tercera familia va junta. Con masas exactas, con las fuerzas U(1) rotas y con el frenado de los campos que se hacen pesados.
- **Qué cambia:** *la 34 se cierra como vacío* y queda como modelo de cómo se ordenan las familias. La cuerda siguiente se elige con una condición más corta, sin la traza.
- **Nuevo:** las U(1) rotas curan al gemelo con color del top, y un escalar eléctrico no se cura con ningún reajuste. **Comprobación:** el argumento de los gemelos es el de build-vac24; el frenado usa la fórmula de build-stopfall.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18711 a R18714 y R18740 a R18749, solo propuestas. Un autor, sin lector. La sección A se escribió y subió antes de leer las masas exactas (424da10a).

## Para el propietario, por pasos

**Paso 1. La pregunta.** En la cuerda 34 hay una dirección, once campos neutros encendidos, donde el top va con el bottom y el charm con el strange. ¿Puede el universo quedarse ahí quieto?

**Paso 2. Qué hace falta.** Dos cosas. Que la energía tenga un punto más bajo en esa dirección. Y que ningún campo con color o con carga eléctrica quiera encenderse: si lo hiciera, el fotón o los gluones tendrían masa.

**Paso 3. El susto del top se cura.** Cada quark tiene gemelos sin espín. El gemelo con color de la Q del top era negativo, −0,052. Casi todo ese número viene de la *traza*: un empuje proporcional a las cargas U(1) del campo. Al encender los campos neutros, esas U(1) se rompen y se reajustan, y el empuje se compensa. En las direcciones probadas queda entre −0,004 y −0,019, y otros reajustes lo llevarían por encima de cero.

**Paso 4. Otro no se cura.** La Q del charm tiene un gemelo sin color, con *carga eléctrica uno*. Empieza en −0,048. Su empuje no viene de la traza, sino de dos sitios que ningún reajuste toca:

- las fuerzas que la cuerda perdió al girar: −8 unidades;
- los escalares de los cajones impares: −13 unidades.

He buscado el mejor reajuste posible de todas las U(1) a la vez. Lo más alto que llega es −0,023. Se encendería, y el fotón tendría masa.

**Paso 5. Tampoco hay fondo.** La energía baja sin parar a lo largo de la dirección. Y muy pronto, con suma de φ² = 0,061 M_s², cae un escalar de los cajones impares. Hasta ahí no hay mínimo.

**Paso 6. Las fuerzas.** Con lo que queda en la dirección, las tres no se juntan. Haría falta una pareja Q más de las que hay.

**Paso 7. Qué decisión permite tomar.** La 34 deja de ser candidata a vacío. Su orden de familias sigue siendo el modelo a repetir. Para la siguiente cuerda ya sabemos qué mirar antes de gastar: los gemelos con carga eléctrica de las Q ligeras, sin contar la traza.

## A. Antes de mirar números

**A1. Condiciones de paso.** Unidades: g² M_s². La dirección es la de 11 campos de build-free70.

1. *Ningún escalar con color, carga eléctrica o fuerza débil, salvo Higgs, tiene masa² negativa en la dirección.* Cuenta la masa del origen más lo que cambian los campos encendidos, a un lazo. Entre −0,004 y +0,004, sin decidir.
2. *La energía tiene un mínimo* a lo largo de la dirección con suma de φ² menor que 0,89 M_s² (donde cae un escalar impar).
3. *Un solo H_u negativo o casi cero*, y no antes que los neutros.
4. Las fuerzas se cruzan con el contenido que queda de verdad, o digo cuánto falta.

Si falla 1 sin remedio, la 34 se cierra como vacío y queda como modelo de las familias.

**A2. Qué tiene masa a nivel árbol, a mano.** Cada escalar es gemelo de un fermión con las mismas cargas ocultas, y los campos neutros no distinguen a los gemelos (build-vac24, A3). Luego:

- el escalar gemelo de un fermión casado recibe la misma masa² positiva;
- el gemelo de un fermión ligero se queda en *cero*.

Los tres Q ligeros son netos: cuatro Q menos una anti-Q. Ningún producto, de ningún orden, puede casarlos. **Sus gemelos, tres escalares tipo u y tres tipo e, tampoco pueden recibir masa a nivel árbol, ni ahora ni con más campos.** Lo mismo para los gemelos de u, de e y de los d y L netos. Solo el lazo decide su signo. `symbolic`, con D = 0 y F = 0.

**A3. Qué hace el lazo lejos del origen.** La masa a un lazo tiene dos partes:

- la que viene de las vibraciones de tamaño M_s: es la masa del origen. *No desaparece al encender campos*, porque esas vibraciones siguen ahí;
- la de los campos que se hacen pesados con M_i = λφ, menor que M_s. Al hacerse pesados cambian su parte en −M_i² · log(M_s²/M_i²) si son bosones y en + si son fermiones.

La segunda lleva un factor g²φ²/M_s² respecto a la primera. Con φ² por debajo de 0,89 y g² cerca de 0,4, es menor que la primera salvo que haya muchos campos pesados acoplados. *Apuesta: no basta para levantar −0,05.*

## B. Masas exactas en el origen

Leídas de build-exact24 (rama build-noexo, 4c6d4818); no se ha integrado nada nuevo. `numerical`, un lazo, malla 6 × 12. Unidades g² M_s².

| escalar | regla | exacta |
|---|---:|---:|
| gemelo con color de la Q del top (u1) | −0,0464 | **−0,0523** |
| gemelo eléctrico de la Q del top (e1) | −0,0464 | −0,0540 |
| gemelo eléctrico de la Q del charm (e2) | −0,0450 | **−0,0476** |
| los demás gemelos tipo u, e y Q | | +0,002 a +0,022 |
| los siete gemelos tipo d | | +0,012 a +0,050 |
| H_u de la dirección (H_u 3) | | +0,0169 |
| H_d de la dirección (H_d 5) | | −0,0035 |
| el H_u más bajo (H_u 0) | | −0,0707 |

Los 11 campos: 0 +0,041; 3 +0,028; 12 +0,022; 14 +0,039; 40 −0,016; 102 −0,059; 105 −0,031; 155 −0,020; 187 −0,046; 202 −0,036; 226 +0,004.

**La dirección sí empieza sola.** Con D = 0 y cada campo al menos 1/100 del total, la masa² media va de −0,0077 a +0,0040 según el reparto. Con la regla salía de −0,001 a +0,0066. *Corrige el hecho (ii) del encargo.*

## C. La traza se compensa; lo demás no

**C1. A mano.** En un punto quieto, cada campo encendido k cumple m_k² + p_k·D = 0. Aquí p_k es su lista de cargas U(1), y D el reajuste de las U(1) rotas. Cualquier otro escalar tiene entonces m² + p·D. La traza es una pieza de la forma p·X. Si las U(1) de X están rotas, D = −X la borra *en todos los campos a la vez*. Las otras tres piezas (fuerzas, productos, impares) no tienen esa forma en general. `symbolic`

**C2. Las piezas.** Unidad: g² M_s²/48π² = 0,00211 g² M_s². `numerical`, regla de orden doce.

| escalar | fuerzas | productos | traza | impares | suma | exacta |
|---|---:|---:|---:|---:|---:|---:|
| u1, top, con color | 0 | −4 | **−18** | 0 | −22 | −24,8 |
| e1, top, eléctrico | −8 | +4 | **−18** | 0 | −22 | −25,6 |
| e2, charm, eléctrico | **−8** | 0 | 0 | **−13,3** | −21,3 | −22,6 |
| H_u 3 | −2 | 0 | +12 | 0 | +10 | +8,0 |

**C3. Con las U(1) reajustadas.** Las cargas del conjunto tienen rango 9. D por mínimos cuadrados, con masas exactas del origen. Dos direcciones de build-free70:

| escalar | origen | 11 campos | 12 campos |
|---|---:|---:|---:|
| u1 | −24,8 | −9,2 | −7,9 |
| e1 | −25,6 | −10,1 | −8,7 |
| **e2** | −22,6 | **−24,1** | **−27,9** |

*Límite:* las 11 ecuaciones no se cumplen a la vez; sobran hasta 8 unidades. El origen de la dirección no es un punto quieto. Por eso hace falta C4.

**C4. El mejor D posible.** Programa lineal sobre *todas* las D que sienten los neutros. Pido que ningún neutro quede por debajo de −8,9 unidades. Es lo menos exigente que tiene solución: pedir que todos sean ≥ 0 es imposible. `numerical`, con su certificado de dualidad.

| escalar, mirado solo | lo más alto que llega |
|---|---:|
| u1 | +4,9 |
| e1 | +4,0 |
| Q0 | −4,1 |
| u3, e3 | −4,7 |
| **e2** | **−11,1** (−0,023 g² M_s²) |

Con el margen de 8,9 puesto a favor, e2 sigue negativo. También Q0, que tiene color y es gemelo de un u ligero: −0,009. Es un aviso más débil, porque está a dos o tres unidades del error. Con los 21 a la vez, el peor también es e2. El frenado de D2 mueve los gemelos una o dos unidades, no once.

**C5. ¿Hay un producto que lo cure?** No. e2 es gemelo de una Q que queda ligera, y por A2 no recibe masa de árbol a ningún orden con D = 0 y F = 0. Si esa Q se casa, e2 sube, pero se pierde una familia.

## D. Lejos del origen

**D1. Cómo se calcula.** Cada pareja que se hace pesada deja de dar su parte. Uso la fórmula de build-stopfall (rama build-pure, 7ebeff76; deducida a mano allí, sin lector), g² = 0,39 y signos de los acoplos al azar, una semilla. Entran fermiones, escalares pares y bosones de las U(1). `heuristic`

**D2. Lo que sale.**

| | 11 campos | 12 campos | 11 campos, sin dejar caer los impares |
|---|---:|---:|---:|
| punto más bajo, suma de φ² en M_s² | 0,89 (el tope) | 0,89 (el tope) | 0,061 (el borde) |
| energía ahí, unidades de g² M_s⁴/48π² | −2,66 | −2,51 | −0,24 |
| e2 ahí, con D | −22,0 | −17,5 | −22,4 |
| u1 ahí, con D | −6,7 | −1,7 | −7,2 |

- *No hay mínimo por debajo de 0,89.* La energía baja siempre: −0,39 en 0,1; −1,10 en 0,3; −1,98 en 0,6.
- En el reparto que la energía prefiere, un escalar impar cae ya en 0,061. El 0,89 era el mejor reparto, no el que elige la cuerda.
- Cuatro campos (3, 14, 105 y 202) se quedan en el valor más pequeño que les dejo. El 3, el 14 y el 202 quieren apagarse.
- Los escalares impares se hacen pesados o caen, pero no sueltan a e2: su empuje pasa de −13,3 a −11,4.

*Lo que no se ha hecho:* seguir la caída más allá de 0,89, ni encender a la vez los impares.

## E. Las fuerzas con lo que queda

Un lazo, k_Y = 5/3, de M_Z a 3,3 · 10¹⁷ GeV, sin umbrales de la cuerda. Masas por encima de 1 TeV, libres. `numerical`

| lo que puede ser ligero | desacuerdo mínimo en 1/α |
|---|---:|
| 2 parejas d y 1 pareja L | ± 6,1 |
| además 6 Higgs y la pareja (3,2) de las fuerzas perdidas | ± 6,1 |
| además la pareja Q | ± 1,9 |

Con *dos* parejas Q y dos parejas d se cruzan justas: 1/α ≈ 32, con las Q en promedio a 0,72 del recorrido logarítmico y las d a 0,83 (tres ecuaciones, a mano). Falta, pues, una pareja Q entera. Son masas elegidas, no deducidas.

## F. Muon y primera familia

*No hecho.* El encargo pide parar si la condición 1 falla. Sigue en pie lo de build-free70: con un H_d mezcla de dos, tau y muon salen del mismo orden.

## G. Qué pedir a la siguiente cuerda

La condición de build-twinlaw para el gemelo de una Q ligera era: fuerzas + productos + traza + impares > 0. En un vacío con las U(1) rotas, la traza sobra:

**fuerzas + productos + impares > 0, para cada gemelo de un fermión ligero.** `heuristic`: supone rotas las U(1) de la traza, y un punto quieto.

Con cada pareja de escalares de más valiendo +2 y cada pareja de fermiones −2:

- *u1, el del top con color:* fuerzas + productos = −4. Le faltan más de dos parejas de escalares netas.
- *e2, el eléctrico del charm:* −8 de fuerzas. Los impares suman −15 de contactos negativos y +1,7 de positivos. Sin los negativos quedaría en −6,3: harían falta además cuatro parejas de escalares.

Los gemelos tipo e son los más difíciles: sin color ni fuerza débil, tienen menos fuerzas que los levanten. *Se miran primero.*

## H. Condiciones y apuestas

| de A | resultado |
|---|---|
| 1. ningún escalar cargado negativo | **falla**: e2, −0,023 en el mejor caso |
| 2. mínimo por debajo de 0,89 | **falla** |
| 3. un solo H_u negativo, y no antes que los neutros | **falla**: H_u 0 (−18,9) y H_u 3 (−13,0) en el punto de D2 |
| 4. fuerzas | no se cruzan; falta una pareja Q |
| apuesta: los pesados no bastan para levantar −0,05 | acierto: una o dos unidades |
| lo que no vi | que las U(1) rotas sí levantan al gemelo del top, unas 16 unidades |

## I. Límites

- Masas de una sola malla (6 × 12) para estos escalares. En las que build-exact24 repitió, el cambio fue de 0,001 como mucho, media unidad. No decide e2; u1 y e1 quedan *sin decidir*.
- C4 usa masas del origen. No incluye términos de cuarto orden entre e2 y los campos encendidos a un lazo.
- D usa una fórmula sin lector y una semilla. El «no hay mínimo» vale hasta 0,89.
- Solo se cierra *esta* dirección y las que dejan ligera la Q del charm del cajón 4. Otra elección de qué tres Q quedan ligeras no se ha buscado: en los productos contados en build-free70, la anti-Q solo se lleva a Q0 o a Q3, y e2 queda.
- De las 32 frases: se usa «ninguna fuerza de más» como preferencia, no como filtro. La que rompe la 34 es la de un vacío que no rompa la carga eléctrica.

## J. Títulos propuestos para el registro

- **R18711** `symbolic`: en un punto quieto con las U(1) de la traza rotas, la pieza de traza desaparece de la masa de todos los escalares a la vez.
- **R18712** `numerical`: en la 34, ningún reajuste de las U(1) sube al gemelo eléctrico de la Q del cajón 4 por encima de −0,023 g² M_s², con los neutros en ≥ −8,9 unidades.
- **R18713** `numerical`: con masas exactas, la dirección de 11 campos de la 34 empieza sola para parte de los repartos: media de −0,0077 a +0,0040.
- **R18714** `heuristic`: la energía de la 34 no tiene mínimo en la dirección por debajo de 0,89 M_s²; un escalar impar cae en 0,061 en el reparto preferido.
- **R18740** `numerical`: con 2 parejas d, 1 pareja L y 1 pareja Q las fuerzas no se cruzan (± 1,9); con dos parejas Q, sí.
- **R18741** `heuristic`: condición para la cuerda siguiente, fuerzas + productos + impares > 0 en los gemelos de fermiones ligeros.

**Línea para el mapa:** 34, *cerrada como vacío* (un escalar eléctrico negativo, sin remedio), *modelo* del orden de familias.

## K. Paso siguiente

En las cuerdas ya contadas de build-freeweak, calcular con `pieces` los gemelos tipo e de cada Q y quedarse con las que tengan tres Q ligeras posibles con fuerzas + productos + impares > 0. Después, la regla de las familias cruzadas de build-free70. Las dos son cuentas de segundos, sin integrar masas.

Programa: `scripts/build_vac34.py`. Salidas: `data/build_vac34.txt`.
