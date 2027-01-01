# build-vac24: ¿acaba la cuerda N24 en nuestro contenido?

- **Qué se ha construido:** las direcciones de N24 con D = 0 y F = 0 que casan casi todo lo que sobra, con ceros y tamaños reales, y las masas de las tres familias en potencias de un solo tamaño e.
- **Qué cambia:** N24 no puede acabar en *exactamente* nuestro contenido a nivel árbol. Lo mínimo alcanzado es un H_u, una pareja d de más, una pareja L de más y cuatro H_d. La segunda familia sí sale: top 1, charm e, bottom 1, strange e, con un solo Higgs de cada clase. Pero sale *cruzada*: el top va con el strange y el charm con el bottom.
- **Nuevo:** el arrastre "H_u ligero = pareja d ligera" aplicado a N24, las direcciones y las potencias. **Comprobación:** que las dos matrices son iguales, contado en tres cuerdas.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18666 a R18669 y R18690 a R18699, solo propuestas. Un autor, sin lector; nivel árbol salvo donde se dice.

N24 es la cuerda 24 de la lista de build-freeweak (red N(E6⁴) menos una SU(3), giro (1, 7, 4)/12). No es la 24 de las 115. Si N24 pasa o no en su origen lo decide build-exact24, que no había terminado al cerrar esta pasada.

## Para el propietario, por pasos

**Paso 1. De dónde partimos.** N24 da nuestras tres familias con una sola operación. También da partículas de más: dos parejas de Q, ocho de quarks tipo d y cinco de leptones L. Una "pareja" es una partícula y otra con cargas opuestas. Juntas pueden ganar una masa enorme y desaparecer de nuestro mundo.

**Paso 2. Cómo se casan.** Se enciende un campo neutro, como el Higgs pero sin carga para nosotros. Si el producto pareja · pareja · campo está permitido, la masa es el valor e de ese campo. Si hacen falta dos campos, la masa es e². Con e = 0,1 salen 0,1 y 0,01.

**Paso 3. El obstáculo.** En N24 cada Higgs tiene un gemelo con color: un quark de tipo d. Los campos neutros no distinguen a los gemelos. Por eso la resta sale igual para los dos:

- 8 Higgs H_u menos 7 casados = 1 ligero. Es el que necesita el top.
- 8 parejas d menos 7 casadas = 1 ligera. Esta sobra.
- 11 Higgs H_d menos 7 casados = 4 ligeros.

Si casamos las ocho, desaparece la pareja d, pero también el Higgs del top. No hay término medio a este nivel.

**Paso 4. Lo que sí sale.** Hay 15 parejas de más. Con 11 campos encendidos se casan 13: las 2 Q, 7 de las 8 d y 4 de las 5 L. Queda un H_u, y es justo el del top, sin elegirlo.

**Paso 5. Las familias.** Con 12 campos las masas salen así:

| | tercera | segunda | primera |
|---|---:|---:|---:|
| arriba | top 1 | charm e | up 0 |
| abajo | bottom 1 | strange e | down 0 |
| leptones | tau e | muon e | electrón 0 |

El strange sale más ligero que el bottom, como queríamos. El muon no sale más ligero que el tau. El cero significa "nada hasta ocho campos".

Basta un solo Higgs H_u y un solo Higgs H_d.

**Paso 6. El defecto.** Las familias salen cruzadas. El top comparte doblete con el strange, y el charm con el bottom. En la naturaleza es al revés: el top va con el bottom casi siempre. No es cuestión de tamaños: las cargas prohíben el término que los uniría, al menos hasta siete campos.

**Paso 7. Qué hacemos con esto.** La pareja d de más solo puede irse por algo que distinga a los gemelos. Hay dos candidatos: los efectos de un lazo y los escalares de los cajones impares, que no tienen gemelo. Ese es el siguiente cálculo.

## A. A mano, antes de buscar

La lista de campos y los productos de tres salen de `build_vac24.py fields 24` (`numerical`). Lo demás se deduce de ella.

**A1. Lo que hay de más.** Fermiones con sus antipartículas:

| | campos | parejas de más | casadas con un solo campo neutro |
|---|---:|---:|---:|
| Q | 5 − 2 | 2 | 2 |
| u | 3 − 0 | 0 | |
| d | 11 − 8 | 8 | 4 |
| L | 8 − 5 | 5 | 0 |
| e | 3 − 0 | 0 | |

Hay 84 campos neutros. No hace falta romper ninguna fuerza nuestra: los neutros solo sienten dos SU(2) ocultas y las U(1).

**A2. Los gemelos del Higgs.** Es la ley de build-weakthree, aplicada aquí. Los escalares dobletes y los quarks tipo d tienen la misma lista de sitios y cargas ocultas:

| escalar | fermión | cuántos |
|---|---|---:|
| H_u | ~d | 8 y 8 |
| H_d | d | 11 y 11 |

**A3. Por qué no se separan. El corazón.**

1. El operador que cambia un gemelo por otro es G = E_X · S: cambia color por fuerza débil y, a la vez, bosón por fermión. Conmuta con la operación de la cuerda.
2. Un campo neutro no siente X: p · X = 0. Entonces E_X lo anula.
3. Por tanto G también anula el valor del campo encendido. *Encender neutros no rompe G*, sean cuantos sean y a cualquier orden en ellos.
4. La matriz de masas de (H_u, H_d) y la de (~d, d) son entonces *la misma matriz* M, de 8 × 11, a nivel árbol.

Si su rango es r:

| quedan ligeros | número |
|---|---:|
| H_u | 8 − r |
| ~d, es decir, parejas d de más | 8 − r |
| H_d | 11 − r = 3 + (8 − r) |
| d | 11 − r |

- **Un H_u ligero arrastra una pareja d ligera.** r = 7.
- **Siempre quedan al menos tres H_d ligeros.** Son los gemelos de nuestros tres quarks d. No depende de la dirección: es una resta, 11 − 8 = 3.
- Con r = 8 los quarks d son solo los tres nuestros, pero no queda H_u, y el top se queda sin masa a nivel árbol.

*Conclusión a mano: N24 no puede acabar en exactamente nuestro contenido a nivel árbol.* En la 73 había una pérdida extra, porque romper la SU(3) débil gastaba un doblete. Aquí no se rompe nada, y no hay ni esa ayuda. `symbolic`, suponiendo lo deducido en build-twinlaw para G.

**A4. Salidas posibles.**

| salida | ¿en N24? |
|---|---|
| encender un campo que sienta X | tendría color o fuerza débil: no |
| encender escalares de los cajones impares, que no tienen gemelo | G ya no los anula; los neutros para nosotros sienten otras fuerzas ocultas. Abierta |
| correcciones de un lazo | sí: no hay supersimetría, y G no es simetría del lazo |
| F distinto de cero | rompe la igualdad, pero el vacío deja de ser estable a árbol |

**A5. ¿Cuántas L deben quedar?** Aquí los Higgs son escalares y las L de más son fermiones: *no comparten cuenta*. Ninguna pareja L hace falta. Las cinco deben casarse. Su gemelo es el escalar d con color: si una pareja L queda ligera, también un triplete escalar de más.

**A6. Los gemelos de nuestras familias.** Los tres Q, u, d, L, e ligeros traen escalares sin masa a árbol: 3 con las cargas de Q, 3 de u, 3 de d, 3 de e, y los 3 H_d. *Con color hay 3 + 3 + 3.* Su signo lo decide el lazo. Es el peligro principal.

**A7. El top, dicho ya.** El único producto es Q(plano 3) · u(plano 1) · H_u(plano 2). El gemelo de ese H_u es el ~d del plano 2, y a primer orden *ningún* campo neutro lo casa. Entonces el Higgs del top se queda ligero solo, sin elegirlo, mientras no lo case un producto más alto. Su pareja d también.

**A8. Apuestas.**

- Las cinco parejas L se casan con productos de cuatro o cinco campos: ~L(cajón 6) y L(cajón 4) tienen las mismas etiquetas ocultas (2, 2), y falta compensar solo U(1).
- El charm saldrá con dos o más campos de más.
- Strange y bottom al mismo orden: sí, porque los tres H_d ligeros son gemelos de los tres d y todos acoplan.

**Qué lo desmentiría:** una dirección con rangos distintos para las dos matrices; un H_d menos que 3.

## B. Las dos cuentas, comprobadas

`build_vac24.py twin` compara, campo a campo, sitios, cargas ocultas y U(1) de cada escalar con los de su fermión. `numerical`.

| | N24 | 34 | 8 |
|---|---:|---:|---:|
| H_u = ~d | 8 | 6 | 5 |
| H_d = d | 11 | 9 | 8 |
| H_d − H_u | 3 | 3 | 3 |
| escalar d = L, escalar ~d = ~L | 8 y 5 | 7 y 4 | 6 y 3 |
| fermiones de la fuerza perdida | 12 | 12 | 12 |

*Todas iguales.* Así que el resultado de A3 vale para las tres: ninguna acaba en exactamente nuestro contenido a nivel árbol.

Los 12 fermiones de la última fila son la pareja (triplete, doblete) con cargas eléctricas 1/3 y 4/3. Son los compañeros de la fuerza que la operación ha quitado. No tienen masa a árbol.

## C. Direcciones con D = 0 y F = 0

**Cómo.** Programa entero exacto. Pide D = 0 con tamaños positivos y que ningún producto de hasta seis escalares dé F distinto de cero. *No se usan cancelaciones entre productos.* El candado SU(6) × SU(2) queda entero: ningún campo encendido lo siente.

| qué se pide | campos | queda de más | (H_u, H_d) |
|---|---:|---|---:|
| las 2 Q | **4**, el mínimo | 6 d, 5 L | (6, 9) |
| las 5 L | 10 | 2 Q, 2 d | (2, 5) |
| las 2 Q y las 5 L | 13 | 2 d; ninguna U(1) | (2, 5) |
| las 2 Q, las d menos la del top, y L | **11** | 1 d, 1 L | **(1, 4)** |

- La dirección de 11: `24, 27, 57, 58, 75, 76, 141, 142, 170, 219, 220`. Quedan cuatro U(1) de más.
- El 4 es mínimo demostrado. *El 11 no*: el programa no cerró la cota.
- **Las 14 que no son la pareja del top, a la vez** (2 Q, 7 d, 5 L), con productos de hasta cuatro: *no existe ninguna*, demostrado dentro de las condiciones de arriba. Con productos de hasta seis se paró por reloj, sin decidir.
- No se ha encontrado ninguna dirección con las ocho parejas d casadas. Con masas de hasta cuatro campos, el reloj paró sin decidir.
- En las 17 direcciones con charm halladas (`hunt`) sobran *siempre* una d y una L.

**Por qué el Higgs del top se salva solo.** La pareja de ese H_u no tiene ningún producto de tres. Con cuatro tiene varios, pero no hace falta encenderlos.

**No mirado:** F = 0 por cancelación entre productos, más de seis escalares, direcciones que rompan el candado y los cajones impares.

## D. Masas en potencias de e

Todos los tamaños valen e por una constante; cada acoplo permitido, por un número al azar entre 1/2 y 3/2. Se lee solo la potencia. *No hay ajuste.*

**Dirección de 12 campos:** `17, 24, 27, 57, 58, 75, 76, 142, 164, 170, 219, 220`. Deja lo mismo que la de 11: una d y una L de más, un H_u, cuatro H_d.

| | valores |
|---|---|
| arriba | 1, e, nada |
| abajo, con un solo H_d | 1, e, nada |
| leptones, con el mismo H_d | e, e, nada |
| parejas Q | e, e |
| parejas d | e cuatro veces, e² tres veces |
| parejas L | e² cuatro veces |

*Charm.* El campo 142 o el 164 une una Q o una u de la segunda familia con el mismo H_u. Es la misma potencia que la pareja Q.

**Qué Higgs de abajo hace falta.** Los cuatro H_d ligeros no dan lo mismo. Si se enciende uno solo, en cinco elecciones al azar y en dos direcciones distintas:

| H_d encendido solo | masa² en el origen | abajo | leptones | el bottom, con |
|---|---:|---|---|---|
| mezcla de los números 4, 5 y 7 (cajón 4) | entre −0.005 y −0.023, según tamaños | **1, e, nada** | **e, e, nada** | la Q del charm |
| número 2 (cajón 4) | −0.018 | 1, nada, nada | nada | la Q del charm |
| número 0 (cajón 6) | +0.004 | e, nada, nada | nada | *la Q del top* |
| número 8 (cajón 2) | +0.030 | e, nada, nada | nada | la Q del charm |

- **Un solo H_d, la mezcla, da toda la tabla.** No hacen falta varios, y se evita que varios Higgs cambien un sabor por otro.
- La mezcla y el número 2 son los dos más bajos en el origen. Cuál gana no está decidido: depende de los tamaños y cabe en el margen de la regla.

**El defecto: familias cruzadas.** Se ve a mano en la lista de productos, con ese H_d:

| Q | arriba | abajo |
|---|---|---|
| plano 3 | top, orden 1 | d número 0, orden **e** |
| plano 2 | charm, orden e | d número 2, orden **1** |

- El doblete del top lleva el strange, y el del charm lleva el bottom. El solape top-bottom es *cero*, no pequeño, con hasta siete campos.
- La Q del top tiene su propio término de bottom a orden cero, pero usa el d y el H_d número 1 (cajón 6). Ese d se ha casado, y con él su gemelo.
- Con varios H_d a la vez el solape sube a orden e. Tampoco basta.
- *Salida que queda:* que la mezcla ligera no contenga el H_d número 7. Entonces el bottom del charm baja de orden 1 a orden e.
- Exigir que se case la d número 8: *no hay dirección*, demostrado (con las dos Q casadas, charm a un campo y masas de hasta cuatro).
- Exigir que se case la d 2 o la 7: sin decidir, por reloj.

## E. Los escalares con color que son gemelos de nuestros quarks

A árbol, en estas direcciones su masa es cero: es la de su fermión ligero (A3). El signo viene del lazo. Regla de orden doce en el origen, en g²M_s²:

| escalar | gemelo de | masa² |
|---|---|---|
| tipo Q | los tres u | +0.037, +0.025, +0.025 |
| tipo u | las tres Q | +0.022, +0.017, **−0.008** |
| tipo d | las cuatro L | +0.016, +0.027, +0.013, +0.013 |

- **Nueve de diez son positivos.** El décimo, −0.0084, son 4 unidades de g²M_s²/48π². El margen es 8 unidades, 0.017: *sin decidir*.
- También están dentro de ese margen cuatro de los positivos: +0.0155, +0.0127 dos veces y +0.0169 por los pelos.
- El Higgs más bajo de todos es *el del top*, con −0.066. El neutro más bajo tiene −0.046. Eso es una alerta para el paso 1 de N24, y lo decide build-exact24.

Estos son valores en el origen. Con los campos encendidos pueden cambiar.

## F. Tamaños posibles

Los 96 escalares impares sienten nuestras fuerzas y el candado. Si uno se hace negativo, se rompe lo que no queremos. Empiezan entre +0.0007 y +0.048. `numerical`, con la regla y el contacto a primer orden en φ²:

| dirección | suma de φ² hasta que cae un escalar impar |
|---|---:|
| un solo campo de los que empujan con −0.33 | 0.002 |
| 11 campos | 0.047 |
| 12 campos, la de la tabla de masas | **0.025** |
| 12 campos, otra (`16, …, 197, …`) | 0.042 |
| 13 campos, sin strange ni tau | 0.39 |

Cada campo lleva al menos 1/100 de la suma. Son los *mejores* repartos.

- El tamaño buscado era 0.13 M_s². Las direcciones que dan la segunda familia se quedan en un tercio o menos. *No llegan.*
- La que llega pierde la segunda familia de abajo.
- El +0.0007 está dentro del error de la regla. Con 0.002 más o menos, estos límites cambian mucho. *La comparación vale como aviso, no como veredicto.*

## G. Si N24 cae: las otras siete

Qué tops hay con cada H_u, sin campos encendidos. `numerical`, `lifts N 1 0`:

| cuerda | tops a orden 1 con un solo H_u | segunda familia de arriba a orden e |
|---|---|---|
| 34 | uno, con cada uno de dos H_u | sí, con el H_u del plano 3 u otro del cajón 6 |
| 30 | uno | sí |
| 26 | uno, con cada uno de cuatro H_u | sí |
| 8, 5, 6 | **dos iguales**, o ninguno | no aplica |
| 0 | ninguno | el primero ya sale a orden e |

- **34** es la mejor suplente. Su Q del top conserva tres términos de bottom a orden cero, así que la mezcla podría salir bien.
- Una dirección de 34 con el H_u correcto ya existe, con 11 campos: top 1, charm e, dos leptones a orden e, una d y una L de más. *Abajo no sale ninguna masa.* No se ha buscado más.
- **8 no debe ir segunda.** Con un solo H_u, dos tops pesan lo mismo, salvo que al casar la pareja Q se pierda uno. Propongo el orden 34, 30, 26.
- En las ocho vale el mismo obstáculo si sus dos matrices son iguales; comprobado en N24, 34 y 8.

Son productos permitidos. Falta ver qué mezclas quedan ligeras en cada una.

## H. Mis apuestas de A8

| apuesta | resultado |
|---|---|
| las cinco L se casan con cuatro o cinco campos en total | sí: las cinco, con productos de cuatro |
| charm con dos o más campos de más | **no**: basta uno |
| strange y bottom al mismo orden | **no** en la dirección de 12: 1 y e |
| siempre al menos tres H_d | sí en todas las direcciones |

## I. Límites

- Nivel árbol; el lazo solo entra por la regla, en el origen.
- Los acoplos permitidos por cargas se toman como distintos de cero, sin calcular su tamaño.
- F = 0 sin cancelaciones y solo hasta seis escalares. Un producto de siete podría levantar la dirección.
- Las potencias usan un tamaño común; los repartos de F concentran el peso en dos campos. *No se ha comprobado que los dos a la vez den las mismas masas.*
- Cinco elecciones al azar para las dos direcciones de 12 campos; dos o tres para las demás.
- Frases de las 32: se incumple, a nivel árbol, la de "exactamente nuestro contenido", por una pareja d y una L. Se incumple también la mezcla top-bottom.

## J. Títulos propuestos

- **R18666** `symbolic`: en N24 encender campos neutros no separa al Higgs de su gemelo con color: cada H_u ligero trae una pareja d ligera, y siempre quedan al menos tres H_d.
- **R18667** `numerical`: N24 tiene direcciones con D = 0 y F = 0 hasta seis escalares y el candado entero que dejan un H_u, cuatro H_d, una pareja d y una L de más.
- **R18668** `numerical`: en N24, con masas de hasta cuatro campos y sin cancelaciones, no se pueden casar a la vez las 2 Q, las 5 L y las 7 d que no son la del top.
- **R18669** `numerical`: dirección de 12 campos con top 1, charm e, bottom 1, strange e, tau y muon e; primera familia sin masa hasta ocho campos.
- **R18690** `numerical`: en esas direcciones un solo H_d da bottom, strange, tau y muon, pero con las familias cruzadas: el top va con el strange y el charm con el bottom.
- **R18691** `numerical`: de los diez escalares con color gemelos de nuestros fermiones ligeros, nueve son positivos en el origen y uno queda sin decidir.
- **R18692** `numerical`: entre las ocho cuerdas de build-freeweak, N24, 34, 30 y 26 tienen un solo top a orden cero con un H_u; 8, 5 y 6 tienen dos iguales; 0, ninguno.

R18693 a R18699 quedan libres.

## K. Siguiente paso exacto

Calcular a un lazo la masa de la pareja d de más y la de su gemelo H_u en la dirección de 12 campos, con las cargas que los distinguen: color contra fuerza débil. Si la pareja d gana masa y el H_u no, N24 se acerca a nuestro contenido. Si build-exact24 descarta N24, hacer lo mismo en la 34, buscando antes una dirección con el H_u del plano 3 y masas abajo.

Datos: `agents/opus-5.5-high/data/build_vac24.txt`. Cálculo: `agents/opus-5.5-high/scripts/build_vac24.py`.
