# build-m73 · M73 muere en el top, y una regla dice por qué

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17997 a R17999 y R18020 a R18022, solo propuestas. Un autor, un proceso cada vez, nivel árbol; sin pytest ni Lean.

**Qué se construye:** la matriz exacta de los quarks de tipo u de M73, y la regla de las copias que decide cuántos tops salen con el giro (1,1,2)/6.

**Qué cambia:** M73 deja de ser candidata: sus dos quarks pesados pesan *lo mismo*, sea cual sea la mezcla del Higgs. Desde ahora se puede saber antes de calcular ninguna masa: el Higgs ligero tiene que ser el campo con dos copias.

**Nuevo y comprobación:** *Nuevo*: la regla 2 · 2 · 1 y la muerte de M73. *Comprobación*: que cada acoplo de tercios vale g. *Elegido*: nada.

## En una página

**1. Lo que estaba en juego.** M73 tenía casi todo: tres familias, una SO(8) oculta sin materia, k_Y = 5/3 y las fuerzas de acuerdo con el freno desde 2·10⁷ GeV. Faltaba una cosa: tenía dos quarks pesados. En la naturaleza, el charm pesa unas 0,003 veces el top a la escala de la cuerda.

**2. Qué son los dos.** La tercera parte de una vuelta deja a cada partícula sentada en un punto fijo. Para ciertas cargas hay dos sitios equivalentes, que llamo A y B. Para otras hay uno solo.

- Q pesada: dos copias, Q_A y Q_B.
- u pesada: dos copias, u_A y u_B.
- El Higgs que se une a ellas: una sola copia, H.

**3. El acoplo.** Solo cierran dos uniones, con el mismo tamaño y signo contrario:

W = g H (Q_A u_B − Q_B u_A)

Es la combinación que no cambia si giramos A y B entre sí. Al dar valor a H, cada unión da una masa g H. *Las dos masas son iguales.* El cociente es 1, no 0,003.

**4. ¿Depende de la mezcla del Higgs?** No. De los cinco H_u, solo uno se une al primer orden a Q y u. Si el Higgs ligero lleva una parte c de ese campo, las dos masas se multiplican por c. No hay ningún número que elegir.

**5. ¿Pueden arreglarlo las correcciones?** Para bajar una de las dos a 0,003 veces la otra, la corrección tiene que ser *tan grande como el propio top*: 0,99 o más. Entonces ya no es una corrección. Tampoco hay pares Q o u de más que se lleven a uno de los dos.

**6. Por qué M72 sí tiene un solo top.** Allí el papel cambia: Q y H tienen dos copias, y u una sola.

W = g u (Q_A H_B − Q_B H_A)

Una sola u no puede dar masa a dos Q. Sale un top, y el charm vale cero al primer orden.

**7. La regla.** Con este giro, los campos de tercio solo se unen de tres en tres como 2 · 2 · 1 copias. Igual pasa con los tres campos sin girar.

- Si el campo solo es el Higgs: dos tops iguales.
- Si el campo solo es Q o u: un top.

La misma cuenta explica los dos tops iguales de las 20 cuerdas con el reparto 9 → 3 de build-nine31: allí el Higgs es del plano 3, el que no tiene compañero. *Corregido en build-pure53:* aquí decía M71, y era un error. M71 es otra cuerda y tiene un solo top.

**8. Qué decisión permite.** M73 se cierra. En la lista completa de cuerdas con SO(8) pura hasta k_Y = 2,7, *ninguna* lectura con k_Y por debajo de 19/9 tiene el Higgs en el papel bueno. El siguiente intento debe pedir de entrada «Higgs con dos copias» y k_Y = 5/3.

# Cálculo

## A. A mano, antes de calcular

- *Márgenes escritos antes:* vive si el cociente de las dos masas es 0,01 o menos, o si depende de una mezcla que lo permita. Muere si es igual a 1 para toda mezcla y las correcciones necesarias son de orden uno.
- Los seis campos son del sector de un tercio de vuelta. No hay ninguno sin girar ni de un sexto en estas uniones.
- La tercera familia, Q y u del sector de un sexto, no tiene masa al primer orden.

## B. Las copias (`numerical`, exacto)

Dos campos son copias si tienen las mismas cargas izquierdas y están en el mismo sector; cambian solo por la derecha. En el sector de un tercio hay 9 estados derechos: tres clases de carga, y en cada una un doblete (A, B) y un singlete C.

De todos los tríos, solo cierran tres: (doblete, doblete, singlete), uno por cada reparto de clases. Tabla de *todas* las uniones de tres campos de M73 y M72:

| Sectores | Copias | Uniones por trío de cargas | Tríos en M73 | Tríos en M72 |
|---|---|---:|---:|---:|
| sin girar, tres veces | 2 · 2 · 1 | 2 | 20 | 20 |
| tercio, tres veces | 2 · 2 · 1 | 2 | 53 | 51 |
| sexto, tercio, medio | 1 · 1 · 1 | 1 | 48 | 42 |
| sin girar, medio, medio | 1 · 1 · 1 | 1 | 18 | 14 |

En los sin girar, el doblete son los planos 1 y 2, y el singlete el plano 3. No hay excepciones en estas dos cuerdas. La regla depende solo del lado derecho, que es el mismo en toda la clase (1,1,2)/6 en el punto E6; para las demás cuerdas de la clase es `heuristic`: no las he recorrido.

## C. La matriz exacta (`numerical`, con la regla de build-rule6)

Filas Q₁ (sexto), Q_A, Q_B; columnas u₁ (sexto), u_A, u_B; en unidades de g:

| | u₁ | u_A | u_B |
|---|---:|---:|---:|
| Q₁ | 0 | 0 | 0 |
| Q_A | 0 | 0 | −1 |
| Q_B | 0 | 1 | 0 |

Valores: 1, 1, 0. Lo mismo en dos bases distintas de las copias. En M72 los valores son 1, 0, 0 para cualquiera de los dos Higgs, y también para una mezcla: la matriz tiene una sola columna no nula.

**Primera corrección por campos sin girar.** Los productos de cargas neutras con campos sin girar empiezan en tres campos. Todos (ocho en M73) dan cero en la matriz, en M73 y en M72. Los siguientes serían de seis. *No he calculado los que llevan campos girados.*

**Cota** (`symbolic`). Sea la matriz M₀ + E, con M₀ de valores 1 y 1. Por la desigualdad de Weyl, los valores quedan entre 1 − ‖E‖ y 1 + ‖E‖. Para un cociente r hace falta ‖E‖ ≥ (1 − r) ÷ (1 + r). Con r = 0,003 sale 0,994. La normalización de los campos entra igual: tendría que ser distinta para A y B en el mismo grado.

## D. Las lecturas con top (`numerical`)

Las 30 filas de la tabla de build-pure8 con top al primer orden:

| Papel del singlete | Filas | k_Y | Masas |
|---|---:|---|---|
| el Higgs | 24 | desde 5/3 | dos iguales |
| la u | 6 | 19/9, 13/6, 8/3 | una |
| la Q | 0 | – | – |

En una fila, (17, 0, 78, 58, 111, 1) con k_Y = 8/3, hay tres pares u de más que podrían llevarse uno de los dos. No sirve: el encuentro de las fuerzas falla por 5,6.

## E. Límites

- Queda una rendija en M73: que el Higgs ligero no lleve casi nada del H₁₉₂ y que el top nazca entero de productos de más campos. Entonces no hay top al primer orden, que es lo que pedíamos. No la he calculado.
- No he hecho los pasos 2 a 5 del encargo (espectro, vacío, masas, protón): la primera muerte para la cuenta.
- M72 pasa este paso, pero sigue con el problema de build-pure8: las fuerzas fallan por 0,5 en 1/α, y casi todos los tripletes de más tienen que ser ligeros.
- La regla vale en el punto simétrico E6 y para el giro (1,1,2)/6. Con (1,2,3)/6 no está mirada.

## F. Títulos propuestos

| ID | Title | Status |
|---|---|---|
| R17997 | In the strings M72 and M73, turn (1,1,2)/6 at the E6 point, every first-order coupling of three untwisted or of three third-turn fields joins two doublets of copies and one single copy; sixth-third-half and untwisted-half-half couplings join single copies | numerical, exact list |
| R17998 | The coupling of three third-turn fields is g times the antisymmetric product of the two doublets: a lone Higgs gives two equal masses, a lone Q or u gives one | numerical, exact coefficients |
| R17999 | M73, V = (17,0,65,98,41,1) with k_Y = 5/3, has two equal heavy up quarks for every mixture of the light Higgs: ratio 1 against the measured 0.003 | numerical |
| R18020 | Bringing the ratio of two equal masses to r needs a correction of relative size (1 - r)/(1 + r) or more: 0.994 for charm and top | symbolic |
| R18021 | Among the pure SO(8) readings of N(D4^6) - A2 with k_Y <= 2.7 and a first-order top, the lone copy is the Higgs in 24 and the u in 6, and the latter start at k_Y = 19/9 | numerical |
| R18022 | In M72 and M73 the neutral products of three untwisted fields (eight in M73) give no correction to the up matrix | numerical |

## G. Siguiente paso exacto

Buscar la misma fuerza pura con dos condiciones puestas antes de mirar nada más: k_Y = 5/3 y Higgs con dos copias (o Q, u, H de sexto, tercio y medio). Las redes sin mirar son N(A5⁴D4) quitando el A2 de un A5, con el D4 entero, y N(A5⁴D4) y N(A4⁶) con el bloque puro en otra posición. La condición se comprueba con las cargas del Higgs, sin calcular masas.

Reproducir: `build_m73.py copies | rule221 | ups | exact FICHERO`, donde el fichero es el bloque «d4k2.7» de `data/build_pure8.txt`.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| M73 | cerrada | dos tops iguales, cociente 1 |
| M72 | viva por poco | un top exacto; fuerzas a 0,5 en 1/α |
| Regla 2 · 2 · 1 de las copias | nueva, en uso | decide el número de tops con solo las cargas |
