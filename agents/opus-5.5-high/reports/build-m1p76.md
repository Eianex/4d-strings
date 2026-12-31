# build-m1p76: el último camino abierto de M1, y la misma prueba para M71 y M72

> **Corrección del 31 de diciembre de 2026 (build-m72vac, integración 115).** En M72, los Higgs de abajo 76, 28 y 29 son leptones en sus ocho paridades exactas de orden dos (R18049). La preferencia del bottom por el doblete del top con ellos (R17978) se miró con cargas y sin paridad, y no se puede usar con una de esas paridades.

- **Construido:** en M1, con la SU(3) oculta entera y el par de Higgs 51 y 82, la lista completa de lo que se pide a los campos encendidos, y los dos signos que lo impiden. También, la pareja del Higgs del top en M71 y M72.
- **Qué cambia:** M1 *con este freno* pasa a la reserva. El sitio 2 sigue con M72: es la única de las tres en que, por cargas, el quark de abajo prefiere el doblete del top.
- **Nuevo y comprobación:** nuevos, el lazo entre la pareja extra Q y el Higgs, la forma exacta de W y el cierre de las paridades 76 y 72. Comprobación: que los puntos ya conocidos pasan el mismo examen. Se corrige una condición mía de build-m1world.

## Página para el propietario

**Paso 1. Qué faltaba.** En M1 el top nace de un choque directo de tres campos: el doblete de quarks 34, el quark 98 y el Higgs 51. El Higgs nunca va solo; trae una pareja, que da masa a los quarks de abajo. En los puntos anteriores la pareja era mala: daba masa a un quark de *otro* doblete. En la paridad 76 la pareja puede ser el campo 82, y ese sí se une al doblete 34.

**Paso 2. Contar antes de buscar.** Encender un campo neutro es darle un valor. Cada masa pide que ciertos campos estén encendidos. Se pidió todo a la vez:

1. que solo queden nuestras fuerzas y la SU(3) oculta;
2. que todo lo que sobra tenga masa;
3. que el 51 y el 82 queden ligeros;
4. que el quark de abajo salga del doblete del top.

Por cargas se puede. Bastan entre 21 y 24 campos encendidos.

**Paso 3. Un lazo que no se veía.** Sobra también una pareja de dobletes de quarks, Q. Tiene las mismas etiquetas que el Higgs 51 con otro compañero, el 128. *Todo producto de campos que da masa a esa Q une también el 51 con el 128.* Eso devuelve la pareja mala. Hay salida si el 128 encuentra antes a otro Higgs, con menos campos. En la 76 la hay cuando la masa de Q usa seis valores; con cinco, no.

**Paso 4. La prueba.** Se fijaron 400 partidas antes de lanzarlas. Ninguna sirve. En 390 queda alguna fuerza de más. En las otras diez quedan solo nuestras fuerzas, pero sobran partículas sin masa.

**Paso 5. La razón, con dos signos.** La energía de los campos encendidos tiene que ser cero. Llama b al producto de los campos 79 y 86. Llama a y c a otros dos productos. Dos de las ecuaciones son:

- −a + b + c = 0
- −a − b + c = 0

Réstalas: 2 b = 0. Pero las masas piden 79 y 86 encendidos. *No puede ser cero y no serlo.* Si se cambian los campos, aparece otra contradicción parecida. Tras nueve cambios no queda ningún conjunto.

**Paso 6. Qué significa.** Lo último que cae no es una masa: son los signos. M1 no queda desmentida en general. Queda cerrada con este freno, en estas paridades y hasta la longitud mirada.

**Paso 7. La misma pregunta a M71 y M72.** ¿El compañero del Higgs del top da masa a un quark del doblete del top?

| Cuerda | Top | Quark de abajo en el doblete del top | En otro doblete |
|---|---|---|---|
| M71 | directo | con tres valores | *directo* |
| M72, Higgs de abajo 76 | directo | **con dos valores** | con tres |
| M72, Higgs de abajo 124 | directo | con un valor | con un valor |

- En **M71** pasa lo mismo que en M1. El choque directo de abajo está en un doblete distinto. Para salvarla hay que hacer pesado justo el quark de ese choque. Aun así, los dos caminos quedan empatados a tres valores.
- En **M72** no hay choque directo de abajo. El bottom pesa menos que el top porque necesita campos encendidos. Si el Higgs de abajo es el 76, va en el doblete del top por regla: el otro doblete pide un campo más. Es lo que se ve en la naturaleza. Falta comprobar que ese Higgs puede quedar ligero con todo lo demás pesado.

**Elegido:** la cuerda, el freno, la paridad y el par de Higgs. **Calculado:** cargas, productos, signos y conjuntos.

## Cálculo

### 1. Q y el par 51–128 (*numerical*, por cargas)

`twins`: la pareja Q (49–126) y la pareja 51–128 tienen la misma carga neutra, sector y números de la derecha. Las listas de productos hasta seis valores son iguales: 780 y 780. En la paridad 76 los Higgs de tipo u son 14, 51, 78 y 106; los de tipo d, 15, 82, 103 y 128. El bottom con el 82 es 34 · 74 · 82 directo (el d 74 debe ser pesado) y, después, 34 · 22 · 82 con 91 · 93.

**Corrección a build-m1world (R17949).** Allí pedí que el 51 no tuviera masa con otro Higgs hasta seis valores. Por este lazo, esa condición impide dar masa a Q hasta seis valores, y no lo dije. Además era demasiado fuerte: si el 128 se une a otro Higgs con menos valores, el 82 sigue ligero. Los "imposible" de las paridades 3, 12 y 79 valen solo con la condición fuerte; con la débil no están calculados.

### 2. Programa de cargas (*numerical*, números enteros, sin sorteos)

Pide D = 0 con solo nuestras fuerzas y la SU(3), ninguna ecuación F con un solo producto a cuatro campos, y masas de hasta seis valores. "q" es el menor número de valores con que el 51 se une a otro Higgs de tipo d; los otros tres pares usan menos de q.

| Paridad | Condición | Resultado |
|---|---|---|
| 76 | condición fuerte y masa de Q | imposible |
| 76 | masa de Q, q = 5, 4 o 3 | imposible |
| 76 | masa de Q, q = 6 | posible |
| 76 | todo a la vez, q = 6 | posible, 21 a 24 campos (20 conjuntos) |
| 72 | masa de Q, q = 6 | posible |
| 72 | ocultos, Q y bottom, q = 6 | imposible |

La 72 cierra aquí, por cargas.

### 3. Partidas (*numerical*)

400 fijadas y publicadas antes de lanzarlas. Completas: 0. Diez dejan solo nuestras fuerzas y la SU(3), con dos a cuatro parejas ocultas, la Q y hasta tres d sin masa. No hay, pues, punto para los números de 1/α, para V_tb ni para bottom contra top.

### 4. Los signos (*symbolic*, a mano, con los coeficientes exactos)

Hasta cuatro campos, y salvo un factor común, la parte de W que decide es

W = 60·93·(−a + b + c) + 63·90·(−a − b + c) + (64·89 + 61·87.1 − 61.1·87)·(a + b + c)

con a = 2·25 + 3·24, b = 79·86, c = 16·20.

1. Con el 93 encendido, la derivada respecto a 60 da −a + b + c = 0.
2. Con el 90 encendido, la derivada respecto a 63 da −a − b + c = 0.
3. Juntas: b = 0 y a = c. El 79 y el 86 no pueden estar los dos encendidos.
4. Si además está encendido uno de 64, 89, 61, 61.1, 87 u 87.1, también a + b + c = 0, y entonces a = b = c = 0.

### 5. Programa con signos (*numerical*, con álgebra exacta de rangos)

`signs` resuelve el programa, busca contradicciones de F = 0 hasta cuatro campos y las añade como regla; repite.

| Lo pedido en la 76 | Vueltas | Resultado |
|---|---|---|
| todo | 9 (59 reglas) | imposible |
| todo menos el bottom | 12 (62 reglas) | imposible |
| solo par 51–82 ligero con los demás emparejados, y bottom | 9 (16 reglas) | imposible |
| bottom solo | 1 | posible |
| Q y bottom | 2 | posible |

El grupo más pequeño que he visto cerrar es el tercero, y todo lo que lo contiene cierra con él. Lo comprobé quitando una condición cada vez: sin ocultos, sin leptones, sin d, sin Q, sin octeto y triplete, o sin pedir el d 74 pesado, sale imposible. Sin e, en la última corrida el reloj acabó antes; una corrida anterior dio imposible, y se sigue también del tercer grupo. *Última condición en caer: los signos de F = 0.* `control`: el examen no encuentra contradicción en ninguno de los 12 puntos exactos conocidos de M1 ni en los 10 ceros de la 76 con solo nuestras fuerzas, y la encuentra en los 20 conjuntos del apartado 2.

### 6. ¿Higgs ligero por regla?

No. *Por un número ajustado:* 51 y 82 tienen productos de cinco valores permitidos (25·64·87·93·111.1, entre otros).

### 7. La pareja del Higgs en M72 y M71 (*numerical*, solo por cargas)

Número menor de valores encendidos en cada producto, hasta cuatro. Cuentan los neutros que pueden estar encendidos con D = 0, antes de pedir F = 0.

**M72** (93 neutros; ninguno siente la SO(8)).
- Los dos Higgs del top, 268 y 269, se unen con dos valores a *nueve* de los diez Higgs de tipo d, y con cuatro al décimo. Nada fija la pareja: hay que elegirla.
- Valores en Q d H, según el Higgs de abajo que quede ligero (el mejor quark d de cada caso):

| Higgs de abajo | Doblete del top (262, 263) | Tercer doblete (108) |
|---|---|---|
| 76 | **2**, con tres d | 3 |
| 28, 29 | **2**, con un d | 3 |
| 92, 119, 124, 125, 128, 129 | 1 | 1 |
| 6 | 3 | 3 |

- Con el 76, el 28 o el 29 el doblete del top gana *por regla*: un valor menos que el otro doblete. El bottom pesa entonces menos que el top por dos valores.
- Precio: el 76 se une con un solo valor a otro Higgs de tipo u, el 171. Ese campo debe quedar apagado.

**M71** (175 neutros).
- Los Higgs del top, 98 y 100, se unen con dos valores a los *dieciséis* de tipo d.
- Los dobletes del top (29, 106) necesitan *tres* valores con todos los d y todos los Higgs.
- Los otros dos dobletes, 220 y 259, tienen con cada Higgs un choque *directo* con un d (dos d en 312 a 315). Con los demás d, tres valores.
- Salida: que sea pesado el d del choque directo. Es la misma condición que el d 74 en M1. Después quedan empatados a tres.

## Límites

- Masas hasta seis valores, bottom hasta tres, F hasta cuatro campos. Una masa de Q con siete valores o un bottom con cuatro no están mirados.
- Son contradicciones de F a cuatro campos. Términos más largos podrían moverlas; con valores pequeños son correcciones, pero no lo he demostrado.
- No están la paridad 2 (ni su reflejo 77) con el Higgs 39, ni las 3, 12 y 79 con la condición débil. El encargo pide no abrir más paridades.
- El apartado 7 usa cargas de la izquierda, sector y la regla del momento H. Es necesario, no suficiente: no hay coeficientes, ni F = 0, ni comprobación de que esos campos puedan encenderse a la vez que todas las masas.

## Títulos propuestos

- R17971 (`numerical`): en M1 la pareja Q y el par de Higgs 51–128 tienen los mismos productos hasta seis valores.
- R17972 (`numerical`): paridad 76 con Higgs 82: por cargas se cumple todo con 21 a 24 campos.
- R17973 (`numerical`): paridad 72: imposible por cargas con masas de hasta seis valores.
- R17974 (`numerical`): 0 de 400 partidas fijadas de antemano completan la 76.
- R17975 (`symbolic`): forma de W a cuatro campos; con 90 y 93 encendidos, 79·86 = 0.
- R17976 (`numerical`): paridad 76 imposible al añadir los signos de F = 0, incluso sin pedir el bottom.
- R17977 (`numerical`): corrección de R17949: vale solo con la condición fuerte.
- R17978 (`numerical`): M72: con el Higgs de abajo 76, 28 o 29, el doblete del top se une al quark de abajo con dos valores y el tercero con tres.
- R17979 (`numerical`): M71: el choque directo de abajo está en los dobletes que no llevan el top.

## Siguiente paso exacto

M1 con este freno, a la reserva. En **M72**: fijar como Higgs de abajo el 76 y repetir este programa con sus signos: D = 0, solo nuestras fuerzas y la SO(8), todo lo que sobra con masa, y el 171 emparejado con otro. Si no se puede, probar el 28 y el 29. Es la condición que decide si el bottom va con el top.

Datos: `data/build_m1p76.txt` y `data/build_partner_higgs.txt`. Código: `scripts/build_m1p76.py` y `scripts/build_partner_higgs.py`.
