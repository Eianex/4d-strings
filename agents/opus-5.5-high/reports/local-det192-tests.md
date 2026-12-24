# Pruebas baratas sobre los modelos de tres familias en det 192

Tarea `det192-tests`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6700 a R6709. El criterio, al final, se subió antes de calcular (fbe845c6) y no se ha tocado.

## Resultado

**Los tres modelos señalados caen en la primera prueba. Ningún modelo de la lista pasa las cuatro.**

1. En 26:1055, 26:1059 y 25:203 no existe ningún acoplo cúbico Q u H_u: ningún trío tiene siquiera suma cero en las 22 cargas. El top aparece a orden 4 o más.
   No es el fallo de A8 (charm demasiado pesado), sino el contrario: no hay top a orden cúbico.
2. De las 271 filas de la lista de `index-audit`, 103 tienen un acoplo cúbico permitido y 87 tienen además una dirección con una sola familia pesada.
   De esas 87, 71 dejan exactamente los 12 generadores del Modelo Estándar en el vacío D-plano encontrado.
3. Los mejores por quarks y masas (31:773, 25:242) no pueden ajustar las fuerzas con ningunas masas. Los que pueden (28:684, 33:1850) dejan el octete sin masa a orden 5.
4. Las fuerzas no salen en ninguno: hacen falta al menos 2 masas ajustadas y hay 2 datos. Se pueden acomodar, no predecir.

| modelo (fila) | pares extra Q,u,d,L,e; oct; trip | 1. top cúbico | 2. sin masa a orden 5 | 3. copias bajadas (M_V = M_s / M_s÷10 / vacío) | 4. mayor factor oculto |
|---|---|---|---|---|---|
| 26:1055 (46) | 1,2,6,16,2; 1; 0 | no | 1 d, 1 L, octete | 3 / 2 / 3 | SU(2) |
| 26:1059 (48) | 2,4,9,14,3; 0; 1 | no | 2 L, triplete | 10 / 7 / 9 | SU(3) |
| 25:203 (1) | 1,1,6,14,4; 2; 0 | no | 1 d | 3 / 2 / 3 | SU(3) |
| 28:684 (132) | 3,4,10,12,5; 1; 3 | sí, eligiendo entre 4 H_u | octete | 2 / 2 / 2 | SU(5) |
| 33:1850 (258) | 0,1,9,11,3; 1; 2 | existe; en el vacío el H_u gana masa | 3 d, octete | 2 / 2 / 2 | SU(3) |
| 31:773 (173) | 0,3,8,10,11; 0; 0 | sí, 1 H_u | nada (basta orden 4) | imposible | SU(3) |
| 31:773 (172) | 0,4,7,10,12; 0; 0 | sí, 1 H_u | nada | imposible | SU(3) |
| 25:242 (6) | 2,4,11,12,10; 0; 0 | sí, 1 H_u | nada | imposible | SU(4) |
| 28:666 (129) | 1,2,6,16,2; 1; 0 | flojo, y1 de 0.01 a 0.13 | 1 d, octete | 3 / 2 / 2 | SU(3) |
| contenido 28 de `a2cubed` | 9 d, 8 L, 7 e, sextete, triplete | sí, un acoplo | no comparado aquí | 8 (solo M_V = M_s) | no comparado aquí |

La columna L de los pares incluye el par de Higgs. En la columna 2 se admite un L ligero (el Higgs); lo que se lista son huecos de rango.

**Orden según el criterio.** Primero 31:773 y 25:242 (pasan 1 y 2), que mueren en el 3; luego 28:684, el más equilibrado; luego 33:1850, el de menos pares; al final los tres señalados.
Mi recomendación para seguir es 28:684, y 33:1850 como segundo. Esto es un juicio, no un cálculo.

## Detalle

**1. Matriz up** (`numerical`). 161 filas no tienen ningún trío Q u H_u neutro. En 11 filas la única H_u que acopla da dos quarks iguales, y2 = y1.
Dentro del vacío, con y1 en unidades de g_st:

- 31:773 (173): y1 de 0.86 a 1.0. Cumple y2/y1 < 0.05 en 8 de 12 vacíos; en los otros 4 falla por poco.
- 31:773 (172): y1 de 0.44 a 0.95 en 10 de 10.
- 25:242: y1 de 0.77 a 1.0 y cociente hasta 0.016 en 10 de 10.
- 28:684: y1 de 0.41 a 0.99 y cociente hasta 0.008 en 10 de 10, pero **eligiendo** el Higgs entre 12 H_u abiertas, de las que 4 acoplan. Una dirección abierta al azar da una mediana de y1
  entre 0.11 y 0.26, y la H_u más ligera a orden 5 da entre 0.02 y 0.21, por debajo del 0.3 pedido. Según el criterio esa elección cuenta como ajuste.
- 33:1850: tres Q exactas y un solo acoplo cúbico, como el contenido 28. La H_u del top tiene masa cúbica, así que no cumple 1b. Aun así, la más ligera a orden 5 es casi ella
  (y1 de 0.55 a 0.998, 5 vacíos).

En ninguno se ha mostrado que el Higgs ligero sea la dirección que da el top.

**2. Masas** (`numerical`, rango con coeficientes al azar invariantes bajo todo el grupo de nivel 1). Rangos a orden 3 / 4 / 5:

| | Q | u | d | L | e | octete | triplete |
|---|---|---|---|---|---|---|---|
| 26:1055 | 0/1/1 | 0/2/2 | 0/2/5 | 6/14/15 | 0/2/2 | 0/0/0 | |
| 26:1059 | 0/2/2 | 0/3/4 | 5/9/9 | 9/12/12 | 2/3/3 | | 0/0/0 |
| 25:203 | 0/1/1 | 0/1/1 | 0/3/5 | 8/11/13 | 4/4/4 | 0/2/2 | |
| 28:684 | 2/3/3 | 3/4/4 | 3/9/10 | 0/12/12 | 0/5/5 | 0/0/0 | 0/3/3 |

A orden 6 (una semilla) todo gana masa en 26:1059, 25:203, 33:1850, 28:666 y 28:684; en 26:1055 el octete sigue sin masa. Rango completo no es masa grande: a orden 6 el octete de 28:684
queda en 1.3e-6 y el par d menor en 8e-6 (unidades g_st/√α'), y en los tres señalados hay cocientes menor/mayor de 1e-6 a 1e-7.

**3. Fuerzas** (`numerical`, un lazo). Con todo a M_s faltan 3.48 unidades de 1/α. Los generadores rotos entran como multipletes vectoriales masivos a M_V; por encima corren las dos mitades
de nivel 1 con toda su materia, y la suma de las dos es lo que se compara. Cada copia tiene su masa. De las 198 filas con 12 generadores **ninguna necesita 0 o 1 masas** (M_V = M_s):

| copias bajadas | 2 | 3 | 8 a 15 | imposible |
|---|---|---|---|---|
| filas que pasan 1a (71) | 32 | 3 | 12 | 24 |
| las demás (127) | 41 | 10 | 17 | 59 |

- 28:684 pide un octete a 2e13 y un triplete a 7e13 GeV (M_V = M_s), o 1e11 y 4e13 GeV (M_V del vacío). 33:1850 pide 5e11 y 2e11 GeV, pero sus tripletes tienen masa cúbica: habría que apagar vevs.
- Imposible aunque todas las masas sean libres: 31:773 falla en 2.75; 25:242 en 0.83 (límite 0.5).
- Con las masas que salen del vacío, sin ajustar nada, fallan todos: 28:684 de 5.8 a 11.0 (4.5 a orden 6, una semilla), 33:1850 de 14.6 a 16.2 a orden 5 (4.2 a orden 6), 26:1055 7.3, 26:1059 5.0,
  25:203 2.4, 28:666 2.1, 31:773 más de 10, 25:242 más de 8.
- **Contenido 28**: el ajuste publicado (R6526) usa una masa por tipo. Con una masa por copia hay que bajar 8: seis d y el sextete a 1e16 GeV y el triplete a 6e9 GeV.

**4. Grupos ocultos** (`numerical`). Para cada factor de estos modelos hay un punto D-plano hecho solo de campos neutros bajo él. b con toda la materia / tras las masas de orden 5 en ese punto:

| modelo | factor | b con todo | b tras orden 5 | generadores que quedan (mínimo esperado) |
|---|---|---|---|---|
| 28:684 | SU(5) | 11 | 13 | 36 (36) |
| 25:242 | SU(4) | 3 | 11 | 27 (27) |
| 28:665 | SU(4) | 5 | 11 | 27 (27) |
| 33:1850 | SU(3) | 1 | 8 | 20 (20) |
| 31:773 | SU(3) | 1 | 9 | 20 (20) |
| 26:1059 | SU(3) | -2 | 4 | 20 (20) |
| 25:203 | SU(3) | -1 | 9 | 20 (20) |
| 26:1055 | SU(2) x 4, por separado | -3, -9, -5, -6 | 6, 6, 1, 3 | 15, 15, 20, 15 (15) |

Cuando quedan más generadores de los esperados, el punto conserva otras simetrías. Estos puntos **no** son los de las pruebas 1 a 3: allí todos los singletes están encendidos y rompen el grupo oculto.
No se ha comprobado que en ellos los pares ganen masa ni que haya top. Tampoco se han mirado los subgrupos regulares que pedía el criterio.

## Cómo se ha comprobado

- El giro derecho se reescribe como traslación de E6. El número de estados P_R coincide con la multiplicidad de cada campo en las 271 filas.
- Cada acoplo cúbico permitido entre multipletes tiene un solo invariante del grupo de nivel 1, con componentes de igual módulo (1e-15).
- Dos construcciones de los campos (código de `det192-check` y código de `index-audit`) dan lo mismo en los tres señalados: campos, direcciones comidas y rangos cúbicos.
- Los pares extra tras la rotura coinciden con los de `det192-check`. Residuo de los términos D: 1e-15.
- La ausencia de top cúbico en los tres depende solo de la suma de cargas, no de las reglas de sector ni de P_R.
- Los rangos a orden 4 o más y las fuerzas tienen **un solo código**, el mío.

## Qué se supone y qué no se muestra

- La lista de 271 filas es de `index-audit` y no está publicada. Salvo los tres señalados, su espectro solo lo respalda ese índice, sin segundo código.
- Coeficientes de orden 4 o más: al azar, de tamaño 1. Los rangos son genéricos; las masas son estimaciones de orden de magnitud (`heuristic`).
- Los vevs son D-planos con todos los singletes encendidos. No se ha mirado F = 0, ni el tamaño real de los acoplos, ni el protón.
- En 26 filas no se encontró punto D-plano con 12 arranques: no es una prueba de que no exista. La tabla de masas de orden 5 cubre 73 filas con una semilla y omite la fila 40 (26:81), que pasa 1a.
- Fuerzas sin umbrales de cuerda ni dos lazos. Una supermasa común.
- Las cuentas de esta última parte (grupos ocultos, 28:684 a orden 5 y 6) corrieron con poca memoria libre y con el editor Unity abierto, sin mirarlo antes; la regla pedía esperar. Los programas acabaron sin error.

No contradice ningún R-ID. Acota la lectura de R6526: «las fuerzas encajan» en el contenido 28 vale solo con una masa común por tipo.

## Identificadores propuestos

- R6700 (`numerical`): No charge-neutral cubic Q u H_u coupling in 26:1055, 26:1059 and 25:203.
- R6701 (`numerical`): Of 271 det-192 rows at (2, 2, 10/3), 103 allow a cubic up coupling and 87 have a direction with one heavy family.
- R6702 (`numerical`): 31:773 and 25:242 give all extra pairs a mass by order 5 and have a cubic top, but no masses fit the one-loop forces.
- R6703 (`numerical`): 28:684 has a cubic top along a chosen H_u and all extras but one octet massive by order 5.
- R6704 (`numerical`): No row with 12 unbroken generators fits the one-loop forces with fewer than two lowered copies (M_V = M_s).
- R6705 (`numerical`): Content 28 of a2cubed needs eight lowered copies when copies have separate masses.
- R6706 (`numerical`): Hidden SU(5) of 28:684 survives at a D-flat point with b = 11 with all matter massless.
- R6707 a R6709: libres.

## Siguiente paso

Segundo código para el espectro de 28:684 (fila 132), porque solo lo respalda el índice. Después, en el punto D-plano que conserva SU(5), repetir las pruebas 1 y 2:
¿siguen siendo pesados los pares y hay una H_u ligera con y1 > 0.3?

Datos: `data/det192_tests.json`. Códigos: `scripts/det192_tests_*.py`; `scan`, `rank` y `hidden` necesitan los códigos y la lista de `index-audit`.

## Criterio de aceptación (escrito y subido antes de calcular)

**Entrada.** 26:1055, 26:1059 y 25:203 con sus vevs (`local-det192-check` 6b4c56fa). Después, los demás aciertos de `index-audit` a niveles (2, 2, 10/3)
con cargas enteras y escalares que atan las mitades (271 filas en su lista a las 13:27, sin publicar). No se repite el recorrido.
De los que no son esos tres solo se sabe lo que dice el índice de `index-audit`; se dirá.

**Reglas de selección.** Suma cero de las 22 cargas, sectores, momento H. Además el momento derecho: el giro derecho se reescribe como
traslación de E6, así que cada campo lleva un P_R y a orden cúbico ΣP_R = 0. Control: a orden cúbico los monomios permitidos deben formar invariantes
del grupo entero de nivel 1. Si uno no puede, falta una regla y se dice.

1. **Matriz up cúbica.** Dos preguntas, con los quarks ligeros sacados de la descomposición del grupo de nivel 1 en el diagonal:
   a. *Existe*: hay una dirección H_u en la que la matriz (todas las Q) x (todas las u) tiene rango 1. Es la prueba de `a2cubed`, comparable con el contenido 28.
   b. *En el vacío*: con las masas cúbicas y los vevs D-planos, sobre las tres Q y tres u ligeras y las direcciones H_u que siguen sin masa: hay una
      con y2/y1 < 0.05 y y1 > 0.3 g. **Pasa** si a y b. **Falla** si toda dirección da y2/y1 > 0.3 (como A8). Entre medias: «hay que ajustar», con el número
      de condiciones. Una dirección que existe solo porque hay muchos H_u se cuenta como ajuste, no como éxito.
2. **Masas de los pares.** Se quitan primero las direcciones que se comen los generadores rotos. Rango numérico, con coeficientes al azar que respetan todo el grupo
   de nivel 1, a orden 3, luego 4 y 5 si hace falta. **Pasa** si a orden 5 o menos solo queda ligero lo que quede en L (el Higgs). Se da el orden de cada tipo y el
   cociente entre la masa menor y la mayor. Rango permitido no es lo mismo que masa grande: se dicen los dos.
3. **Fuerzas a un lazo.** Contenido de después de la rotura. Los generadores rotos entran a su masa M_V, con (3, 2, Y) de cada multiplete vectorial masivo; se da el
   resultado con M_V = M_s, M_s/10 y con el espectro de M_V del vacío. **Cada copia tiene su propia masa.** Datos: tres fuerzas menos 1/α_st = 2. Se da el menor número de copias que hay que bajar
   de M_s para fallar menos de 0.5 en 1/α, con supercompañeras a una masa común de 1 a 10 TeV, pares con color de carga ordinaria por encima de 1e16 GeV y el resto por encima de 1 TeV. Una fuerza
   «sale» solo si hay menos masas ajustadas que datos. Aparte: el fallo con las masas que salen en el punto 2 con coeficientes al azar.
4. **Grupos ocultos.** Factores (y subgrupos regulares) que conmutan con las dos mitades y con Y. b = 3 C2 - ΣT. Se pide b > 0 con la materia que no puede
   ganar masa sin romper el factor, y un punto D-plano con campos neutros bajo él. Con toda la materia sin masa y con la mínima.

**Orden final:** primero el punto 1, luego el 2, luego el número de masas ajustadas, luego el 4; a igualdad, menos pares extra. El contenido 28 de `a2cubed` se pone en la misma tabla con
lo publicado. Nada de F = 0, tamaños de acoplos ni protón.
