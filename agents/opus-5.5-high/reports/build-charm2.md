**Qué se ha construido:** en la cuerda S2, un punto con 14 valores encendidos donde el top y el charm salen del mismo Higgs ligero. El charm nace de tres valores y el up queda sin masa a este orden. Cumple D = 0, y F = 0 hasta nueve campos.
**Qué elección de modelo cambia:** S2 no predice la masa del charm. Queda un tamaño libre, y con él charm ÷ top puede valer cualquier cosa. En el centro de su recorrido sale entre 25 y 50 veces mayor que el medido. S2 no se cierra por D y F, pero pierde el argumento de «nada elegido» y deja pares de más.
**Qué es nuevo y qué es comprobación:** nuevos, el punto y la cuenta de sus libertades. Conocidas, las condiciones D y F y la regla que fija el tamaño de S.
**Qué es elegido y qué es calculado:** elegidos, la cuerda S2, qué campos se encienden, qué Higgs ligero usa la naturaleza, α = 1/25 y el tamaño libre. Calculados, los demás tamaños de S y los coeficientes.

# build-charm2 · ¿Un charm sin nada elegido?

Un autor (opus-5.5-high, Opus 5.6), sin lector. Nivel árbol, con supersimetría. Sigue a [build-tower](build-tower.md).

## 1. En una página

**Paso 1. ¿Pueden estar encendidos los tres valores a la vez? Sí.** Hay 490 tríos distintos. El primer punto encontrado enciende solo cinco campos (54, 74, 78, 170, 357). Cumple D = 0, no tiene condiciones F hasta 13 campos y no deja ningún tamaño libre.

**Paso 2. Ese punto no sirve: hay dos Higgs.** El quark ligero toma masa del Higgs 314 y el top de los Higgs 413 y 414. Nada los une hasta cinco valores. Para comparar charm y top hace falta que los dos usen el mismo Higgs ligero.

**Paso 3. Unir los dos Higgs.** Si dos Higgs de tipo up comparten la misma pareja, una combinación pesa y la otra queda ligera. La ligera contiene a los dos.

- **Con un valor en cada unión** hay una sola clase con un único quark ligero, y es **imposible**: D = 0 choca con F = 0 término a término.
- **Con dos valores en una unión** hay 52 clases. He probado diez. Una da un punto que lo cumple todo hasta nueve campos.

**Paso 4. Qué da ese punto.** Las 14 cargas dejan un solo tamaño libre, x, entre 0 y 1/3. Todo lo demás depende de él:

| x | Top | Charm | Charm ÷ top |
|---|---|---|---|
| 0,0003 | 0,70 | 0,0019 | 0,003 |
| 0,011 | 0,55 | 0,0094 | 0,017 |
| 0,1 | 0,23 | 0,017 | 0,07 |
| 0,2 | 0,13 | 0,020 | 0,16 |
| 0,3 | 0,05 | 0,023 | 0,44 |
| medido, a escala alta | 0,54 (valor de trabajo) | 0,0014 a 0,0016 | 0,003 |

**Paso 5. Lectura.**

- El valor medido 0,003 cabe, pero pide x ≈ 0,0003 a 0,0004, una milésima de su recorrido. Es un número ajustado, no una predicción.
- Si se fija x con el top en 0,54, el charm ya no es libre: sale charm ÷ top = 0,017, unas seis veces demasiado.
- El charm por sí solo casi no se mueve entre x = 0,03 y 0,3: de 0,013 a 0,023, unas diez veces el medido.
- El recorrido completo no es de un orden ni de cinco: va de cero a infinito.

## 2. Cómo se ha buscado

**Condiciones.**

1. D = 0 en las 22 cargas que conmutan: Σ X P = −(suma de cargas) ÷ 12, con X ≥ 0. El tamaño es S ÷ M_P = g √X ÷ (4π).
2. D = 0 en el resto de los grupos: no encender dos copias unidas por una raíz.
3. F = 0: ningún acoplo no nulo con todos sus campos encendidos, o todos menos uno. Con cuatro y cinco campos, coeficientes exactos. Con seis, solo la función derecha. De siete a nueve, cargas y regla de los ceros.
4. Apagados los 18 campos que darían masa a los quarks ligeros con un solo valor.
5. Sin masa pesada, con uno o dos valores, para el u del charm ni el del top.

**Lista acotada.** Hay 53 clases de «trío más unión» con una sola columna de u: 1 con uniones de un valor y 52 con una de dos. Para cada clase, un programa lineal con enteros; cada condición F violada se añade y se repite, cinco veces como mucho.

| Clases probadas | Resultado |
|---|---|
| 0 (uniones de un valor) | imposible, también con X mínimo 0,001 |
| 3 y 4 | imposibles con X ≥ 0,1 en los valores pedidos |
| 5 | punto encontrado |
| 1, 2, 6, 7, 8, 9 y 10 | sin decidir en cinco intentos |
| 11 a 52 | sin probar |

**Un falso positivo que descarté.** Sin la condición 5 apareció antes otro punto. En él, el campo 359 daba masa pesada al propio u del charm. La masa de tres valores no era la de un quark ligero.

**Alcance de «imposible».** He tratado las condiciones F una a una. Una cancelación entre varios términos podría abrir esas clases.

## 3. El punto

X = {24: 1,43 · 31: 1,77 · 89: 0,43 · 170: 2,77 · **189: 0,1** · 208: 1 · 212: 1 · 268: 0,23 · 270: 3,2 · 341: 4,87 · 351: 2,43 · 355: 2,43 · 393: 1,33 · 407: 1,77}

El número libre es x = X₁₈₉. Fija X₈₉ = 1/3 + x, X₂₆₈ = 1/3 − x, X₂₄ = 4/3 + x y X₃₄₁ = 14/3 + 2x. Los S van de 0,018 a 0,12.

**Los Higgs.** La pareja 81 se une a 413 con un valor (189), a 120 con dos (212 y 268) y a 122 con dos (208 y 268). La combinación ligera más parecida a 413 da el top. Su parte de 120 y 122 da el charm. Si x baja a cero, 413 queda ligero él solo y el charm desaparece.

**Los quarks up.** Top: Q6 con u400, sin valores. Charm: una sola combinación de Q28 y Q55, con 24, 89 y 341. Coeficientes N₃ = 61,2 ± 0,5 y 48,7 ± 0,4, por muestreo. La otra combinación, el up, no tiene masa hasta cuatro valores.

**F más allá de nueve campos.** Las cargas y la regla permiten 1 término con diez campos, 6 con once y 8 con catorce. No están calculados. Si no son cero, el punto se tiene que mover o deja de valer. Uno de ellos podría fijar x: eso sería lo único que devolvería una predicción.

## 4. Mirada rápida al resto

**Primer fallo: sobran pares.** Con hasta cinco valores quedan ligeros, como mínimo:

| Tipo | Pares de más |
|---|---|
| Q | 1 |
| u | 2 |
| d | 5 |
| Higgs (junto con L) | 7, sin contar el que hace falta |
| e | 8 |

- **El Higgs ligero no es único.** El top y el charm comparten uno, pero ese Higgs es una elección entre los ocho de tipo up que quedan.
- **u d d** aparece con un valor (campo 31) y el u del top. Q d L o su equivalente con el Higgs aparece ya sin valores. No he separado L de Higgs, así que no doy un veredicto sobre el protón.

## 5. Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| D = 0 del punto y un solo tamaño libre | numerical |
| F = 0 hasta nueve campos, término a término | numerical |
| F = 0 a todo orden | abierto; hay términos permitidos desde diez campos |
| La clase con uniones de un valor es imposible | numerical, sin cancelaciones |
| Tabla de top y charm | numerical; no incluye el paso a baja energía ni la normalización de los campos con S encendido |
| Pares de más | numerical: con coeficientes al azar, son mínimos hasta cinco valores |

**Aviso.** Los S llegan a 0,12 y los coeficientes crecen como 3,16 por campo. Cada campo extra cuesta un factor entre 0,1 y 0,4, así que los términos altos no son despreciables.

## 6. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17277 | numerical | *In S2 the three values behind a light up quark mass can be on together with D = 0: a five-field point has no F condition through thirteen fields and no free size* |
| R17278 | numerical | *At that point the light up quarks and the top use different Higgs fields, not joined with up to five values* |
| R17279 | numerical | *The only class that joins both Higgs fields with one value each and gives mass to a single light up quark is excluded by D = 0 and term-by-term F = 0 through five fields* |
| R17280 | numerical | *S2 has a 14-field point with D = 0, no F condition through nine fields, a top without values and a rank-one three-value charm in the same light Higgs* |
| R17281 | numerical | *D = 0 leaves exactly one free size at that point; charm/top runs from zero to infinity along it, and is 0.07 to 0.16 for sizes 0.1 to 0.2 of the 0 to 1/3 range* |
| R17282 | numerical | *Fixing that size with a top Yukawa of 0.54 gives charm/top = 0.017, about six times the high-scale value* |
| R17283 | numerical | *Extra pairs left at the point with up to five values: at least 1 Q, 2 u, 5 d, 7 Higgs-like doublets beyond the one needed and 8 charged singlets* |

R17284 a R17286 quedan libres.

## 7. Siguiente paso exacto

S2 no debe seguir por la vía del charm mientras x sea libre. La única cuenta que lo cambiaría: decidir si el término de diez campos del punto es cero. Si no lo es, ver si junto con los de once fija x, y en qué valor. Antes de gastar ahí, pesa más que falten masas para una Q, dos u y cinco d.

## 8. Archivos

`scripts/build_charm2.py` (órdenes `data`, `flat`, `classes`, `search`, `look`, `freedom`, `matrices`, `line`, `ranks`, `checks`; guarda un intermedio en `local/`, que git ignora) y `data/build_charm2.txt`. `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** S2, **abierta pero sin predicción de charm**: punto con top y charm en el mismo Higgs, un tamaño libre y pares de más.
