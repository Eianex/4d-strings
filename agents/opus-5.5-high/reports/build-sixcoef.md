**Qué se ha construido:** no uno, sino los 1287 acoplos de seis campos neutros del conjunto 18 de M65, calculados desde la cuerda. Más de la mitad, 717, valen cero. Los otros 570 solo toman cuatro tamaños, en proporción 1, 2, 3 y 6.
**Qué predicción cambia:** los vacíos guardados de M65 *no son los de la cuerda*. Se apoyan en productos que en realidad son cero, y los que quedan son unas tres veces más débiles que los sorteados. Los valores deberían subir alrededor de 1,5 veces, hacia el borde donde la serie deja de ser fiable.
**Qué es nuevo y qué es comprobación:** nuevo, la tabla, los ceros y que todos los acoplos son reales. Comprobación: ocho acoplos de cuatro campos de M30, por fórmula cerrada. **Elegido:** nada nuevo. **Calculado:** tamaños y signos. *No se ha resuelto ningún vacío.*

# build-sixcoef: los acoplos de seis campos de M65

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17820 a R17826, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_sixcoef.py](../scripts/build_sixcoef.py). Salida: [build_sixcoef.txt](../data/build_sixcoef.txt). Tabla: [build_sixcoef.json](../data/build_sixcoef.json). Viene de [build-m65coef](build-m65coef.md).

## 0. Una página para el propietario

**Paso 1. Qué sostiene a M65.** Un vacío es un reparto de valores en el que todas las fuerzas sobre los campos se anulan. En M65 se anulan dos cosas entre sí: choques de tres partículas y choques de seis. Los de tres ya estaban calculados. Los de seis se sorteaban.

**Paso 2. La cuenta.** Un choque de seis partículas en una cuerda es una suma sobre dónde se tocan. Tres posiciones se pueden fijar y las otras tres recorren el plano. En M65 cada partícula es una onda simple, así que la suma es de productos de potencias. Se hace con el ordenador.

**Paso 3. El primer número.** Tomé el producto que más empuja en el vacío 18 0 11. Sale ν = −1,86, con un error del 1 %. Cuatro maneras de repartir los papeles dan lo mismo.

**Paso 4. Y luego todos.** La cuenta tarda segundos, así que hice los 1287. Aparece un patrón muy limpio:

| Tamaño de ν | Cuántos productos |
|---|---:|
| 0 | 717 |
| 1 × 1,861 = 1,86 | 441 |
| 2 × 1,861 = 3,72 | 108 |
| 3 × 1,861 = 5,58 | 9 |
| 6 × 1,861 = 11,17 | 12 |

El número 1,861 coincide con Λ³ ÷ 6. Λ = 2,235 es el tamaño que ya salía con cuatro campos en otras cuerdas.

**Paso 5. Qué significa para los vacíos.** En la unidad del programa, un sorteo típico era 1. El valor real más común es 0,34, y muchos son cero. Los choques de seis empujan menos. Para seguir equilibrando a los de tres, los valores de los campos tienen que crecer. Van con la raíz cúbica: 8 veces menos fuerza pide valores 2 veces mayores, y 27 veces menos, 3 veces mayores. Aquí salen unas *1,5 veces* mayores.

**Paso 6. Por qué importa.** Los valores ya llegaban a 0,8. Con 1,5 veces más, los choques de nueve partículas dejan de ser pequeños. El margen de M65 se estrecha.

**Paso 7. La fase.** Todos los acoplos salen reales. Las fases de los quarks no están en ellos. Solo podrían nacer de cómo se equilibran los de tres con los de seis.

**Qué decide esto.** Antes de volver a medir fuerzas en M65 hay que resolver sus vacíos con esta tabla. Ya no hace falta sortear nada hasta ocho campos neutros.

## A. Unidades, escala y qué cuenta como pasar, escrito antes

**La unidad que usa build-m65two** (lectura de los programas). Un valor «1» es U = 5,27 × 10¹⁷ GeV × g, la escala de unificación de la cuerda. Aquí g es la fuerza de una copia y g² = 8π/x, con x = 1/α de nuestras fuerzas. Una masa de un valor es m = g · v. El producto de tres campos lleva 1 en unidades de g (build-m65coef), y al de seis se le da un número sorteado entre 0,7 y 1,4.

**Lo que da la cuerda** (normalización de higher-couplings):

  W = g C φ³ + g⁴ α′^(3/2) ν φ⁶,  ν = I ÷ (2π)³,

con I la integral sobre tres posiciones. La unidad natural de la cuerda es 1/√α′ = g M_P/2 = 1,22 × 10¹⁸ GeV × g. Entonces U √α′ = 5,27/12,2 = 0,433, sin g.

**La traducción.** El número que hay que comparar con el sorteado es

  c = g³ × 0,433³ × ν = 0,081 g³ ν.

- x = 20: g = 1,12, c = 0,114 ν.
- x = 14,5 (los vacíos buenos): g = 1,32, c = 0,185 ν.

Un «1» sorteado equivale, por tanto, a ν entre 5 y 9.

**Cómo cambian los valores.** La parte de tres campos de F va como v². La de seis, como c v⁵. D = 0 no tiene término constante en M65. Si todos los c se multiplican por k, la solución nueva es la vieja con todos los valores multiplicados por

  λ = k^(−1/3).

Es exacto hasta ocho campos. Las masas de un valor van como v, y las de cuatro como c v⁴: las dos se multiplican por λ. *Con c diez veces menor, los valores suben 2,15 veces.* Los de nueve campos son v⁸ c₉, y su peso relativo depende de c₉/c², no de la unidad.

**Primera estimación a mano.** En las cadenas de higher-couplings, cada campo de más multiplica por unos 2 (cuatro campos: 2,2; cinco: 2,5 de mediana; una muestra de seis: de 1,4 a 2 de mediana y hasta 11). Espero ν entre 1 y 10, es decir, c entre 0,1 y 2.

**¿Hay intercambio de partículas sin masa mezclado?** A mano: el choque de seis campos quirales a momento cero no lo tiene en W.

1. Los acoplos de W unen tres campos del mismo tipo de mano, y un propagador sin masa une un campo con su conjugado. Con seis campos de la misma mano no se puede montar el dibujo solo con W.
2. Se podría montar con un término de Kähler X̄ φφφ…, y eso equivale a renombrar X. Esa libertad se fija pidiendo coordenadas normales, que es lo que da la integral directa a momento cero.
3. En la integral, un intercambio se ve como una divergencia 1/|z|² al acercarse dos campos. *Regla:* solo acepto repartos en los que la integral converge sola.

**Pasa** si: el programa da los acoplos de cuatro campos de M30 ya conocidos (3,161 y 3,983 y otros, por fórmula cerrada); el de seis sale igual con dos repartos distintos de qué campo lleva cada papel; y el error queda por debajo del 20 %. *Vale también un orden de magnitud con control, dicho como tal.*

**Falla** si ningún reparto converge, o si dos repartos no coinciden. Entonces paro y lo escribo.

## B. El cálculo

**La amplitud** (simbólico). Dos fermiones en ∞ y 1, un bosón en 0 y tres bosones integrados en el plano. Cada bosón integrado lleva un cambio de imagen. En las coordenadas de build-m65coef, el del plano i es la suma de tres ondas, con momento −√3 veces cada esquina del triángulo y peso 1/√3. La conservación del momento fija qué esquinas entran. Quedan como mucho seis términos.

**Control con lo conocido** (numérico, orden `control`). Es el mismo programa sobre M30, con cuatro campos.

| Campos | Fórmula cerrada | Este programa, dos repartos |
|---|---:|---:|
| 36, 92, 212, 415 | 0,2559 | 0,2562 ± 0,0007; 0,2558 ± 0,0003 |
| 36, 92, 213, 415 | 1,9749 | 1,9771 ± 0,0051; 1,9746 ± 0,0023 |
| 49, 218, 273, 332 | 0,5328 | 0,5329 ± 0,0010 (los dos) |
| 49, 218, 274, 332 | 1,4881 | 1,4885 ± 0,0028 (los dos) |

Los otros cuatro repiten estos valores. *En el margen puse 3,161 y 3,983 (en unidades de π). La muestra al azar no los tocó.* Tocó 0,512, 1,066, 2,976 y 3,950, con la misma fórmula.

**El producto elegido** (numérico, órdenes `pick` y `six`). Es el de mayor empuje entre los que comparten ecuación con un producto de tres campos: tres campos sin girar del plano 3 y tres girados por t (90, 125, 154, 205, 208, 250). Converge en 60 de los 120 repartos posibles.

| En ∞ y 1 | En 0 | ν |
|---|---|---:|
| sin girar, sin girar | sin girar | −1,839 ± 0,019 |
| sin girar, sin girar | girado | −1,857 ± 0,018 |
| sin girar, girado | sin girar | −1,857 ± 0,016 |
| girado, sin girar | sin girar | −1,880 ± 0,025 |

La parte imaginaria es cero dentro del error. En la unidad de build-m65two vale c = 0,34 con x = 14,5 y 0,21 con x = 20. El sorteo le había dado 2,28.

**La tabla entera** (numérico, órdenes `survey`, `numbers` y `write`). Los 1287 productos necesitan 61 integrales distintas.

| Tamaño | Integrales | Media de \|ν\| | n × Λ³ ÷ 6 |
|---:|---:|---:|---:|
| 0 | 10 | 0,026 ± 0,017 | 0 |
| 1 | 33 | 1,865 ± 0,007 | 1,861 |
| 2 | 10 | 3,733 ± 0,007 | 3,723 |
| 3 | 4 | 5,60 ± 0,04 | 5,584 |
| 6 | 4 | 11,17 ± 0,02 | 11,168 |

Ninguna se aparta más de 2,1 veces su error. *Que los tamaños sean exactamente 1, 2, 3 y 6 veces Λ³ ÷ 6 está visto en los números, no demostrado.*

Tres pruebas de la tabla:

- *Dos repartos por producto.* En los 678 con integral, dos repartos con integrales distintas dan el mismo tamaño y el mismo signo.
- *Simetría de gauge.* 2352 identidades entre productos de seis campos, cero fallos. También las 8964 de tres campos con este programa.
- *Sensibilidad.* Cambiar un signo, un tamaño o quitar un producto rompe 6 identidades en cada caso.

**Los ceros.** De los 717, 609 se anulan término a término en todos los repartos, sin integrar. Los otros 108 salen de integrales que valen cero dentro del error; las identidades de gauge lo apoyan.

| Tipo de producto | Productos | Distintos de cero |
|---|---:|---:|
| tres sin girar y tres de t | 648 | 540 |
| seis de t | 486 | *0* |
| seis sin girar | 84 | *0* |
| con dos o más de la segunda operación | 69 | 30 |

En los dos tipos nulos casi siempre hay términos y se cancelan entre sí. No tengo una explicación a mano para los seis de t.

**¿Intercambio de partículas sin masa?** El argumento de la sección A se sostiene: todos los productos no nulos tienen repartos que convergen solos, y coinciden. No ha hecho falta restar nada.

**¿Son reales?** Sí. Los signos salen de una regla real, y en las 61 integrales la parte imaginaria es como mucho 1,6 veces su error. Junto con build-m65coef, *W es real hasta ocho campos neutros en el conjunto 18*. Confirma ahí el argumento de R17789.

**Efecto en los vacíos guardados** (numérico, orden `compare`; x = 14,5)

| Sorteo | Vacíos | Parte del empuje de seis campos que viene de productos nulos (mediana) | Empuje real ÷ sorteado (menor, mediana, mayor) |
|---|---:|---:|---:|
| 0 | 14 | 0,42 | 0,07; 0,31; 0,96 |
| 1 | 20 | 0,58 | 0,02; 0,36; 3,26 |
| 2 | 23 | 0,73 | 0,00; 0,25; 1,26 |

- De 0,25 a 0,36 en la fuerza, la ley λ = k^(−1/3) da valores entre *1,4 y 1,6 veces* mayores. Con x = 20 los acoplos bajan otro factor 0,62 y salen entre 1,65 y 1,9.
- Es una estimación (argumento físico): la ley es exacta solo si todos los acoplos cambian igual, y aquí además muchos desaparecen. El vacío puede cambiar de forma o no existir.
- Los topes 0,5 a 0,8 pasarían a unos 0,75 a 1,2. Si los de nueve campos crecen al mismo ritmo, su peso frente a los de seis sería de orden uno. *Esto es lo que más amenaza a M65.*
- Las masas ocultas de uno o cuatro valores subirían por el mismo factor, y con ellas cambian el freno y la separación de las fuerzas. No las he calculado.

## C. Entrega para build-m65three

- Archivo: `agents/opus-5.5-high/data/build_sixcoef.json`, 44 kB.
- W = g [Σ s₃ abc + k₆ Σ s₆ abcdef], con valores en U = 5,27 × 10¹⁷ GeV × g.
- k₆ = 0,0811 g³ × 1,8614 y g = √(8π/x): 0,344 con x = 14,5 y 0,213 con x = 20. *Depende de x, así que se resuelve junto con las fuerzas.*
- `three` son los 1224 productos de tres campos y `six` los 570 de seis. Lo que no está en `six`, entre los campos neutros pares del conjunto 18, es cero.
- *No mezclar con `build_m65coef.json`.* Los dos son correctos, pero cada uno nombra los multipletes con sus signos.
- No están: el conjunto 3, los productos de seis campos con dos partículas ocultas o visibles (masas de cuatro valores) y los de nueve.

## D. Límites

- Nivel árbol. Las integrales son por sorteo de puntos, con error típico del 2 %. Los signos y los ceros de los 609 son exactos.
- Los campos usan coordenadas en las que no hay mezcla de Kähler. Otra elección redefine los campos y mueve los términos de seis campos.
- La unidad U supone que build-m65two mide masas como g · v; lo he leído en sus programas.
- El factor 0,433 depende de la escala de unificación 5,27 × 10¹⁷ GeV × g y de 1/√α′ = g M_P/2.
- Un autor y un programa. No se ha pasado ningún test, ni Lean, ni CI. Sí `ruff`.

## E. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17820 | In M65 the six-field products of W are integrals of plane waves over three points; a convergent arrangement exists for every non-zero one of set 18, with no massless exchange to subtract | numerical, symbolic setup |
| R17821 | The leading six-field coupling of vacuum 18 0 11 of M65 is nu = -1.86 with 1 % error, equal in four arrangements | numerical |
| R17822 | The 1287 products of six neutral even fields of set 18 have only the sizes 0, 1, 2, 3 and 6 times Lambda^3/6 = 1.861; 2352 gauge identities hold | numerical |
| R17823 | 717 of them vanish, among them every product of six untwisted fields and every product of six fields of class t | numerical |
| R17824 | All three-field and six-field couplings of neutral even fields of set 18 are real in one basis | numerical |
| R17825 | In the unit of build-m65two the common six-field coupling is 0.34 at 1/alpha = 14.5 and 0.21 at 20, against drawn values near one | numerical |
| R17826 | The stored vacua of set 18 rest in good part on products that vanish; by scaling the values would grow by about 1.5, where nine-field products may be of the same order | heuristic |

R17827 a R17829 y R17840 a R17849 quedan libres.

## F. Siguiente paso exacto

*Resolver D = 0 y F = 0 en el conjunto 18 con esta tabla*, sin ningún sorteo, con x = 14,5 y 20. Decide dos cosas: si queda algún vacío con las dos uniones encendidas, y el tamaño de sus valores. Si todos pasan de 1, M65 sale del terreno donde la serie vale. Es trabajo de build-m65three, que tiene los programas de vacíos.

Después, si alguno vive: un acoplo de nueve campos, con el mismo programa y seis puntos integrados.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| M65 | en estudio, más estrecho | acoplos exactos hasta ocho campos neutros; hay que resolver de nuevo sus vacíos |
| Fase de los quarks por competencia entre tres y seis campos | abierta | acoplos reales; se mira en los vacíos nuevos |

**31 de diciembre de 2026, más tarde.** [build-ninecoef](build-ninecoef.md) prueba el 1,861 = Λ³/6 para los productos con tres campos sin girar y tres de t. También corrige la frase «es lo que más amenaza a M65»: en esa parte, los productos de nueve campos pesan mucho menos que los de seis. Los que llevan seis t siguen sin calcular.
