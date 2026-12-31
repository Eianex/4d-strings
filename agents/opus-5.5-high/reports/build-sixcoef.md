# build-sixcoef: un acoplo de seis campos de M65

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. *Trabajo en curso. La sección A se ha escrito y subido antes de calcular ninguna integral.*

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
