# build-nolock: sin supercompañeras y con la media carga atada

*En curso. La sección A se ha escrito y subido antes de hacer ninguna lista.*

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18230 a R18249, solo propuestas. Un autor, sin lector, nivel árbol y un lazo.

## A. A mano, antes de la lista

### A1. La división

La operación es s = (−1)^F · exp(2πi d·p), con 2d en la red izquierda. (−1)^F es el signo de los fermiones. De cada campo de la cuerda con supercompañeras queda el fermión si su fase d·p es 1/2 y el escalar si es 0.

- Q y u quedan como fermiones si los dos son impares. Entonces H es par en Q u H: *queda como escalar*.
- El quark derecho y el izquierdo de una familia de SU(4) × SU(2) × SU(2) son un 16 de SO(10); H y el (6) están en un 10. En la parte visible d puede ser el giro completo de SO(10): 16 impar, 10 par. O ese giro combinado con el paso W, y entonces de cada 10 queda el (6) como fermión y H como escalar.
- **Orden tres:** no puede. (−1)^F tiene orden dos. Una operación de orden seis que la contenga es s por otra de orden tres que respeta las supercompañeras, o sea, otra línea más. *Solo hago orden dos.* `symbolic`

### A2. ¿Aguanta el candado?

Con el paso nuevo un estado tiene p = l + aV + bW + cd. Sea x la raíz visible que une color y fuerza débil, e y una raíz oculta de la clase 4 de SU(8). La cuenta de build-noexo pide

    V·(x + y),  W·(x + y),  d·(x + y)  enteros los tres.

Entonces p·x + p·y es entero en todos los sectores nuevos, a cualquier masa. Las 70 raíces y tienen la misma fase con d si d deja entera SU(8). Quedan dos casos:

1. d·x entero y d·y entero: vale el candado.
2. d·x y d·y semienteros: vale también. Es el caso 1 con s·W en lugar de s.
3. Uno entero y el otro no: *el candado se rompe* en los sectores de s, aunque se cumpla en los de antes.

Si d corta SU(8), basta que una sola y tenga la fase buena, pero ata una fuerza más pequeña. `symbolic`

### A3. El taquión

Solo puede aparecer en una clase del lado derecho, en los sectores de s. Energías (`symbolic`, orden `doors`, la misma cuenta de build-notachyon):

| Sector del giro | (1,1,2)/6 | (1,2,3)/6 |
|---|---|---|
| sin girar | p² = 1 | p² = 1 |
| θ | **p² = 5/3** | cerrado |
| θ² | cerrado | **p² = 5/3** |
| θ³ | cerrado (justo sin masa) | cerrado (justo sin masa) |

Con el paso W cada puerta es doble: hay que mirar d y d + W.

*Profundidad.* La puerta se cierra si V + d está a más de 5/3 de todo punto de la red, y V + W + d también. Lo más hondo de E8 es 1 y de E6*, 2/3. En estas cuerdas la segunda E8 deja SU(8), y en una de las dos puertas deja E7: ahí solo aporta 1/2 como mucho. Quedan 1 + 1/2 + 2/3 = 2,17 como techo, y hacen falta 5/3. *Cabe, con poca holgura.*

*Número.* En E8 × E8 × E6* un desplazamiento típico tiene (2π)¹¹ · √3 ÷ 10! · (5/6)¹⁰ ÷ 6 ≈ 8 vectores de norma 5/3. Son dos puertas, luego unos 15. Sin una razón, la probabilidad de ninguno es e⁻¹⁵. *Espero que casi todas las divisiones tengan taquión y que pasen solo las hondas, unas pocas por ciento o menos.* En (1,2,3)/6 la puerta está en θ², que además proyecta: espero menos vectores y más supervivientes. `heuristic`

### A4. Las fuerzas

Un lazo, sin supercompañeras. Hasta M_R, lo conocido. Encima, SU(4) × SU(2) × SU(2) con tres familias, un Higgs (1,2,2) y un campo (4,1,2) que rompe, los dos escalares. Se pide que las tres 1/α coincidan a 5 · 10¹⁷ GeV; M_R sale. Fallo = mitad de la separación (orden `forces`):

| Contenido de más, ligero por encima de M_R | Fallo | M_R en GeV |
|---|---:|---:|
| nada | 3,2 | 3 · 10¹³ |
| los dos (2_R, 8) | 4,8 | 9 · 10¹⁰ |
| 4 fermiones (6,1,1) | 1,1 | 3 · 10¹³ |
| **6 fermiones (6,1,1)** | **0,1** | 3 · 10¹³ |
| 8 fermiones (6,1,1) | 0,8 | 7 · 10¹³ |
| 6 fermiones (6,1,1) y los (2_R, 8) | 0,1 | 10¹¹ |
| 4 fermiones (6,1,1) y una pareja (4,1,2) | 0,02 | 3 · 10¹² |

Con lo mínimo esta cadena se junta a 3 · 10¹⁵ GeV: *170 veces por debajo de la cuerda*. **Número escrito antes de la lista: hacen falta de 5 a 8 fermiones (6,1,1), o cuatro con una pareja (4,1,2).** Los (2_R, 8) no cambian ese número, solo bajan M_R a 10¹¹ GeV. El caso 2 de A2 es el que da fermiones (6,1,1) y Higgs escalares a la vez. `heuristic`: supone masas en M_R exacta y una 1/α de unos 47, muy débil para la cuerda.

### A5. SU(8) sin supercompañeras

- *El tamaño.* Con fermiones 28 y cuatro 8̄, b = 88/3 − 10/3 = 26. Con 1/α = 47 en la cuerda, Λ = 5 · 10¹⁷ · e^(−2π·47/26) ≈ 6 · 10¹² GeV.
- *Cómo acaba.* No está decidido en la literatura. No he abierto los artículos; solo he visto resúmenes de una búsqueda. Hay dos finales propuestos.
  1. *Sin romper la simetría entre los 8̄.* Quedan compuestos sin masa de tipo 8̄ · 28 · 8̄, simétricos en los dos 8̄. Con cuatro son diez.
  2. *Rompiéndola a Sp(4)*, como en build-eight. Para N par solo quedan escalares.
- *La carga.* En el candado cada ocho lleva carga +1/2 o −1/2. Un compuesto con dos ochos iguales lleva ±1. En el final 1 hay al menos cuatro así. Su masa necesita un choque de seis fermiones, m ≈ Λ⁶ ÷ M⁵, *muy por debajo de 1 GeV*. **Una partícula cargada así no existe: el final 1 mata la cuerda.** El final 2 no.
- *Regla de diseño:* mejor una cuerda en la que la división deje SU(8) sin 28 neto. Entonces los ochos se emparejan 8 · 8̄ y no queda nada. `heuristic`

### A6. Qué la mata, dicho antes

En este orden; en la primera, paro:

1. Taquión en todas las divisiones que dejan Q y u como fermiones.
2. Ninguna sin taquión con tres familias exactas.
3. Candado roto (caso 3 de A2).
4. Ningún top a primer orden, o dos iguales con el mismo Higgs.
5. Ningún escalar (4,1,2) con su espejo.
6. Fuerzas: más de 1 con las masas de la propia cuerda.

*Abierto y no resuelto aquí:* la energía del vacío, el dilatón y la masa del Higgs a un lazo.
