# build-sixsplit: de la SU(6) con tres familias a nuestras tres fuerzas

## A. Condiciones y cuenta a mano, subidas antes de calcular

N8 es la cuerda 8 de la red nueva (build-freeweak, build-exact24). Al caer deja una SU(6) con tres familias.

### Condiciones para que N8 sea cuerda de trabajo

1. De nuestro lado quedan SU(3) de color y SU(2) débil, sueltas, y una sola hipercarga.
2. Tres familias exactas.
3. Candado: todo estado de carga fraccionaria siente una fuerza oculta que no se rompe.
4. El top y el bottom comparten Q a primer orden.
5. Ningún escalar impar negativo (masa² mayor que +0.002 g² M_s²).
6. El primer grupo que cae es neutro para nuestras fuerzas. Y la rotura de SU(6) se hace con campos neutros, D = 0 y F = 0.

No se mueven.

### A1. Lo que tiene que cumplir la hipercarga `symbolic`

Índices de SU(6): 1, 2, 3 son color; 4 y 5, débil; 6, el que sobra. Escribo Y′ = diag(a, a, a, b, b, c) + X, con 3a + 2b + c = 0 y X una carga de fuera de SU(6). Sea x el valor de X en los quinces de las familias.

Quiero que la entrada (45) de un quince sea neutra, para poder encenderla: 2b + x = 0. Y quiero Q en (14): a + b + x = 1/6. Salen

    b = -x/2,   a = 1/6 - x/2,   c = -1/2 + 5x/2

El quince da entonces: Q con 1/6, d con 1/3, un neutrino con 0, y un cinco de más con cargas (-1/3 + 3x, -1/2 + 3x).

### A2. Los seises `symbolic`

Cada familia trae dos 6̄, con cargas de fuera z y z′. Uno ha de dar u y L; el otro ha de anular el cinco de más:

    z = -1/2 - x/2,   z′ = 1/2 - 7x/2

Sobran dos solteros, con cargas -3x y 1 - 6x. Para que haya un electrón derecho, de carga 1, y nada raro: **x = 0**. Luego

    z = -1/2,   z′ = +1/2

*Son los dos valores de T₃ de un doblete.* Y build-exact24 ya contó que en N8 los seises vienen como (6, doblete de una SU(2)). Esa SU(2) queda viva tras el primer grupo.

### A3. La hipercarga `symbolic`

    Y′ = diag(1/6, 1/6, 1/6, 0, 0, -1/2) + T₃ de esa SU(2)

- k_Y = 2 |Y′|² = 2 (3/36 + 1/4 + 1/2) = **5/3**. Otra vez 5/3.
- Y′ no lleva ninguna U(1) suelta: su traza es cero sola y no puede ser anómala.
- SU(6) × SU(2) es un trozo de E6, y 27 = (15, 1) + (6̄, 2). *Cada familia es un 27 entero de E6.*

**Por qué no salió antes.** El programa de build_readafter pide que Y conmute con todas las fuerzas simples que quedan. Una Y que lleva T₃ no conmuta con esa SU(2). Estaba excluida de entrada, no por error.

### A4. Cómo se rompe `symbolic`

- (45) de un quince: carga 0. Deja SU(4) × SU(2) débil × SU(2).
- Índice 6 de un (6, 2), con T₃ = +1/2: carga -1/2 + 1/2 = 0. Rompe SU(4) a SU(3) y la SU(2) de fuera.
- E6 tiene rango 6. Cada uno quita uno. Queda rango 4: **SU(3) × SU(2) × Y′, y nada más de ese bloque.**

*No hace falta una segunda operación.* Hace falta que esos campos existan como escalares con cargas que se compensen: un 15 y un 15-barra, un (6, 2) y un (6̄, 2). Es lo que hay que contar.

### A5. Masas `symbolic`

- Bottom: 15 · 15 · 15.
- Top: 15 · 6̄ · 6̄, con los dos 6̄ de T₃ opuesto.

El top y el bottom pueden salir del mismo quince, o sea del mismo Q. La lectura no lo prohíbe; que ocurra depende de los planos.

### A6. Lo que puede fallar

- **Las medias cargas.** En la lectura anterior no quedaba ninguna. Un estado que sea doblete de esta SU(2) y no lleve SU(6) tiene ahora carga ±1/2. En N8 hay seis fermiones así, (1, 2; 2′), todos dobletes de *otra* SU(2)′. El candado sería esa SU(2)′, y tendría que no romperse.
- **El defecto conocido de la familia volteada** (build-onesix, S0 a S12): las parejas 10 + 10-barra de más cogían masa demasiado grande o las fuerzas no se juntaban, y caían parejas de campos de la división. Aquí hay que mirar lo mismo.
- Que los escalares 15 no tengan un 15-barra con que compensar D.

**Lo que desmentiría esta cuenta:** un contenido neto distinto de tres familias con esa Y′, o una carga que no sea múltiplo de 1/2.
