# build-choose: una cuerda cuyo propio vacío respete el color y la fuerza débil

En curso. Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18342 a R18349 y R18450 a R18459, solo propuestas.

## A. A mano, antes del cálculo

Unidades: M_s = 1 y masas al cuadrado divididas por g².

### A1. De dónde sale la masa de un lazo

Un escalar i siente a cada partícula de la cuerda que da vueltas en un lazo. Cada estado sin masa fluctúa lo mismo:

    (1 ÷ 16π³) × (área del dominio de un lazo, π ÷ 3)  =  1 ÷ 48π²  =  0,0021

*Es el número que halló build-hold para el empujón anómalo.* Los bosones empujan hacia arriba y los fermiones hacia abajo. Propongo que la regla sea contar, sin ningún parámetro:

    48π² · m²_i = S_i + V_i − F_i

1. **S_i, los escalares.** Suma de c_ij sobre todos los escalares complejos j. c_ij es el choque de cuatro escalares: p_i · p_j ÷ 2, más 1/2 si una fuerza los une, más 1 si hay un producto de tres con los dos. Para los escalares de la división, el choque de build-phi4.
2. **V_i, las fuerzas.** (3 ÷ 2) · C_i, con C_i = 2 + número de raíces que mueven a i. Hay tres polarizaciones.
3. **F_i, los fermiones.** 2 por cada pareja de fermiones que el campo i une, compañeras de las fuerzas incluidas.

La parte p_i · Σp_j ÷ 2 de S_i es justo el empujón anómalo, con la suma sobre los *escalares*. Lo demás es nuevo.

### A2. Control con supercompañeras

Sea N el número de productos de tres que contienen a i.

    S = p·Σp ÷ 2 + C ÷ 2 + 2N
    V = 3C ÷ 2
    F = 2N + 2C
    total = p·Σp ÷ 2

*Queda solo la parte anómala, como debe ser.* `symbolic`

### A3. Qué dice del signo

- **El empujón de las fuerzas es siempre positivo:** S y V dan 2C. Cuanta más fuerza lleva un campo, más positivo. Un (4,2,1) tiene C = 2 + 6 + ... raíces.
- **Lo que lo hace negativo son los fermiones.** Sin supercompañeras, F_i cuenta *otros* fermiones, no los compañeros de los escalares. Un campo se vuelve negativo si une más parejas de fermiones que las que compensan sus fuerzas y sus productos.
- **El Higgs del top tiende a ser negativo,** porque une muchas parejas. *Sería bueno:* es lo que rompe la fuerza débil.
- Un campo con color es negativo si une muchas parejas (quark, leptón) o si su carga anómala va al revés.

### A4. Qué no puede ver

Los estados pesados y los que solo dan vueltas a medias. En la cuerda, la integral de un lazo no acaba en los estados sin masa. Por eso espero un resto. *No sé su tamaño.* Hipótesis de la regla: todos los acoplamientos valen g, los estados sin masa dominan, y no hay taquión.

### A5. Examen, fijado ahora

Sobre los 764 + 764 escalares de 9:0 y 10:0, contados por multipletes:

- **Pasa** si acierta el signo en más del 85 % de los multipletes *y* mejora en 10 puntos a decir siempre «positivo»; y si el coseno con las masas exactas pasa de 0,95, que ya daba la parte anómala sola.
- **Falla** si no mejora a la parte anómala sola.
- Cuento aparte los escalares con color, que son los que deciden.

### A6. Las exigencias, como cargas

1. Pueden ser negativos: los neutros, los que rompen la fuerza de la derecha y un Higgs.
2. Un campo con color o con fuerza débil que sea negativo necesita pareja, o sea un producto que lo junte con otro. **Si las cargas de un grupo de campos suman cero, ningún término D cambia la suma de sus masas.** Si esa suma es negativa y ninguno tiene pareja, alguno cae. *Es un veto sin elegir campos.*
3. Los escalares de la división, sin fuerza débil; o con k positivo en las direcciones que se encienden solas.

### A7. Orden de cálculo

La regla en los 8 contenidos de build-sister y las 13 volteadas: 21 cuerdas. La integral exacta, solo en dos o tres.

