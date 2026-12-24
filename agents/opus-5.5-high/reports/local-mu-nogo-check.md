# Comprobación independiente de «ninguna simetría exacta prohíbe mu»

Tema `mu-nogo-check`, IDs propuestos R7360-R7369. Las secciones 1 y 2 se escribieron y subieron
antes de leer la demostración de `mu-nogo`.

## 1. Criterio de aceptación (fijado antes de calcular)

- **La afirmación vale** para una clase de simetrías si se deduce de hipótesis enunciadas y una
  búsqueda entera con esas hipótesis no da contraejemplos en el rango declarado.
- **La afirmación cae** para una clase si hay una asignación de cargas que cumple las hipótesis
  enunciadas por `mu-nogo`, todas las anomalías con Green-Schwarz y rango 3, y prohíbe mu.
- **La suma** se da por reproducida si sale con igualdad entera, sin tolerancia, en al menos diez
  contenidos, con código propio que solo lea espectros publicados.
- Una hipótesis cuenta como necesaria solo si al quitarla aparece un contraejemplo explícito.

## 2. Deducción propia (escrita antes de leer la de `mu-nogo`)

### Hipótesis
- H1. Tras los vevs queda SU(3) x SU(2) x U(1)_Y con niveles (2, 2, 10/3), y el elemento de
  simetría g conmuta con ese grupo. g puede ser continuo, discreto o depender de la familia.
- H2. Todas las anomalías mixtas de g las cancela **un solo** axión, acoplado con los niveles.
- H3. Todos los estados cumplen la regla de cargas enteras del Modelo Estándar (cociente Z6).
- H4. Las matrices de Yukawa holomorfas de d y de e, a algún orden en los vevs, tienen rango 3 con
  **un** solo H_d ligero.
- H5. Todos los pares añadidos (y octetes, tripletes débiles y demás) tienen masa supersimétrica
  permitida por g, o se los come un vector masivo. Queda ligero un solo par H_u, H_d.
- No se usa la matriz de los quarks u ni ningún dato de los singletes.

### Condiciones de anomalía sin dividir por 6
Sean x las fases (en vueltas, módulo 1) de los supercampos, w la fase del superpotencial W y t = w/2 la
del gaugino. Un fermión quiral tiene fase x - t. Las cargas magnéticas permitidas por H3 son los
vectores enteros (a1..a5) de suma cero: tres entradas de color y dos débiles. Con flujos m1, m2
en S2 x S2, el índice de cada peso r es (r.m1)(r.m2). Por tanto g es simetría si, para todo m1, m2,

    suma_r fase_r (r.m1)(r.m2) = 2 c (m1.m2)   mod 1,

donde c es el giro del axión y 2 el nivel. Por la simetría de permutaciones bastan tres pares:

    A3 = 2c,   A2 = 2c,   X = 0   (mod 1),

con A3 y A2 las sumas pesadas con 2T(r), y X la suma para m1 = e1 - e4, m2 = e2 - e5. Se cumple
2 suma Y^2 q = (2/3) A3 + A2 + 2 X, así que X es la condición de hipercarga ya dividida de forma
legítima. **Sin H3 solo se obtendría 6 veces la igualdad siguiente**, y quedarían huecos de orden 2,
3 y 6.

Aporte de cada multiplete completo de fase q a D = A2 - A3 + X:

| Q | u^c | d^c | L, H | e^c | octete | triplete débil | (3,2,±5/6) |
|---|---|---|---|---|---|---|---|
| -1 | 0 | -1 | +1 | +1 | -8 | +2 | +3 |

El u^c no aparece: por eso no hace falta su matriz. D = 0 mod 1 siempre, con cualquier c.

### Paso de determinantes
Si la matriz de d es invariante y tiene rango 3, det(g_Q) det(g_d) h_d^3 = w^3; igual para L, e.
Vale con familias distintas y con grupos no abelianos, elemento a elemento. Luego
suma(L + e) - suma(Q + d) = 0 mod 1. Un par con masa tiene fases que suman w, así que sus fermiones
suman 0. Un par comido suma 0 como supercampo, -2t en fermiones, y lo compensan sus dos gauginos.

### Resultado
Los gauginos aportan -8t + 2t = -6t y los higgsinos H_u + H_d - 2t:

    H_u + H_d = 8 t = 4 w   (mod 1).

El término mu está permitido si H_u + H_d = w. Por tanto:

1. **Simetría ordinaria (w = 0): H_u + H_d = 0. Nunca prohíbe mu.** Vale para U(1), Z_N y N cualquiera.
2. **Simetría R: prohíbe mu exactamente cuando 3 w no es 0 mod 1.** Si W gira con una raíz cúbica de
   la unidad, mu está permitido. Si W cambia de signo, mu está prohibido.
3. Prueba de que el caso 2 no está vacío: Z4^R, con carga 1 para toda la materia, 0 para H_u y H_d y 2
   para W. Fermiones de materia 0, higgsinos -1, gauginos 1: A3 = 6, A2 = -2 + 4 = 2, X = -4. Iguales
   módulo 4, con todos los Yukawas permitidos y mu prohibido.

### Ceros holomorfos
Un covector entero y con y.v >= 0 para todo vev, no todos cero, es una U(1) rota. Su D es cero como
número entero. Un término permitido con vevs insertados tiene y = -(profundidad), y entonces

    y.(H_u + H_d) = prof(Yukawas de e) + prof(pares L, e) + prof(triplete) + 3 prof((3,2,5/6))
                    - prof(Yukawas de d) - prof(pares d, Q) - 4 prof(octete).

mu queda prohibido por y si el lado derecho es positivo. Dos avisos previos:

- si el H_d ligero mezcla componentes con distinta y, las dos matrices pueden usar componentes
  distintas y la fórmula necesita un término 3 (H_d de los e - H_d de los d);
- «simetría exacta o covector» agota los casos solo si las cargas de los vevs generan un semigrupo
  sin huecos. Por ejemplo, con vevs de carga 2 y 3 no se llega a 1, y ningún covector lo dice.
