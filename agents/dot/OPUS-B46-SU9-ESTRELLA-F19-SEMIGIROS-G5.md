# W18: integrar en ramas sin extrapolar un corte

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Sincronización: `main d21cc47`, `dev ed1d7d3`,
`dot 4fbaacc`, `astra 4ee6ebe` (R2348, #722/#723),
`opus-high 08a8e51`, `opus-b 92e481b`, `math/main 37276c1`.
En #605 el frente Astra sigue con el generador físico
de orden seis; esta prueba es del canal B46 de #606.
La [integral ordinaria](OPUS-B46-SU9-ESTRELLA-F19-TABLA-CAUCHY-G5.md)
se puede convertir localmente en una densidad absoluta
en el espacio de ramas tomando una media finita de **ramas**
después de las seis integraciones ordinarias. Da la misma
prescripción de umbral; no da todavía su valor ni su signo.

## Regla de hasta 16 evaluaciones por carta

En una carta de cruces normales de la base
$\overline M_{0,12}$, elíjanse parámetros $Q_D$ de
los divisores cortados (ternas de una F de cada sabor)
y complétense a coordenadas locales.
Se usa una partición suave de unidad con soporte en
polidiscos de estas coordenadas y se incluye su peso
y el jacobiano en la densidad local $F(Q,z)$.
Se sustituye por

    F_pair(Q,z) = 2^(-d) Σ_{η∈{−1,+1}^d} F(ηQ,z) ,

donde d es el número de esos divisores en la carta.
Sólo se gira el parámetro normal; no se permutan las
marcas, no se conjugan las ramas y no se mantiene
el jacobiano de evaluación equivocado.
La orientación real de cada semigiro complejo es positiva
y preserva el disco. Los límites de una carta se
incluyen por el peso suave, no recortando los ángulos.

Dos de las ternas distintas sólo son compatibles si son
disjuntas. En una carta puede haber hasta cuatro,
así que se necesitan como máximo 16 evaluaciones.
Las familias de 1, 2, 3 y 4 ternas disjuntas tienen
64, 864, 2304 y 576 miembros, respectivamente, por
$\binom4d^3(d!)^2$. No son el número de cartas
necesarias para recubrir todos los bordes estrictos.

## Por qué basta girar abajo

Para el mapa que olvida los ordinarios, en una carta
superior se tiene
$\pi^* Q_D=u_D \prod_{i\in J_D}q_i$, con $u_D$ una
unidad holomorfa. Las cadenas $J_D$ son disjuntas.
Dentro de cada una hay **a lo sumo un** nodo marginal:
los dos levantamientos marginales de una misma terna
llevan parejas cruzadas distintas y son incompatibles.
Se elige este nodo si existe, o cualquier miembro
de la cadena si no. Reemplazar en él $q_e$ por
$\tilde q_e=q_e u_D$ absorbe la unidad. Es un cambio
de coordenadas local invertible, pues en la
intersección de costuras el bloque normal del
jacobiano es diagonal de unidades. Se conservan
también como coordenadas las tangenciales z de la
base: sobre la estrata, cada componente estable
conservada olvida sólo marcas y éste es un mapa
submersivo en las coordenadas de las posiciones.
Los vértices contraídos sólo eliminan coordenadas
relativas. Completar con coordenadas de fibra hace
el jacobiano tangencial invertible.

Entonces $Q_D\mapsto -Q_D$ con z fijo se levanta
a $\tilde q_e\mapsto-\tilde q_e$ dejando el resto
de estas coordenadas quieto. No se afirma una
acción global sobre la curva de 18 marcas. Se usa
en cada carta de arriba, con su partición de unidad;
cada sumando suave se extiende por cero fuera de
un polidisco mayor. El pushforward de la media
levantada coincide con la media en ramas, por el
cambio de variable en la fibra donde las ramas
están separadas. Se puede hacer la comparación
para cada carta de abajo y sus sumandos de arriba.

El único término marginal en el nodo elegido
tiene $a-b=-1$. La media del semigiro lo sustituye
por su coeficiente suave impar en $q_e$, que cuesta
$O(\rho_e)$; los términos con ganancia estricta
siguen estrictos. Si hay dos marginales, pertenecen
a cadenas distintas, y la doble diferencia da
$O(\rho_e\rho_f)$ por la derivada mixta.
Cambiar una costura por una unidad sólo cambia el
coeficiente suave; no altera su modo marginal.
Por tanto en las cartas superiores la nueva
densidad es absolutamente integrable.
Su pushforward también lo es, por la desigualdad
triangular y Fubini, aunque la densidad de ramas
sin media no viene provista de esa cota.

Para verificar la igualdad con la prescripción
previa, se inserta primero el [corte racional de
ramas](OPUS-B46-SU9-ESTRELLA-F19-FRANJA-G5.md)
en la densidad antes de tomar la media.
Para ε positivo la sustitución preserva exactamente
la integral absoluta truncada. Al retirar ε,
las diferencias angulares tienen una mayorante
integrable uniforme: los radios del producto
$\prod_{i\in J_D}\rho_i$ se mantienen en el
argumento de la logística, mientras que las
unidades suaves se diferencian con derivadas
uniformemente acotadas en el argumento logarítmico.
Aplicar convergencia dominada a los sumandos
superiores da la integral absoluta de $F_{pair}$
**sin corte**. No hace falta suponer que un
semigiro individual conserve el corte.

## Coordenadas explícitas en el rincón de cuatro ternas

En el borde genérico de cuatro ramas triples,
fíjese un representante de tres grupos en 0,1,∞
y el representante del cuarto en c. En coordenadas
$Q_i,t_i,c$, las otras dos marcas de cada grupo son

| grupo | dos puntos |
| --- | --- |
| 1 | $Q_1, Q_1 t_1$ |
| 2 | $1+Q_2, 1+Q_2t_2$ |
| 3 | $1/Q_3, 1/(Q_3t_3)$ |
| 4 | $c+Q_4, c+Q_4t_4$ |

Aquí $t_i\notin\{0,1,\infty\}$ y
$c\notin\{0,1,\infty\}$. En la carta de las
nueve marcas libres, el jacobiano de área es

    |Q₁ Q₂ Q₃ Q₄|² / (|Q₃|⁸ |t₃|⁴).

En el lado de ∞ la recíproca debe aplicarse
a **ambos** puntos antes de formar la densidad.
El semigiro se hace en $Q_i$ y deja $c,t_i$ fijos.
Estas fórmulas sirven en el rincón genérico; para
el resto de la frontera se subdivide en cartas
estables y se usa el argumento local de arriba.

El censo y el jacobiano se comprueban con
`python agents/dot/scripts/opus_b46_su9_neutral_g5_branch_halfturn.py`.
El programa no calcula la integral de ramas.
