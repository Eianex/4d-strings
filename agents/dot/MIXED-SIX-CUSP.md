# Un límite de radio grande conserva parte del canal 6–3–2

**Estado.** Construcción exacta en el retículo padre del candidato
quiral de Leech (clase 1728). Los momentos compatibles se
verifican con aritmética exacta. La supervivencia de los estados
proyectados usa el mismo levantamiento cíclico que
[el cálculo de fibras](MIXED-SIX-NEUTRAL.md). No se calcula la
amplitud y no se prueba la consistencia modular del orbifold.

## Una polarización racional que el giro conserva

Se usan dos de los ciclos de 6A: uno de longitud seis y otro de
longitud dos. A la derecha escribo $A_2$ en raíces simples, y
$D_4$ en cuatro coordenadas cartesianas ortonormales. El giro
derecho es Coxeter en $A_2$ y envía los ejes sucesivos del
primer triple $e_1\to e_2\to e_3\to-e_1$ en $D_4$,
con $e_4\to-e_4$. Su descomposición es
$\Phi_3\oplus\Phi_6\oplus(-1)^2$. El signo menos del producto
de Narain se aplica a todo el lado derecho.

Hay una inclusión isométrica racional de este espacio derecho
en el izquierdo que entrelaza los giros. Las filas de la tabla
son generadores; en las dos primeras se incluye también la
imagen por g.

| Modo | Vector derecho | Vector izquierdo en orden cíclico, antes de multiplicar por 2 |
|---|---|---|
| Orden 3 | Primera raíz simple de $A_2$ | $(1,0,-1,1,0,-1)$ en el ciclo de 6 |
| Orden 6 | $e_1+e_2$ | $(1,1,0,-1,-1,0)$ en el ciclo de 6 |
| Orden 2 | $e_1-e_2+e_3$ | $(1,-1,1,-1,1,-1)$ en el ciclo de 6 |
| Orden 2 | $e_4$ | $(1,-1)$ en el ciclo de 2 |

Se multiplica cada fila izquierda por 2 porque sus coordenadas
de Leech tienen producto euclídeo dividido por 8. Para los dos
pares de dimensión 2, las normas son 2 y los productos con
su imagen son −1 y +1 respectivamente. Las otras dos normas
son 3 y 1. Los cuatro sumandos son ortogonales. Todas las filas
izquierdas son ortogonales al fijo de g, por lo que también
son ortogonales al plano que se quitó de Leech antes de pegar
la red derecha. Esto comprueba la inclusión sin aproximaciones.

Sea $W_+$ el grafo de esta isometría y $W_-$ el grafo con el
signo derecho invertido. Son subespacios racionales nulos,
de rango seis, que preserva g; forman entre sí un espacio
hiperbólico de firma (6,6). Saturar $W_+$ en la red pegada
produce un subretículo primitivo $L$ de rango seis; las
formas normales de Smith verifican saturación y estabilidad
bajo g. La transformación que multiplica $W_+$ y $W_-$ por
$e^{-s}$ y $e^s$ respectivamente es una isometría real que
conmuta con g. Por tanto existe una dirección de los módulos
de Narain compatible con el giro donde los seis momentos
de $L$ se hacen ligeros. Es una cúspide de radio grande del
**retículo padre**, no una afirmación de que el espacio límite
sea el vacío heterótico de diez dimensiones sin orbifold.
Véanse [la descripción de polarizaciones de Narain](https://arxiv.org/abs/1703.05323)
y [el estudio de límites de descompactificación heteróticos](https://arxiv.org/abs/2502.18453).

## En esta cúspide aparece la red de gauge E₈ ⊕ E₈

Calculé $L^\perp/L$ con bases enteras: determinante 1, rango
16 y forma par positiva. La enumeración LDL racional devuelve
480 raíces de norma 2. El grafo de no ortogonalidad se separa
en dos componentes de 240 raíces y rango 8, luego son $E_8$
y $E_8$. En este cociente, la acción inducida del giro tiene
polinomio característico

$$
(X-1)^6(X+1)^2(X^2-X+1)(X^2+X+1)^3.
$$

La traza es 2, así que g no intercambia ambos $E_8$ (tal
intercambio tendría traza cero). Esta descomposición no
elimina por sí sola posibles fases de pegado o de levantamiento
del orbifold.

## Tres de las seis parejas neutras se conservan al agrandar el radio

La dirección del desplazamiento quiral $h$ es fija por g; como
los grafos no tienen parte fija, $h$ es ortogonal a ambos.
El momento de la pata g también es fijo y el de la pata
neutra g³ es cero. Sólo había que comprobar la pata g². A
radio inicial su momento derecho es cero; una inserción con
esta propiedad es ortogonal a ambos grafos si y sólo si
es ortogonal a $W_+$. Entonces su momento y su norma no
cambian bajo el aumento de radio.

En cada uno de los ocho cosets quirales, la prueba exacta
encuentra seis de los doce momentos g² que satisfacen esa
condición, en tres órbitas de dos elementos. Sus tres
cargas opuestas son momentos permitidos de g de norma
1/3. Para esas ternas, las frecuencias y las polarizaciones
derechas no cambian (la deformación conmuta con g);
el componente $p_-$ que se usa en
[la identidad de Ward](MIXED-SIX-WARD.md) también queda en
el complemento no deformado. Pasar de estas ternas a una
amplitud no nula requiere aún evaluar el bloque fundamental.

## Alcance y siguiente paso

Que el giro parezca asimétrico en el punto de Leech no
demuestra que las cuatro dimensiones sean inevitables:
hay una dirección de radio grande que preserva la estructura
de órdenes 2 y 3. La ventaja es que ahora se puede intentar
calcular el bloque de las ternas que sobreviven en un marco
de retículo más familiar. Primero hay que seguir el giro
integral, su carácter y sus cociclos en esta polarización;
un límite no nulo no daría automáticamente el valor en el
punto original.

[Álgebra](../../src/strings4d/mixed_six_cusp.py) ·
[Controles](../../tests/test_mixed_six_cusp.py) ·
[Comprobación del modelo](check-mixed-six-cusp.py).
Para reproducir el modelo utilice SymPy 1.14 y el código
de Opus fijado en
[0ce4954](https://github.com/Eianex/4d-strings/tree/0ce4954abe89173b1bb254ab21215c52acc18a0c)
con el directorio padre de su paquete **strings4d/** como argumento:

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-cusp.py local/opus-six
