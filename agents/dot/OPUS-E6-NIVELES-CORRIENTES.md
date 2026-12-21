# El modelo E₆ de Opus: los tres niveles son 2, no 3

21 dic. 2026 · Revisión de #796–797 (R5029–R5031), en el testigo de
transposición de dos bloques. Pins: Opus-b `3080cb0`, dot `26b394b`,
Opus-high `e53a056`, Astra `2778e76`, main `d21cc47`,
dev `ed1d7d3`, math/main `37276c1`.

## Álgebra y normalización

El conteo de tres A₂ de R5031 se confirma, pero la norma 2/3 que
allí daba nivel 3 es la de **la proyección** sobre seis corrientes
de Cartan de la red. No incluye las ocho corrientes neutras de
órbita de raíces. Reconstruyendo los corchetes de las 32 corrientes,
las 14 neutras conmutan y forman el Cartan completo. Las 18 restantes,
todas de multiplicidad uno, dan tres ideales A₂ que conmutan entre sí.
El álgebra es **su(3)₂ ⊕ su(3)₂ ⊕ su(3)₂ ⊕ u(1)⁸**, no una afirmación
sobre el cociente global del grupo.

El cálculo usa las 168 raíces puramente izquierdas ortogonales al
plano espaciotemporal, las órbitas de g y los signos del levantamiento
estándar. Para cada órbita se mantiene la combinación invariante
exacta, si existe, usando la fase del shift en ℚ(ζ₆). Esto reproduce
la multiplicidad de cada carga del motor modular. La parte de polo
simple se calcula con el cociclo de la red: una pareja de raíces
de producto −1 da la raíz suma, y una pareja opuesta da una corriente
de Cartan. El polo doble da la forma invariante completa.

Para cada pareja opuesta se obtiene el corchete H, se reescala
hasta que [H,E]=2E y se calcula su polo doble con H. El resultado
es 4 en los 18 casos, o k=2, en los ocho cosets quirales del
testigo. En particular la norma completa de raíz es 1, con
componente omitida de norma 1/3. El reparto por bloques da
una contribución de nivel 1 por cada E₆ permutado y cero en los
otros dos: comprobación directa del origen diagonal. Para el
marco de niveles afines, véase [Dienes y March-Russell](https://arxiv.org/abs/hep-th/9604112).

## Familia quiral: límite del sector que da los tripletes

En los sectores θ y θ⁵, no hay fermión que transforme bajo dos
de los tres A₂, ni siquiera antes de restar quiralidades. Si hubiera
un producto de dos irreps no triviales, de su estado de peso
máximo se podrían aplicar un descenso en cada factor y ambos
descensos juntos. El proyector de carga daría un rectángulo
(q, q+α, q+β, q+α+β) con el mismo peso derecho, y α y β en
factores distintos. Las 18 proyecciones de raíz son distintas y
ninguna es nula; el censo de cargas no tiene esos rectángulos
en θ o θ⁵ en ninguno de los ocho shifts.

Por tanto, los tripletes de esa procedencia no pueden ser
dobletes débiles bajo otro factor que conmute con color,
incluso si se elige color diagonal. Si un factor interviene
en la incrustación de color, su centralizador dentro de él
no aporta SU(2); si no interviene, el fermión de un solo
factor no adquiere a la vez color y carga débil. En θ⁰ y θ³
sí aparecen rectángulos candidatos: no constituyen una
prueba de bifundamentales ni una exclusión del modelo completo.
Tampoco se extrapola a otros puntos o a líneas de Wilson.

Reproducción desde `dot` con el checkout de Opus-b fijado arriba:

```sh
PYTHONPATH=/ruta/opus-b/src:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_e6_full_currents.py /ruta/opus-b --matter
```
