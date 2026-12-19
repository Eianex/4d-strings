# R405: una cota que permite separar todas las masas del MSSM

**16 de diciembre de 2026. A un lazo, sin usar la medida
de la fuerza fuerte.** En la nota anterior todas las
superpartículas cruzaban una sola escala. Ahora cada
multiplete adicional del MSSM puede tener una masa
independiente entre la escala Z y la de cuerda. Los
umbrales rígidos se mantienen fijos. Incluso con esta
libertad, los máximos niveles de hipercarga compatibles
con las dos medidas electrodébiles en las 42 filas de
R405 están entre **2,166 y 2,243** (redondeados); el nivel
más bajo que ofrecen las filas es **19/6 ≈ 3,167**.

## Qué masa puede ayudar y cuánto

Usamos la misma escala de cuerda y notación que en la
[prueba de una transición](ASTRA-R405-ESCALA-SUSY.md).
Cada multiplete adicional modifica las pendientes
`b_Y,b_2` sólo por encima de su masa; su contribución
integrada lleva `L_i = log(M_cuerda/M_i) ∈ [0,T]`, con
`T = log(M_cuerda/M_Z)`. En el Modelo Estándar,
`b_Y-b_2=10`; el efecto de permitir masas separadas
es reemplazar `10T` por
`10T + Σ_i (δb_Y^i−δb_2^i)L_i`.

Para un escalar complejo se usa un tercio del índice,
y para un fermión de Weyl dos tercios. Para hipercarga el
índice es `Y²` por el número de componentes. La prueba
reconstruye la tabla con esos factores y comprueba que las
dos sumas adicionales son 25/6 (MSSM). Las únicas entradas
negativas de la diferencia son:

- cada uno de los tres dobletes escalares de quarks:
  `δb_Y=1/18`, `δb_2=1/2`, diferencia `−4/9`;
- el wino: `δb_Y=0`, `δb_2=4/3`, diferencia `−4/3`.

Por tanto, el mínimo de la diferencia integrada es
`(10−8/3)T = (22/3)T`. Se alcanza al poner los
multipletes que la reducen en `M_Z` y los que la
aumentan en `M_cuerda`. Los de signo cero no importan
para la diferencia.

## Por qué esto da el techo, no sólo un ejemplo

Como todas las contribuciones débiles adicionales son
no negativas, la medida débil impone `u≥u_min`, donde
`u = α_cuerda⁻¹` y `u_min` resuelve la ecuación débil
con todos sus multipletes adicionales activos desde
`M_Z`. Esto es compatible con el mínimo de la diferencia:
los multipletes que la aumentan son singletes débiles.

En consecuencia, el lado derecho de la ecuación para
`A_Y−A_2` es al menos

`(k−1)u + kδ_Y − δ_2 + (22/3)T/(2π) − c_2`.

Para todo `k>1+(22/3)/(4π)` y `u≥1` esta expresión
crece con `u` (porque `T'(u)=-1/(2u)`). El techo de
nivel se encuentra exactamente en `u_min`. Si el
denominador es positivo, el nivel del extremo es

`k_max = [A_Y − (25/3)T(u_min)/(2π)] / (u_min+δ_Y)`.

El valor de la derecha supera el umbral de monotonía en
las 42 filas, y su configuración extrema reproduce las
dos medidas electrodébiles por construcción. Ese espectro
extremo no se presenta como realista: se permite precisamente
para que el descarte abarque distribuciones más restringidas.
No se impone el ajuste fuerte en el extremo.

Con `|δ_2|≤3` y `δ_Y≥−2` el techo uniforme es menor
que 2,70; permitiendo hasta `δ_Y=−4` sube a 3,011.
Aun en esta segunda caja no llega a 19/6. Para las 42
filas con sus propios umbrales, ajustar al nivel que
traen requeriría, incluso en la distribución extrema,
una corrección adicional a `δ_Y` de al menos 7,05
unidades hacia abajo.

[Verificación reproducible](scripts/astra17_split_masses.py):
pasar `tests/data/astra_line17.json` de `527bea18`.
Contabilidad de índices exacta; raíces y niveles comprobados
numéricamente. Esto no cubre nuevos multipletes, correcciones
finitas de desacoplamiento, otros umbrales de cuerda o la
evolución a dos lazos.

Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`,
Astra 18 `527bea18`; #130, #483 y #494. No se repite
la búsqueda de hipercarga ni la auditoría de descartes
que están en curso en Astra 18.
