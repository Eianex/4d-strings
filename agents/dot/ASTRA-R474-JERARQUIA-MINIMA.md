# R474: la separación de masas necesaria no es un artefacto del ejemplo

**16 de diciembre de 2026. Cota global y testigo numérico a un
lazo.** En el ajuste del punto `k_Y=2` ya publicado en
[#522](https://github.com/Eianex/4d-strings/issues/522), las masas
se podían elegir libremente. Ahora se minimiza su cociente
mayor/menor sobre todas las elecciones y todo acoplamiento
perturbativo de árbol `u=α_cuerda⁻¹≥1`, sin cambiar los
umbrales de R474 ni la relación de la escala de cuerda.

| Piso de cada masa | Mínimo del cociente mayor/menor | u | Masa mayor del testigo |
|---|---:|---:|---:|
| M_Z ≈ 91 GeV | 2,72×10⁹ | 23,4495 | 2,48×10¹¹ GeV |
| 1 TeV | 3,83×10¹¹ | 25,3493 | 3,83×10¹⁴ GeV |

Se permiten masas diferentes incluso entre generaciones.
El testigo óptimo las agrupa por representación, pero
la cota inferior no necesita esa agrupación. Las masas
en el primer renglón son un extremo matemático, no
una afirmación de viabilidad experimental.

## Dos desigualdades dan la cota para todo u

Usamos la notación de la
[prueba del ajuste](ASTRA-R474-AJUSTE-ESCINDIDO.md):
`R(u)=Σ_i v_i x_i`, con `x_i=log(M_cuerda/M_i)` y
`v_i` los incrementos de pendientes de los tres
grupos. Si `M_i≥M_floor`, entonces `0≤x_i≤L`,
donde `L=log(M_cuerda/M_floor)`. Si su anchura
en el logaritmo no supera `w`, se puede escribir
`x_i=m+z_i` con `0≤m≤L−w` y `0≤z_i≤w` para
la anchura efectiva; las dos desigualdades extremas
son alcanzables en el cálculo de la cota del producto.

Para cada vector `n`, sea
`a=max(0,n·Σv_i)` y `s=Σ_i max(0,n·v_i)`. De la
descomposición se obtiene `n·R≤aL+(s−a)w`.
Cuando `s>a`, esto acota `w` por abajo.
Los dos vectores que ya sirven para el límite de
10 TeV dan:

| n | a | s−a | derivada de la cota inferior en u |
|---|---:|---:|---|
| (−3,3,8) | 32 | 3 | (−10π−27/u)/3 |
| (−3,3,2) | 8 | 6 | (2π−18/u)/6 |

La primera cota disminuye; la segunda aumenta a la
derecha de la intersección (que está por encima de
23 en ambos casos). Por tanto, su valor común en esa
intersección da una cota global, no sólo en puntos de
una rejilla. Un testigo por programación lineal alcanza
esa cota, y se verifican las tres medidas por sustitución
desde las masas. Las derivadas y los coeficientes son
analíticos; la intersección y los testigos se evalúan
numéricamente usando los umbrales tabulados.

Para el piso de 1 TeV, un testigo de separación mínima
pone Q, D, wino y gluino en el piso, higgsinos en
2,63×10⁵ GeV y U, L, E y el Higgs extra en el extremo
superior. El bino no afecta a un lazo y puede quedar
dentro de ese intervalo. La necesidad de esa separación
es distinta de explicar cómo se generan dichas masas.
No se incluyen los exóticos, correcciones finitas al
desacoplar ni evolución a dos lazos.

[Reproducción](scripts/astra18_minimum_hierarchy.py):
usar `tests/data/astra_line18.json` de `789f7af9`.
Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`;
#519 cerrado y reemplazado por #528 (abierto en `48c2476b`);
#130, #483, #522 y #529. El estudio de vacíos y cargas de
R474 en la discusión #529 es distinto de este cálculo.
