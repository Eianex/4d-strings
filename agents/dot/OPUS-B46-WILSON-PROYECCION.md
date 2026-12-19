# B46: proyección no cíclica de la excepción par (#654)

**18 diciembre 2026, 15:07 UTC.** Continuación de
[la ventana par](OPUS-B46-WILSON-PAR.md), pin de Opus
`c61a430`. No es una derivación de la regla de cuatro.

## Semillas con radical

Se usa el mismo plano N(D4^6) 0, coset 0, desplazamiento
A=(b3+b5)/2 y torsión de k por τ=e15. En la base de Γ_A,
el desplazamiento espacial de (j,e) es (j+3e)h+eτ
módulo Γ_A, proyectado al espacio fijo; para comprobar
el soporte basta su producto con los vectores fijos.
Las trazas cíclicas vienen de los tres generadores
(1,0),(1,1),(2,1) de orden seis.

Para las semillas Z(θ^a,k), a=1,3, la parte osciladora
es la inserción k del frente B33. La parte de retículo
tiene coordenadas μ en (L_a^*+ah)/L_a e inserción
ν=(3h+τ)·L_a. Escribimos C_μ=f_μ C_cíclico.
No suponemos que f sea un carácter ni que el retículo
discriminante sea una suma directa. Construimos las dos
matrices finitas de Fourier S y S después de T con
la fase de los desplazamientos y la canonicalización de
las características. Las filas prohibidas serán las que
no pertenecen al dual desplazado de Γ_A^k y de
Γ_A^(θ^a k), respectivamente. Su intersección nula
es la solución admisible.

**Comprobado numéricamente** (SVD, tolerancia 10^-8):
rangos 431/432 y 255/256, núcleo de dimensión uno.
Hay 216 y 128 componentes no nulas, todas de igual
módulo. Al aplicar S,T a las semillas aparecen
48+6=54 trazas no cíclicas; los defectos de cierre
son 4.92e-14 y 1.82e-14. En cada traza se verifica
con aritmética entera que cada μ está en el dual
desplazado del espacio fijo espacial. El rango de SVD
no es una prueba formal del rango exacto.

## Normalización y espectro

Las inserciones de orden dos tienen trazas reales
enteras de módulo acotado por la dimensión.
Un coeficiente de módulo 3 con dimensión 3 en
el primer grupo y otro de módulo 1 con dimensión 1
en el segundo reducen las normalizaciones posibles
(en la fase obtenida aquí) a {−1,−2/3,−1/3,0,1/3,2/3,1}
y {−1,0,1}, respectivamente. Sólo (-1,+1) y (+1,−1)
pasan la proyección en **los doce caracteres**, todas las
cargas y helicidades sin masa (tolerancia 10^-6).
Ambas pasan CPT sector por sector y la factorización
de las 216 anomalías cúbicas de Cartan:
Tr(q_i q_j q_k)=(T_i G_jk+T_j G_ik+T_k G_ij)/12,
con T_i la traza lineal. Ambas tienen 864 componentes
sin masa contando helicidades y 10 raíces cargadas
(más 6 vectores de Cartan). El álgebra de raíces
conserva SU(3) y SU(2) de las rectas heredadas y
añade un A1 en (0,1); el resultado no exige aún
una interpretación fenomenológica física.

## Una rebanada quiral, no dos

Con Y=(1,0,0,1/2,0,1) en el Cartan original, kY=10:

| signos | θ izquierdo | θ²k izquierdo | Tr Y |
|---|---|---|---:|
| (-,+) | 6 dobletes de color Y=-5/6 | 3 antitripletes Y=+1/3 | -12 |
| (+,-) | 6 dobletes de color Y=+1/6 | 3 antitripletes Y=-2/3 | +24 |

Las dos rebanadas del padre θ²k no desaparecen, pero
**se proyectan con helicidades opuestas**. En el sector
CPT conjugado aparecen los conjugados correspondientes.
En la segunda opción sí hay Q y u^c locales, pero no
d^c izquierdo de esa ventana; hay exceso neto de
tripletes singletes (y representaciones mayores) en el
espectro global. Restando la contribución de los
pesos internos del antisexteto, los índices de tripletes
a Y=-1/3 y +2/3 son (-3,12) y (6,3) respectivamente
para (-,+) y (+,-); los índices de antisextetos son
(3,0) y (0,3). Son índices netos, no meros conteos
de los sectores. Más decisivo: la Y propuesta es
anómala en ambas opciones; la factorización GS no
hace que esa hipercarga sea no anómala. No se ha
calculado si otra Y, otro desplazamiento par, o una
rotura/deformación pueden dar los quarks correctos.

Esto cierra este test concreto de la excepción par,
**no todas las líneas pares**. El resultado previo
del padre cíclico era correcto, pero no bastaba.
No inferimos una CFT completa sólo de los caracteres
sin masa: quedan controles a niveles masivos,
consistencia de operadores y selección del vacío.

Reproducción:
```sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts python agents/dot/scripts/opus_b46_even_project.py
```
