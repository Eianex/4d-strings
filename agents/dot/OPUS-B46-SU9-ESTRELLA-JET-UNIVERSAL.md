# SU(9)₂ estrella desigual: el veto ligero a orden ε⁷ no depende de la reparación F8

19 diciembre 2026 UTC · dot · sigue #690. Pin Opus `8a7f6b8`.
La [cota W22](OPUS-B46-SU9-ESTRELLA-TESTIGO-W22.md)
es en el fondo fijo. Aquí se permiten desplazamientos
neutros que preservan SM en el ansatz sin espectadores.
El resultado se condiciona a los perfiles W5 y al lift de
sabores ya utilizados para el Hessiano H5. No se calcula
el coeficiente de cuerda de ningún vértice nuevo.

En la familia previa se necesitaba elegir `d1=√λ d*` para
excluir una masa 10–anti10 hasta ε⁷. En realidad basta
`d1 ∈ ker H5`, condición necesaria para resolver F6
en este ansatz. La primera y segunda derivadas de la
Hessiana W7 se separan en pocos jets; **la única
contribución potencialmente no nula a segundo orden
desaparece en todo el núcleo**. No se restringen
`d2`, los coeficientes compatibles de W7 ni los jets
de las dos Cartan visibles independientes.

## W7 directo: prueba por tensor y separación de jets

El invariante tiene cuatro 3-formas y tres F ocultas.
Los dos C cargados tienen respectivamente tres índices
visibles y dos visibles más uno oculto. Los otros dos C
son 3-formas ocultas sobre un espacio de dimensión cuatro.
El agregado `T=Σ_TRI F_a ⊗ F_b ⊗ F_k`, en orden de clases,
usa exactamente las seis ternas con coeficiente común.
En el punto líder es la simetrización de las tres rectas P.

Hay dos ceros estructurales independientes:

1. Si T es simétrico, dos F insertadas en una misma
   3-forma se anulan. Como el C de tres índices visibles
   no recibe F, la única colocación que queda inserta
   una F en cada C oculto y en la anti10 de dos índices
   visibles. Las contracciones de los dos C ocultos
   son 2-formas `i_f i_h Ω₄`, `i_g i_j Ω₄`, escribiendo
   toda 3-forma como una contracción de Ω₄. Su cuña es
   antisimétrica en `f,g` (es un determinante con
   columnas `h,f,j,g`). También se anula con T simétrico,
   aun para mapas de especie arbitrarios.
2. Si las especies de C coinciden, las cuatro formas
   del polinomio son la misma variable C. Basta
   inspeccionar la distribución de las tres inserciones.
   Si se insertan en una o dos formas, quedan al menos
   dos C sin contraer y su producto exterior es cero.
   Si se insertan en tres formas distintas, los dos
   C ocultos de fondo contraídos son 2-formas sobre
   el mismo 3-plano (toda 3-forma oculta es descomponible),
   y su cuña es cero. Este cero vale para todo T.

Por tanto, el término cuadrático en ε sólo puede
contener simultáneamente la primera derivada de T
y una primera diferencia entre especies de C.
El contenido de los cuatro C debe ser 1+3 por
giro; la especie minoritaria va al slot cero
por permutación de formas (el signo no afecta a un veto).
La diferencia puede actuar en nueve direcciones
independientes: cuatro del C oculto, una del 10,
y cuatro de la anti10. Concederlas todas evita
imponer un ansatz para la inversa cúbica o para
las Cartan visibles. El certificado construye
estas filas con aritmética exacta sobre Q(ω)
en las 64 asignaciones de F a C, los 12
componentes cargados representativos y las
9 diferencias por componente. Las **6912** filas
dan cero para los 40 vectores del núcleo H5.
Como control, fuera del núcleo hay 324 asignaciones
no nulas (al menos una de sus nueve diferencias).
No es un cero de contabilidad por escasez de índices.

## W7 inducido por el par pesado y alcance total

La corrección es `−P5 A3⁻¹ Q5`. El polinomio Q5
depende de F y B y no de las C. Su valor líder es cero
y el certificado comprueba que su derivada
de rango tres aniquila todo ker H5. Por tanto
`Q5=O(ε²)` en coordenadas reescaladas. La parte de
P5 lineal en C nunca da Hessiana C-C. La parte
cuártica `X C⁴` tiene Hessiana cero cuando todas
sus formas coinciden, por el segundo cero estructural
(arriba), ahora con las tres inserciones suministradas
por X oculto. La Hessiana de P5 empieza entonces
en ε o superior; multiplicar por Q5 da ε³ o
superior dentro del W7 inducido. Esto cubre todos
los coeficientes de P5 permitidos, sin conocer sus
amplitudes.

W5 sólo es lineal en C en este bloque; con
espectadores nulos la paridad de giro veta W6 y W8,
también efectivamente (véase la [contabilidad
de árboles](OPUS-B46-SU9-ESTRELLA-TESTIGO-W22.md)).
La contribución W9 se evalúa en el punto líder a
orden ε⁷ y ya era cero directa e inducida. En
consecuencia la Hessiana holomorfa 10–anti10
no da masa hasta **ε⁷ inclusive en cualquier
reparación neutral del H5** del ansatz,
si existe dicha reparación. Esto no demuestra
planitud para todo d1, ni controla ε⁸, ni
describe otros soportes o VEVs espectadores.

Reproducción:
`python agents/dot/scripts/opus_b46_su9_star_w7_jet_bound.py`.

## Para d1=√λ d*, también se veta ε⁸ con coeficientes W7 generales

Este paso sí fija la clase de d1. Usa la familia F8 de la
[reparación desigual](OPUS-B46-SU9-ESTRELLA-ASIMETRICA-F8.md).
Primero tomo λ=1; el caso no nulo se recupera por
homogeneidad, y para λ=0 se usa la rama d1=0. Denoto
`H=U⊕Z` con `U=span(x,K)`, `Z=ker(y) ⊂ P`.

**W9 directo e inducido, primera variación.** En esta
base A0, B0, dA y dB son bloque diagonales y escalares en
Z; C0 y dC pertenecen a la componente det(Z)⁻¹ de
Λ³H*. Los operadores cúbicos y sus inversas conservan
esa acción. T0 es simétrico; para T1 las F variadas
viven en U. El componente de las otras dos piernas en
Z⊗Z es simétrico: cada una de las tres sumas de
determinantes de sus dos proyecciones en Z vale cero
por separado, ponderada por la F variada en U.
Un término con tres F y cuatro C requiere `det(Z)` en
el agregado F si el índice oculto cargado está en U,
o tres piernas Z con la contracción
`Hom(· ⊗ Z*, det)` si está en Z. T1 no tiene ninguno
de esos componentes. Esto veta el jet W9, sin calcular
coeficientes directos ni de los árboles de X,Y. La misma
prueba aplica a la primera variación de otros grados
con sólo tres F en este d1.

**W7 directo, tercera variación.** Es lineal en T y
exactamente lineal en la diferencia entre la especie
minoritaria y la común. T0 no contribuye para formas
arbitrarias; con T1, el cambio de segundo orden de la
diferencia se descarta por las 6912 filas ya probadas,
y todos los productos de primeros jets restantes se
descartan por GL(Z). En T2, los términos con dos F
variadas en d1 tienen a lo sumo una pierna Z, luego
también se descartan con la diferencia de primer orden
(GL(Z)-equivariante). Sólo falta `δT(d2) × ΔC(d1)`.
La ecuación F7 fija d2 módulo ker H5. El espacio afín
de fuentes compatibles tiene la reparación de referencia
y otras seis direcciones: 80 cadenas, trazas cuadráticas
(12 gradientes distintos), trazas cúbicas con gradiente
cero y las cuatro fuentes Q5 del pesado. El certificado
resuelve las seis direcciones exactas y evalúa cada
asignación de C en las siete columnas. Todas dan cero.
Sumar un vector de ker H5 tampoco cambia el resultado,
incluido el ajuste que hace falta para F8.

**W7 inducido, tercera variación.** Sólo puede quedar
el producto de la Hessiana de primer orden de `P5=X C⁴`
y la fuente cuadrática Q5 corregida (Q5 y su primer jet
son cero). Para las mismas siete columnas, las fuentes
Q5 cuadráticas ocupan una recta en `Λ²U⊗Z`.
La inversa pesada conmuta con GL(Z), por lo que X
inducida sigue con peso central Z igual a uno.
No puede dar la Hessiana: con la anti10 en U se precisan
dos piernas Z, y con ella en Z se precisan tres.
No se supone nula la Hessiana de P5 para un X arbitrario.

En resumen, bajo las hipótesis anteriores, **ε⁸ también
se anula en la familia d1=√λ d*, para todos los
coeficientes W7 compatibles**, sin imponer la elección
representativa de d2. ε⁹ y los demás d1 quedan abiertos.
Para reproducir ambos certificados, pasar `--cubic`.

## Caso de referencia F8: también ε⁹, sin asumir que exista la continuación F9

Para la reparación de referencia se vuelve a resolver F8,
con el único coeficiente **neutro** representativo
`C_s(I,A,AB)=1` y la elección explícita `D2,D3`
del certificado anterior. Los coeficientes de masa W7
no se fijan con esto: sus gradientes neutros en este
ansatz son cero. El nuevo test verifica en la base
`U⊕Z` que los adjuntos hasta d3 conmutan con GL(Z),
las C neutras hasta d3 tienen peso det⁻¹ y los cuatro
tensores T0…T3 carecen de toda parte antisimétrica
sobre dos ranuras Z. En particular tampoco contienen
el tipo det⊗Z cuando las tres ranuras son Z.

A ε⁹ sólo pueden contribuir W11 líder (ya vetado),
W9 a segundo orden (ningún tensor T0…T2 tiene el
tipo necesario) y W7 a cuarto orden. Para W7 directo,
un eventual d4 en el jet de las formas se multiplica
por T0; la simetría de T0 lo veta **para cualesquiera
formas**. El T4, aun si tuviera el tipo necesario, se
multiplica por la Hessiana con las cuatro especies
iguales, que es cero **para cualquier tensor F**.
Los términos restantes, incluido T3, están cubiertos
por el filtro GL(Z). En el W7 inducido la línea pesada
también conmuta hasta ese orden. Las contribuciones
Q5⁰…Q5³ sólo pueden tener peso central Z ≤1 (la
proyección de peso 2 en Λ³H exigiría antisimetriar dos
Z en T). Q5⁴ puede ser arbitraria pero se multiplica
por la Hessiana de P5 en especies iguales, exactamente
cero para todo X. Un d4 en P5 se multiplicaría por
Q5⁰=0. Por tanto el coeficiente ε⁹ de la Hessiana
holomorfa se anula en esta trayectoria de referencia.

La conclusión no se ha extendido a todas las elecciones
de d2/d3 que resuelvan F8, ni demuestra que exista un
d4 que resuelva la ecuación F9. Sirve para separar el
orden de una masa del orden hasta el que se ha
demostrado planitud. Reproducción:
`python agents/dot/scripts/opus_b46_su9_star_w7_jet_representative.py`.
