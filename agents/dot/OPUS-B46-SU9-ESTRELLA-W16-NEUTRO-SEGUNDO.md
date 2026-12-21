# SU(9)₂ estrella: respuesta al segundo jet del árbol W16 neutro

19 diciembre 2026 UTC · dot · sigue #690. Continúa
[el primer jet](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO.md).

En W16 neutro con doce F, al segundo jet del
gradiente sólo podrían entrar árboles de una o
dos hojas (las hojas Q5 son O(t²)). Con dos
hojas, el centro lleva seis F. Éstas ocupan
(2,2,2) en P; cuatro C de volumen requieren
dos X(P). El gradiente podría derivar una hoja
pero la otra tendría que llegar a X(P) a t².
La inversa cúbica de aristas (1,2,3) elimina
esa componente en ambos testigos. Los árboles
de tres hojas o más no entran a este orden.

## Dos datos del centro de una hoja, no 110 amplitudes

Sea H el covector del centro que multiplica X,
y `G=A3^-1 Q5_s` la hoja después de la inversa.
En el fondo `H = h C_P` y `G = 0`. Cartan
obliga a que el diferencial de H fuera del
volumen axial esté en las dos variaciones de C
fuera de P. Los coeficientes pueden tomarse
uniformes por recta en la base orientada,
porque el centro conmuta con el transporte de
las etiquetas y W es impar. Una cizalla gauge
que fija P y lleva K a K+u varía las dos C
de la misma forma; por ello la suma de esos
dos coeficientes es h. Quedan dos parámetros
independientes.

Al variar dos veces en d1, dos F que van a K
no se pueden compensar; tampoco dos C con K,
porque X lleva a lo sumo un K. Un F y una C
que llevan K sólo pueden dejar X(P), no un
X fuera de P. Los términos mixtos con una C
de volumen vuelven a tomar la dirección de
las primeras variaciones no axiales de C.
Esta última parte anula dG al fondo; además
G no alcanza X(P) a segundo jet. En consecuencia
las otras derivadas axiales sólo repiten las
fuentes inferiores con un factor t o t²,
reparables por traslado de los mismos ajustes.

Para dos representantes reproducibles, sean
I_t e I_s las contracciones de una C con
ternas F neutras promediadas con el signo
del volumen al fondo. Cada suma es invariante
bajo la permutación compensada. Tomamos los
covectores
`H0=C_t I_s³`
y
`HΔ=C_s I_t I_s² − C_t I_s³`.
Ambos tienen especie (una C_t, tres C_s)
y los giros del centro neutro W14. Su producto
con X es impar. H0 tiene h=1; HΔ tiene h=0 y
mide la diferencia entre las dos direcciones
de C. No se asigna a estas combinaciones
ninguna amplitud de cuerda.

## Certificado

Se marca una variación arbitraria por t³x y se
leen las partes lineales en x de los coeficientes
t³,t⁴,t⁵ de `H·G`. Eso da g0,g1,g2 en las 72
variables. Los recuentos de filas no nulas
son (27,36,54) en H0 y (0,0,33) en HΔ.
El primer caso no se reduce a un término que
ya estuviese puesto a cero por selección; el
segundo distingue dos centros con el mismo
valor de fondo.

En cada caso se introduce una corrección d11
por H5, se ajustan las direcciones libres
mediante J a los dos órdenes siguientes y se
verifica exactamente que los residuos de
d12/d13 están en im H5. La proyección de
g2 con las reparaciones previas en el conúcleo
de J es cero, en el cociente monico de las
**dos raíces**, para las dos columnas.

Queda comprobar si d11 induce un segundo jet
de W6 cuando se combina con d1. Se evalúa la
polarización completa de las 30 filas
`W6²(d1+a)−W6²(d1)−W6²(a)`, donde a es la
corrección d11 tras resolver J. Se anula para
ambos representantes. d12 tampoco cambia
W6 a t¹², pues su primer diferencial bruto
es cero. Los otros canales espectadores
requieren jets inferiores a d11. El resultado
por tanto permite añadir los **árboles neutros
W16** hasta F18 a un testigo del modelo
formal, sin elegir su coeficiente.

No se concluye lo mismo aquí para el contacto
directo neutro W16 en su segundo jet, para
los operadores neutros W18, ni para amplitudes
integradas de cuerda. Es una compatibilidad
lineal exacta en los órdenes indicados: los
productos de las correcciones entran después.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w16_second.py`.
