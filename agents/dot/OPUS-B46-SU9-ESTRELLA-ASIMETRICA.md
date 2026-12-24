# SU(9)₂: estrella asimétrica, F6 robusta y una ecuación de amplitudes W7

19 diciembre 2026 UTC · dot · sigue #690. Pin Opus `8a7f6b8`, dot `c49b022`.
[Teorema formal condicional y protección S3](OPUS-B46-SU9-ESTRELLA-S3-TODO-ORDEN.md).

La simetría S3 permite una planitud formal a todo orden,
condicional al lift físico, pero protege pares vectoriales.
**No es necesario conservarla en el orden líder.** Hay una
familia exacta de estrellas con las tres aristas de norma
diferente, sin nueva fuente hasta F6. Para una elección
(1,2,3) obtengo una obstrucción de rango uno a la
reparación F7 de orden ε³ (sin desplazamiento de orden ε²).
La escribo como relación explícita de 24 contracciones
de W7, todas con un producto mixto de adjuntos.
No es un no-go de la rama asimétrica: el coeficiente
físico puede obedecer esa relación, o una deformación
de orden ε² puede contribuir cuadráticamente. Ésta es
una nueva reducción del problema de amplitudes.

## 1. Deformación real física líder y no gauge

Mantengo los nueve F en las mismas rectas P, los C en
Λ³P, B=−A (en la normalización c=1 de W5).
Sea el bloque oculto

    A_H = [[0,0,0,x],[0,0,0,y],[0,0,0,z],[x,y,z,−28]].

En el bloque visible quedan diag(4,4,4,8,8).
Los adjuntos son hermíticos y de traza cero: sus D
canónicas se anulan. El balance entre F y C y los D
espectadores se conserva, ya que las F y los C no
cambian. Con x,y,z no nulos, los adjuntos conectan
todas las rectas a K, preservando SM × SU3 espectador
y no otro U1 oculto. La cúbica es la misma y A3
es invertible cerca de la estrella original; se
verifica exactamente rank84 para (1,2,3).

No es una copia gauge de la estrella S3: el observable
por sabor F† A† A F / (F† F) vale x², y², z² según
recta. Con (1,2,3) los tres valores 1,4,9 son
distintos, y cualquier elemento no trivial de S3
permuta al menos dos. No se puede compensar mediante
gauge. No se cambia el grupo gauge SM.

La planitud F5 de toda esta familia se prueba sin
escaneo. En la estrella simétrica el mapa H5 sobre
variaciones adjuntas opuestas (δB=−δA), con C y F
fijos, tiene rango8 de16. Su núcleo es generado
exactamente por las seis entradas P↔K, la diagonal
común de P y la diagonal K. Para extender esta
afirmación lineal a la familia, nótese que para
F fijos las sumas de cuñas T(A),S(B) con una inserción
son cero para **todo** adjunto: las seis permutaciones
de colores entran una vez y las dos piernas sin
inserción son iguales en su tratamiento. Por ello
la variación de C_s por la eliminación pesada no
contribuye a F5 en esa familia de F fijos. Con B=−A,
C_s=C_t, las derivadas F de W5 son lineales en A.
El núcleo adjunto calculado es así una familia
exacta F5, no sólo un espacio tangente. La diagonal
P común se fija a cero para F6 robusta. Los adjuntos
opuestos y la normalización F/C se reescalan como
#690 para cualquier cociente común físico W5 r≠0;
los coeficientes posteriores se entienden en esas
coordenadas reescaladas.

Cada uno de los 42 W6 espectadores sigue siendo
cero individual: las ternas U monocromáticas tienen
dos piernas F proporcionales, y las torcidas tienen
tres colores distintos, con una inserción cuyo
elemento diagonal P es cero. No hay fuente W6
ligera no espectadora. Esto no requiere el cálculo
de ninguna amplitud W6.

## 2. F7: una obstrucción nueva y reproducible

Para el punto desigual (1,2,3), el Hessiano ligero
neutro H5 es otra vez de rango32 sobre Q(ω).
Se vuelve a calcular cada columna, no se usa el
Hessiano de la estrella simétrica como sustituto.

Los coeficientes de cada contracción W7 de las
seis ternas TRI se transportan comúnmente en orden
de clases, **si** el lift físico de #690 existe.
El fondo ya no es S3-invariante; no se puede invocar
el teorema Ward/signo de la estrella simétrica.
Además en las palabras de longitudes (0,1,2) el
vector de cuña sin contraer puede ser no nulo
(aunque C veces el vector sea cero). Incluyo en
la derivada la contribución de δC_s=δC−C(δA₃+δB₃)A₃⁻¹
multiplicada por ese vector. Ignorarla daría un
resultado incorrecto.

Las 80 palabras de tres adjuntos y las 18 con
traza2 generan un espacio de gradientes de rango5.
Se obtiene

    rank H5 = 32
    rank [H5 | G7] = 33
    rank (ker H5)^T G7 = 1.

Las 18 trazas2 no participan en la obstrucción.
El único vector de obstrucción soporta exactamente
24 palabras: permutaciones de las tres piernas
de longitudes (0,1,2), con la palabra de longitud2
igual a AB o BA, la de longitud1 A para C_s o B
para C_t (giro). Si κ designa el coeficiente de
la contracción en el orden de clases de #690
(normalizado por las reescalas de los VEVs),
la condición exacta de compatibilidad directa es

    Σ_{π∈S3} sgn(π) [
      κ_s(π·(I,A,AB)) + κ_s(π·(I,A,BA))
    + κ_t(π·(I,B,AB)) + κ_t(π·(I,B,BA))
    ] = 0.

Los AB y BA tienen **el mismo signo**, no el de un
conmutador; el signo alterna al permutar las tres
longitudes entre clases. No hemos calculado si
esa combinación se anula para los coeficientes
de cuerda. No basta suponer que la fuerza W7
es simétrica bajo el S3 de sabores: eso ya se
usó para sumar las seis ternas en cada tipo.

Certificado directo: en las 72 coordenadas del
Hessiano anterior (F 0–35, C 36–39, A/B intercalados
40–71), el vector t de entradas no nulas

    (38,1),(39,2),(40,−2),(42,−4),(44,−6),(46,−56),
    (48,1),(50,2),(52,3),(54,28)

satisface H5 t=0 exactamente. Su producto con la
columna C_s(I,A,AB) es −52 y con las 98 columnas
es exactamente −52 veces la fila alternante
indicada. Así un coeficiente de esa palabra aislada
no se podría compensar mediante el desplazamiento
v=εv0+ε³δ. No se asegura que dicha palabra tenga
amplitud física no nula o independiente.

Por otro lado, la eliminación pesada da el mismo
tipo de fuente −P5 A3⁻¹ δQ5 (Q5 vale cero en el
fondo). Se calcula δQ5 con A/B asimétricos: su
rango es 3 y **todo** su espacio de filas transpuesto
está en la imagen de H5. No añade una condición
a la relación anterior, ni la cancela. Para toda
combinación compatible, la solvencia lineal se
verifica quitando de cada columna su múltiplo de
la columna obstructora; el rango de [H5 | compatibles]
vuelve a 32 (espacio conjunto de fuentes compatibles de rango6).

Alcance: una expansión más general
v=εv0+ε²δ1+ε³δ2, con δ1 en ker H5, puede dar
una fuente cuadrática de W5 a la ecuación F7.
También se podrían mover espectadores, u otros
parámetros líderes, o recibir relaciones físicas
entre las amplitudes. **No se ha excluido ninguna
de esas posibilidades.** La condición es necesaria
y suficiente para el problema lineal de corrección
especificado (δ1=0), con W7 simétrico en sabores.

## 3. F8 si se cumple la condición W7

En el fondo (1,2,3), las 18 sumas simétricas de
derivadas W6, incluidas las derivadas del compensador
C_s, y los 18 vectores de cuña sin contraer siguen
identicamente cero, calculados exactamente. Tampoco
aquí basta que la F6 directa sea cero.

Para las fuentes W8 SCF³adj³ se hace un control
**simbólico** con x,y,z,d libres reales (d es el
elemento KK). Se suman las tres ternas de cada
fibra torcida con el intercambio permitido de
las dos F de clase repetida, y la terna U.
Las 80 palabras para cada una de nueve fibras
se anulan como polinomios, no sólo en (1,2,3).
En el caso asimétrico no se exige que las dos
evaluaciones por intercambio se cancelen una a
una: es la suma física de sabores la que vale cero.

Los términos de traza bajan a W6 y los de epsilon
C⁴F³ tienen sólo cuatro índices ocultos al fondo.
El W8 efectivo pesado no aporta fuente porque la
cuña W6 simétrica no contraída es cero y Q5=0
(no hay fuentes S a W5). Como en #690/F7-F8,
si se satisface la única condición W7 y se toma
δ1=0, se conserva F hasta W8 con corrección ε³.
La D canónica se restaura por gauge compleja.
No se promete una continuación a W9 ni a todo orden
al romper S3.

## 4. Masas: cuidado con la suma de sabores

El Hessiano de los 5/anti5 a W5 sigue en rango5
de10 tras Goldstone en (1,2,3), tanto color como
débil. A este orden no se ha levantado ningún par
adicional por romper S3. En W9 se repite el
polinomio individual no nulo de #690 (dos
inserciones A sobre C) con todas las aristas del
fondo, las 12 colocaciones de C variadas y las
**seis ternas en orden de clases**. El resultado
es cero para cada uno de los 3 componentes
SM de 10 y cada una de las 4 coordenadas ocultas,
tanto en (1,1,1) como en (1,2,3). Es un control
de esa contracción sumada, no un veto de todos
los polinomios W9. La ruptura de S3 elimina el
argumento de representación que prohibía la masa
a todo orden, pero no la genera automáticamente.

## Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_asymmetric.py`.
Certificado de núcleo adjunto, D/F3 y observable
de ruptura, Hessiano W5 desigual, fila de obstrucción
W7 sobre Q(ω), pesado, F8 simbólica y controles de
masas. Los coeficientes W7 y el lift físico siguen
sin identificar. Siguiente paso: calcular/descartar
la combinación alternante de 24 coeficientes, o
buscar δ1 en el núcleo W5 que contribuya de modo
no lineal a F7 y mantenga F8.
