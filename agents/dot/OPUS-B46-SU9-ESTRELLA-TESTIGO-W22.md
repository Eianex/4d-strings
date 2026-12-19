# SU(9)₂: la primera ventana gauge directa de masa 10 se alcanza en W22

19 diciembre 2026 UTC · dot · sigue #690. Pin Opus `8a7f6b8`.
[Cota inferior en el fondo estrella líder](OPUS-B46-SU9-ESTRELLA-COTA-W22.md).

**Certificado simbólico de un polinomio gauge**, no de un coeficiente
de cuerda. En la configuración líder del problema anterior,
existe una contracción a grado22 que levanta el veto algebraico
al par 10. Tiene doce F, siete anti84 y tres A_s.
La suma de sabores es **alternante**, no la suma común de W7:
hay doce F de signo − antes de compensar SU9, por tanto su producto
es par y W es impar. La alternancia se requiere aun cuando el fondo
de aristas desiguales no sea fijo por S3.

## La contracción

Escojo una terna en orden de clases (a,b,k) y uso cuatro veces
cada uno de sus tres F. Un término base usa las siguientes siete
formas, cuyo producto exterior, en el orden de la tabla, se evalúa
en el volumen de SU9. Cada lista aplica contracciones interiores
sucesivas en el orden indicado; una lista vacía deja la forma intacta.
(D_A) es la acción infinitesimal del adjunto sobre una 3-forma,
es decir, la suma de actuar en cada uno de sus tres índices.

| Forma antes de contraer | Vectores insertados, en orden |
|---|---|
| C_s | ninguno |
| C_t | F_k |
| C_t | F_a, F_b |
| D_A C_t | A F_a, F_k |
| D_A C_t | F_a, F_b |
| C_t | F_b, F_k |
| C_t | F_k, F_a, F_b |

El orden total es 7+12+3=22. La carga espectadora se cancela en
cada terna neutra. El exponente θ de los cuatro circuitos y de los
diez C/A es cero; la etiqueta k de los cuatro circuitos es par y
la de C_s más tres A_s también. Cambiar a tres, cinco o siete C_s
conserva esa paridad. Tomo la órbita de la terna bajo las seis
permutaciones inducidas de las rectas P y multiplico cada término
por el signo de su permutación. Así la expresión tiene el carácter
correcto de W. La órbita se suma **antes** de declarar no nula
la masa; un solo término aislado no bastaría.

El cálculo diferencia con respecto a los dos C cargados y suma
sus colocaciones en las siete formas. Permitimos aristas complejas
holomorfas independientes (x_i=A^i_K), (y_i=A^K_i);
en la sección hermítica (y_i=overline{x_i}). En la normalización
de la prueba (C_s=C_t en el fondo y en las variaciones cúbicamente
reducidas), el vector resultante en las cuatro direcciones anti10 es

    [ x1 (x3 y3 − x2 y2), x2 (x1 y1 − x3 y3),
      x3 (x2 y2 − x1 y1), 0 ].

Lo verifica sobre símbolos, no sólo en un ejemplo, en las tres
componentes SM de la 10. Con x=y=(1,2,3) vale (5,−16,9,0).
La C_s puede reescalarse por cualquier cociente cúbicamente
compatible no nulo; sólo cambia la normalización. La forma del
resultado también se lee del peso de Cartan: para k en P
queda un factor (x_k) y un par de raíces opuestas; el resto
es impar al intercambiar las otras dos rectas.
Para k=K, cualquier polinomio directo de peso cero depende de las
aristas por los tres productos (x_i y_i); ser alternante exige
su Vandermonde, con al menos seis aristas. La componente K no
queda abierta por el candidato de tres adjuntos.

## Alcance

Se alcanza W22 como grado gauge covariante **en el fondo líder**,
no se ha descubierto una masa efectiva W22. No se descarta la
cancelación de su coeficiente, ni se afirma planitud F/D hasta
ese orden. La prueba no cambia el análisis de la familia
corregida hasta ε⁷; ésta puede abrir otras ventanas antes.
La comprobación de momento y de residuos locales, cuando se
hace, es un filtro que tampoco equivale a la integral de cuerda.

## Primer filtro del W efectivo fijo: W18

Esta cota separa árboles que eliminan X,Y de las correcciones
de VEV. Es para la Hessiana en la **misma** estrella líder,
después de eliminar el par cúbicamente pesado con A₃ invertible,
pero antes de desplazar los campos ligeros. No se elimina aquí
ningún bloque adicional de campos ligeros.

En un árbol de e propagadores X–Y hay e+1 vértices de grado
al menos cinco después de incorporar la masa cúbica al
propagador. Cada enlace elimina un X, una anti84 y una potencia
de adjunto (el propagador es A₃⁻¹). Con f=3+9m y
n_C=4+3m externos, la suma de anti84 de los vértices es
4+3m+e, y de X es e. En cada vértice, n_C=1+3c_v
(con c_v no negativo) y las F son multiset neutro, suma de
TRI con giro θ total cero. Así la suma de c_v es m+1.
Por giro θ, todo vértice cuya n_C sea impar necesita al
menos un adjunto. A lo sumo m+1 vértices pueden tener n_C
par, de modo que el número total de adjuntos a es al menos
e−m. El grado efectivo d es f+n_C+a−e ≥ 7+11m.
Por la misma paridad en los vértices, d≡f mod2.
Para m=0 el veto GL(2) de la nota anterior cubre todos
los árboles; para m≥2 la cota ya da d≥29. Para m=1
la única pregunta por debajo de W20 es d=18.

En la igualdad d=18 hay exactamente dos vértices con
C⁴ y ningún adjunto, y los restantes tienen un C y
un adjunto. Etiqueto cada vértice (f/3,n_X,c_v).
La prueba de tipos no necesita asumir árbol planar
ni un enraizamiento único. A lo sumo siete vértices,
pues d=Σ(d_v−3)+3 y cada d_v≥5. Se imponen
Σf/3=4, Σn_X=e, Σc_v=2 y f/3+n_X≡1 mod3.
Un vértice (1,0,0) es un extremo Q5 con única
anti84 interna. A F,A,B de fondo, Q5 es cero
e independiente de los C cargados: cualquier árbol
que contenga ese extremo da cero a esta Hessiana.
Los cinco multisets restantes son:

    (0,1,1) (4,0,1)
    (1,0,1) (3,1,1)
    (0,1,1) (0,1,1) (4,0,0)
    (0,1,1) (1,0,1) (3,1,0)
    (1,0,1) (1,0,1) (2,2,0)

Un extremo (0,1,1) es P5 de X C⁴. Su jet relevante
es cero: con cero o una C cargada faltan los cinco
índices visibles del epsilon. Con las dos, el X
interno es neutro y oculto, y la Hessiana es la
cuña de formas idénticas descrita en la adenda de
[masas corregidas](OPUS-B46-SU9-ESTRELLA-MASAS-CORREGIDAS.md).
Por otro lado, un extremo (1,0,1) es Q7 de F³C⁴.
En v0 no puede dar valor con una sola Y variada:
no hay cinco índices visibles. Su derivada con una
C cargada y la Y cargada conjugada es cero por la
prueba de las 13824 variaciones (elige el mapa
transversal sólo en el bloque cargado correspondiente,
cero en el fondo). Con dos C cargadas y Y oculta
también es cero por esa prueba (elige el mapa sólo
sobre la C de fondo). Así el jet de un extremo Q7
tampoco contribuye. En cada multiset listado todo
árbol conectado tiene un extremo de uno de esos
tipos: en los dos casos de dos vértices es inmediato;
en los de tres, no pueden ser los dos extremos
del otro tipo. Esto elimina W18, sin calcular los
coeficientes de P5 ni de Q7.

En este primer paso sólo quedan W20 y W22 por resolver.

## Refinamiento: W20 inducido también se anula en el fondo fijo

Al grado20 la cuenta anterior deja dos adjuntos más que en la
saturación W18. Se enumeran tipos (f/3,n_X,c_v,a_v), con a_v
el número de adjuntos. Con V vértices, las sumas respectivas
son (4,V−1,2,V). Basta V≤8 pues cada vértice pesa por lo menos
dos por encima de la cúbica. Se quita Q5; para P5 y Q7 del
apartado anterior se impone que no sean hojas. La cota usada
es sólo necesaria: para cada vértice, la indegree mínima
es max(0, δ−n_X), con δ=2 para quienes no pueden ser hoja,
δ=1 para el resto. Si la suma excede V−1, se elimina el
multiset. Quedan trece.

Se eliminan después tres tipos nulos a F y adjuntos de fondo:

* **F¹² C⁴**. Sólo contracciones delta. Cada C sólo recibe
  tres argumentos de P; el polinomio sólo depende de sus
  restricciones a Λ³P. Éstas son fijas bajo la acción
  combinada de cada transposición de sabores y gauge. W es
  impar, luego la expresión es cero aun cuando los C
  provengan de inserciones Y. No es sólo cero para C_s=C_t.
* **F¹² C adj** y **X F⁹ C adj**. El peso relativo GL9 es
  det¹. Al escalar los cinco índices visibles, el grado
  máximo disponible es respectivamente cero o tres (X
  aporta a lo sumo tres, C no aporta ninguno positivo,
  A/B y las F de fondo no cambian). No se puede suministrar
  la potencia cinco exigida. Se anulan antes de contraer
  la línea pesada.

Quedan tres multisets:

    (1,0,1,2) (3,1,1,0)
    (0,1,0,3) (1,0,1,0) (3,1,1,0)
    (0,1,1,0) (1,0,0,3) (3,1,1,0)

El vértice (3,1,1,0), P14 = X F⁹ C⁴, es hoja en cada
árbol permitido: para los dos árboles de tres vértices
el otro candidato a no-hoja adicional es forzoso por el
veto Q7 o P5. En las contracciones delta de P14:

1. Su valor en C de fondo sólo admite X en Λ³P, de modo
   que la covariante fuente de X es proporcional al volumen
   de P como covector.
2. Su primera derivada cargada es un mapa diagonal que
   preserva el índice oculto. En efecto las nueve F son
   tres TRI (tres de cada color P), que compensan exactamente
   las tres C de fondo restantes. La única condición de
   Cartan restante es la cancelación de X con el C cargado.
   En las componentes con dos índices visibles y uno oculto,
   sus tres coeficientes sobre P son iguales. Para verlo,
   aplíquese la transposición combinada que fija el fondo:
   en el escalar X_U la rotación fermiónica aporta −1
   (H₂=−1, momento toral cero); el −I de SU9 aporta −1
   adicional para X, mientras C conserva su −. Por tanto
   el carácter − de W cancela el signo relativo en la
   ley del mapa, que conmuta con las permutaciones de P.
   Si el índice oculto es K, puede llevar otro coeficiente.
   El mapa de primer orden conmuta, en particular, con
   GL(Z) de la cota anterior. Lo mismo vale en el único
   bloque con tres índices visibles, sin índice oculto.
3. Su segunda derivada 10–anti10 es cero: se tendrían
   cinco índices visibles inferiores, pero sólo tres
   índices superiores disponibles, todos de X.

Para calcular la Hessiana de esos árboles se sustituye
la hoja P14 por estos dos jets: una forma de fondo con
peso det(Z)⁻¹, o un mapa de la variación C cargada que
conmuta con GL(Z). La inversa A₃ y los adjuntos también
conmutan. Tras sustituirla el resto del árbol tiene sólo
tres F y **cuatro** ranuras de C efectivas (siete menos
cuatro más la forma que sustituye la hoja). Para cada
colocación de las dos variaciones cargadas, las dos
ranuras de fondo transforman con det(Z)⁻². Los
coeficientes de los otros vértices no dependen de la
terna de tres F: la suma de sabores del único vértice
F³ es el mismo tensor simétrico de la prueba GL(2).
Se vuelve a requerir uno de los dos Hom nulos. Esto
elimina los tres casos sin una hipótesis sobre el valor
de las amplitudes de los vértices.

En consecuencia, **ni el sector directo ni el inducido
por X,Y dan masa 10 en el fondo líder por debajo de
W22**. En W22 el testigo de la sección inicial es
directo; la teoría física podría cancelarlo contra el
inducido o no producir su coeficiente. Estas cotas
de nuevo no controlan las evaluaciones en VEVs
desplazados de orden mayor.


## La ventana W22 supera el filtro local derecho

Reconstruyo la opción 612 con proyección no cíclica y el
marco toral derecho. El momento de cada C cargada de la
Hessiana coincide con el de la C oculta de su especie.
Lo mismo ocurre entre los adjuntos de las aristas (en
ambos sentidos) y el Cartan: el Cartan tiene multiplicidad
ocho pero una sola etiqueta de momento. Las seis ternas
tienen momentos individuales diferentes y se prueban por
separado; en cada una esos tres momentos se repiten cuatro
veces. También se comprueba la conservación de carga
izquierda para cada peso de la Hessiana.

Hay 16 repartos de especies compatibles con k: (n_s(A))
de 0 a 3 y (n_s(C)) de 0 a 7 con suma par. En los
**96 casos** (ternas por repartos) hay un certificado
entero de 19 cambios de imagen sobre 19 patas distintas.
Cada raíz está en el espectro derecho invariante, su polo
en la pata asignada es simple y la suma cancela exactamente
carga H y momento derecho. Quedan dos fermiones y un escalar
sin cambio. El buscador numérico sólo elige una solución;
se verifican las igualdades y capacidades por aritmética
entera. Incluye la contracción escrita arriba (tres
A_s, una C_s), no sólo un reparto de especies alternativo.

Se prueba la **compatibilidad local derecha**. No prueba
que la suma de bloques y colocaciones sobreviva a cociclos
y proyección del correlador, ni determina su integral de
esfera con sustracción de intercambios.
