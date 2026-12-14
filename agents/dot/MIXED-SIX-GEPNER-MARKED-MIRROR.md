# Orden 6: el cúbico marcado sobrevive a Fermat y sus sectores espejo conmutan

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** producto B exacto a lo largo del camino de Hesse,
correspondencia exacta de estados protegidos con sus rótulos
de grupo y control geométrico del término constante. No se
afirma igualdad de amplitudes físicas a través del espejo.

El [dual de fases de Gepner](MIXED-SIX-GEPNER-MIRROR.md)
recuperó el cociente lineal. Seguimos ahora las tres
inserciones del [cúbico protegido](MIXED-SIX-GEPNER-NINE.md)
en vez de comparar solamente los espectros. El dato que
cambia es la pata de orden tres: en el candidato espejo
se vuelve **central**. No es el giro no central de nuestro
cúbico toroidal con tres osciladores.

## 1. El producto no se pierde al deformar el potencial

Después de la transformación de Fourier, usamos la
notación \(U_1,V_1,W_1,U_2,V_2,W_2,X_7,X_8,X_9\).
La pata \(B\) actúa como \(D_1^2\) en el primer trío,
\(A\) intercambia los dos tríos y \(X_7,X_8\), y
\(r=(BA)^{-1}\). Las tres inserciones son
\[
  \xi_r,\qquad
  U_2(X_7+X_8)\,\xi_B,\qquad
  X_9\,\xi_A .
\]
No hay que inferir su persistencia sólo a partir del
recuento de estados. Para toda la deformación
\(\lambda:6\to0\) de las dos cúbicas de Hesse, el espacio
fijo común de \(B,A\) coincide con el de \(BA\):
\((u,0,0,u,0,0,y,y,s)\), y allí el potencial siempre es
\[
              W_\lambda|_{\mathrm{Fix}(BA)}
                   =2u^3+2y^3+s^3 .
\]
Las codimensiones de \(B,A,BA\) son 2,4,6. En el cup
producto sobre el complejo de Koszul, el término de
grado exterior máximo es el producto de las líneas
normales; los términos con contracciones tienen menor
grado exterior (véanse la fórmula de
[Shklyarov](https://arxiv.org/abs/1708.06030) y su
versión para permutaciones de Fermat en
[Basalaev–Ionov, ec. 22](https://arxiv.org/abs/2011.05937)).
Aquí sólo contribuye el término máximo: las dos
normales son complementarias en la normal de \(BA\).
La cuña es no nula y no depende del parámetro de Hesse.

Las inserciones de \(B,A\) restringen a \(2uy\) y \(s\).
Su producto es \(2uys\), la clase superior del anillo
\(\mathbb C[u,y,s]/(u^2,y^2,s^2)\); su residuo empareja
con 1 en el sector inverso. Las seis ternas ordenadas
siguen siendo una sola órbita, por lo que la proyección
no produce signos relativos. Además, las dos patas
proyectadas siguen cubriendo \(uy,us,ys\) y \(u,y,s\):
basta usar \(U_2(X_7+X_8),U_2X_9,(X_7+X_8)X_9\)
y \(U_1,X_7+X_8,X_9\). No se anulan ni cambian de carga
bajo los centralizadores. El rango protegido es tres
también en el extremo de Fermat, no sólo en el punto
Gepner original.

## 2. Intercambio explícito de caracteres en los dos niveles

En el extremo de Fermat, consideramos un ciclo
\(c\) de longitud \(\ell=1\) o \(2\) de la parte de
permutación. Definimos \(b_c\in\mathbb Z/3\) como la
suma de las fases del sector a lo largo de ese ciclo.
Cuando \(b_c=0\) hay una variable fija y escribimos
\(\mu_c=1+m_c\), \(m_c=0,1\) el exponente del monomio.
Cuando \(b_c\ne0\) ponemos \(\mu_c=0\). Así uno y sólo
uno de \(b_c,\mu_c\) es no nulo.

La correspondencia de estados cambia
\[
                    (b_c,\mu_c)\longmapsto(\mu_c,b_c).
\]
Para ciclos de longitud 1 es el intercambio de grado
y fase del mapa abeliano de
[Krawitz](https://arxiv.org/abs/0906.0796). Para el nivel
\(A\), la justificación aquí es directa. Tras
conjugar dentro del grupo de fases se toma un sector
constante en cada ciclo, de fase \(b_c/\ell\) módulo
tres. El carácter de proyección es
\(\sum_c\mu_c h_c\) para \(h\) en el centralizador
positivo. El \(+1\) en \(\mu_c\) cuenta la línea
normal inversa, y \(A\) actúa como \(+1\) sobre cada
línea fija simétrica. La ortogonalidad entre grupos
positivos manda el sector nuevo de fase \(\mu_c/\ell\)
al grupo dual, y convierte \(b_c\) en su carácter
proyectado. El intercambio es involutivo. En el nivel
diagonal se compatibiliza con \(A\): si \(A\) estabiliza
a la vez la fase y el monomio, permuta las coordenadas
fijas y su complemento por separado; sus determinantes
coinciden porque su determinante ambiente es \(+1\).

En un ciclo fijo, el par de cargas es
\[
 (\tfrac{\ell-1}{6}+\tfrac{\mu_c-1}3,\ 
  \tfrac{\ell-1}{6}+\tfrac{\mu_c-1}3).
\]
En uno no fijo es
\[
 (\tfrac{\ell-1}{6}+\tfrac{b_c-1}3,\ 
  \tfrac{\ell-1}{6}+\tfrac{2-b_c}3).
\]
Así el intercambio preserva \(q_L\) y refleja
\(q_R\mapsto 3-q_R\) al sumar nueve coordenadas.
Es la convención espejo que refleja la derecha;
la [comparación de dimensiones](MIXED-SIX-GEPNER-MIRROR.md)
también era simétrica con reflexión a izquierda.
La prueba finita comprueba todos los 12 estados del
nivel \(A\) y las inserciones marcadas. Es una
correspondencia de espacios graduados: no se usa un
teorema general de isomorfismo de anillos para este
grupo no abeliano.

## 3. Los tres rótulos antes y después de pasar a los toros

En exponentes de \(\omega\), separados por tríos, las
imágenes del intercambio son las siguientes. En \(B\)
hay dos sumandos, según se elija \(X_7\) o \(X_8\);
los dos tienen los mismos multiplicadores en \(E^3\).

| Pata | Exponentes en el dual de Fermat | Permutación | Imagen residual lineal |
|---|---|---|---|
| \(r\) | \((2,0,0;\,2,0,0;\,2,2,1)\) | \(A\) | \(z^{-1}A\) |
| \(B\) | \((1,0,0;\,2,1,1;\,2,1,1)\) o \((1,0,0;\,2,1,1;\,1,2,1)\) | identidad | \(z\) |
| \(A\) | \((2,2,2;\,2,2,2;\,2,2,2)\) | \(A\) | \(A\) |

Las dos fases de \(B\) se diferencian por una
traslación en el núcleo de la isogenia del tercer
toro. En el grupo de Fermat, el producto marcado de
estos representantes tiene parte positiva \(J\).
Conjugar la primera pata por una fase negativa
elimina la diferencia y da exactamente producto \(J\),
la graduación apropiada para contrastar con una esfera
A de tres marcas (véase la selección de grados de
curvas \(W\)-spin en [Guéré](https://arxiv.org/abs/1307.5070)).
No equivale a calcular un invariante A no abeliano.

Tras proyectivizar y dividir por la traslación, se
obtiene la terna **conmutativa** \((z^{-1}A,z,A)\).
Es distinta de la terna no conmutativa con \(B=tz\).
Como comprobación geométrica independiente, en el
origen común la terna conmutativa tiene fases
\((2/3,1/3,0)\), \((1/6,1/3,1/2)\),
\((1/6,1/3,1/2)\) en las tres líneas tangentes.
Cada fila suma 1: la cubierta cíclica local no aporta
obstrucción en grado uno y el lugar fijo común es
un punto. El producto topológico de grado cero de
las clases del origen es no nulo, con peso inverso
del centralizador. Esto prueba la existencia de un
cúbico geométrico en ese canal; no identifica todavía
las combinaciones de componentes fijas a las que
van los tres vértices marcados ni sus normalizaciones.

**Alcance.** El modelo de Gepner no se cuenta como
evidencia independiente de 4D intrínseca. Ya seguimos
el producto hasta Fermat y tres rótulos hasta el
cociente lineal, pero quedan el mapa de correladores
marcados, los levantamientos de espín y gauge y los
estados físicos. En particular \(r\) sigue siendo una
pata de suelo quiral, no un oscilador \(1/6\) ocupado.

**Reproducción:** [intercambio, fases y restricciones exactas](../../tests/test_mixed_six_gepner_marked_mirror.py).
