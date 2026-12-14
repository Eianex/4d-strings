# Orden 6: el candidato espejo del Gepner tiene el cociente lineal como fase geométrica

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** dual de fases explícito, comprobación exacta de las
cargas protegidas separadas por permutación y construcción del
cociente geométrico del dual. Falta un mapa de los operadores
marcados o una equivalencia completa de CFT con sus levantamientos.

La [tabla de Gepner](MIXED-SIX-GEPNER-HODGE.md) dio \((1,49)\);
el [modelo toroidal lineal](MIXED-SIX-MIRROR-AFFINE.md)
tiene \((49,1)\). La inversión no es la prueba. Mostramos de
dónde sale un candidato concreto para relacionarlos, sin
confundirlo con la compactificación afín desplazada del
Yukawa con tres osciladores.

## 1. De permutaciones de tres a fases diagonales

En los seis primeros campos del Gepner, el subgrupo de orden
nueve rota independientemente dos tríos; \(A\) intercambia los
tríos y permuta dos campos del tercer trío. Aplicamos la misma
transformación discreta de Fourier en los dos primeros tríos.
Por ejemplo, los nuevos campos son
\[
 u=X_1+X_2+X_3,\quad v=X_1+\omega^2 X_2+\omega X_3,\quad
 w=X_1+\omega X_2+\omega^2 X_3.
\]
La suma de los tres cubos se vuelve
\((u^3+v^3+w^3+6uvw)/9\) y el giro actúa con exponentes
\((0,1,2)\) o su inversa. La parte de fases es
\[
 H=\langle J,D_1,D_2\rangle\subset(\mathbb Z/3)^9,\quad
 J=(1,\ldots,1),\quad D_1=(0,1,2,0,0,0,0,0,0),\quad
 D_2=(0,0,0,0,1,2,0,0,0).
\]
\(A\) conserva \(J\), intercambia \(D_1,D_2\) y conserva la
forma de las dos ternas de Hesse. Podemos variar juntos los
dos coeficientes del monomio mixto, de 6 a 0, sin romper
\(H\rtimes\langle A\rangle\). A lo largo de ese intervalo los
cúbicos son lisos: la condición de degeneración de
\(u^3+v^3+w^3+\lambda uvw\) es \(\lambda^3=-27\).
El punto de Fermat al final de este camino no debe
identificarse sin más con el punto de partida con sus marcas.

En ese punto, el candidato dual de fases de Berglund–Hübsch–
Henningson–Takahashi
([Ebeling–Gusein-Zade](https://arxiv.org/abs/1807.04097))
tiene \(H^\perp\rtimes\langle A\rangle\):
\[
 H^\perp=\{x:\ \textstyle\sum_i x_i=0,\ 
                       x_2+2x_3=0,\ x_5+2x_6=0\}.
\]
El emparejamiento es el producto escalar módulo tres
porque el polinomio de Fermat tiene matriz de exponentes
\(3{\bf1}\). La condición de paridad del subgrupo de
permutaciones se cumple: \(A\) tiene cuatro transposiciones
y espacio fijo de dimensión 5, de la misma paridad que 9.
No usamos esa condición por sí sola para afirmar una
dualidad completa.

## 2. La comprobación protegida distingue los dos niveles de permutación

Calculamos directamente ambos anillos B en el punto de
Fermat, separando las clases con permutación identidad de
las clases con permutación \(A\). En el primer nivel, un
monomio libre de cuadrados de exponente \(m_i\) en
coordenadas fijas tiene vector carácter \(m_i+1\) sobre
esas coordenadas, cero en las otras; el \(+1\) procede de
la línea normal inversa del sector. Se exige que ese
vector pertenezca al grupo aniquilador. Después se toma
la órbita de \(A\); cuando fija el sector y el monomio
se incluye su determinante sobre las líneas fijas.

Para el segundo nivel, un representante es \(vA\) con
\(v\in H^+\) (o \((H^\perp)^+\)), donde \(+\) indica invariancia
por \(A\). En efecto, por conjugación de fases se elimina
la componente negativa con \(1-A\), que es invertible
sobre esa componente en característica tres. El
centralizador de fases es el grupo \(+\). En un par
intercambiado \(vA\) tiene fase \(\omega^{v_i}\) por una
matriz de intercambio; un modo fijo sólo existe para
\(v_i=0\) y es simétrico. Esto deja una cuenta sin elegir
signos arbitrarios del generador torcido.

| Nivel | Gepner \(H\rtimes A\), cargas B | Candidato \(H^\perp\rtimes A\), cargas B |
|---|---|---|
| Identidad | Cuatro esquinas; 44 en cada \((1,1),(2,2)\) | Cuatro esquinas; 44 en cada \((2,1),(1,2)\) |
| \(A\) | 5 en cada \((1,1),(2,2)\); 1 en cada \((2,1),(1,2)\) | 5 en cada \((2,1),(1,2)\); 1 en cada \((1,1),(2,2)\) |

Las cuatro esquinas son \((0,0),(0,3),(3,0),(3,3)\), de
multiplicidad uno. Así se cumple la reflexión
\((q_L,q_R)\mapsto(3-q_L,q_R)\) **en cada nivel**, no sólo
en el par total de Hodge. Los conteos de la primera
columna también reproducen los del punto anterior a la
deformación, agrupando permutaciones puras según su signo
en \(S_3\).

Hay otro control para una futura comparación de teorías
completas. En un toro con holonomías de permutación
\((A^a,A^b)\ne(1,1)\), una pareja de fases plana cumple
\((1-A^b)u=(1-A^a)v\). Una conjugación común elimina las
componentes negativas; por cada par positivo hay
\(|H^-|\) levantamientos. En la suma normalizada
\(1/|H|\) queda \(1/|H^+|\), y lo mismo para el dual.
El emparejamiento de fases restringido al espacio
positivo es no degenerado y los grupos positivos son
aniquiladores mutuos ahí. Esto comprueba la parte
finita de la transformación de fases en presencia de
\(A\), no determina por sí solo las fases espinoriales ni
la acción sobre los vértices externos.

## 3. El dual de fases tiene el grupo toroidal lineal, no sólo sus números

Las fases escalares \(J_1,J_2,J_3\) de cada trío están
en \(H^\perp\). Pueden incorporarse en un GLSM con
tres grupos \(U(1)\), tres coordenadas de carga \(+1\)
y un multiplicador de carga \(-3\) por grupo, con
superpotencial \(P_\alpha \sum_i X_{\alpha i}^3\)
en cada trío. \(H^\perp\) actúa por fases cúbicas en los
\(X\) y deja fijos los \(P\); \(A\) intercambia los dos
primeros multiplicadores y fija el tercero. Se toman
los parámetros de Fayet–Iliopoulos de los dos primeros
grupos iguales. La fase de parámetros negativos
recupera las tres escalas discretas \(J_i\) de la
descripción de Landau–Ginzburg; en la positiva el objeto
es \(E^3\) para la cúbica de Fermat \(E\), dividido por
\((H^\perp/\langle J_i\rangle)\rtimes\langle A\rangle\).
El argumento usa las fases usuales del
[GLSM](https://arxiv.org/abs/hep-th/9301042), sin fijar
aquí el punto de Narain de la teoría sigma.

El grupo proyectivo de fases tiene orden 27. Sus
multiplicadores sobre las formas holomorfas de las tres
curvas son
\[
       (\omega^i,\omega^j,\omega^{-i-j})\quad
                   (i,j\in\mathbb Z/3).
\]
Se obtienen sumando los exponentes en cada trío, por
la fórmula residual de la forma holomorfa. El núcleo de
esta aplicación tiene orden tres y actúa sólo en el
tercer \(E\), generado por
\(\mathrm{diag}(1,\omega,\omega^2)\) en coordenadas
proyectivas. Sus únicos puntos fijos proyectivos son
los ejes, que no están en la cúbica: es una traslación.
Conmuta con la rotación \(\mathrm{diag}(1,1,\omega)\)
del tercer \(E\), así que es el subgrupo
\(\ker(1-\omega)\) de traslaciones. El cociente se
identifica con \(E\) mediante la isogenia \(1-\omega\).

Una sección de los multiplicadores antes de esa
isogenia actúa con una fase en la primera coordenada
de los factores uno y dos y en la tercera coordenada
del tercero. La sección conmuta con el intercambio
de los dos primeros factores, salvo por el intercambio
de los parámetros \(i,j\). En el tercero la rotación
y el intercambio de las dos primeras coordenadas fijan
\([1:-1:0]\), lo que permite elegir un origen común.
Después de la isogenia, el grupo residual actúa por
\((\omega^i,\omega^j,\omega^{-i-j})\) y por el intercambio
de los dos primeros toros con inversión del tercero.
Es **exactamente** la acción lineal \(S_3\times C_3\)
que se obtuvo en el canal toroidal, no una coincidencia
de Hodge. No se ha escrito la identificación espejo del
cúbico concreto ni probado que sus rótulos puros de
órdenes 6, 3 y 2 se correspondan uno a uno.

**Reproducción:** [grupos, fases planas y cargas por nivel](../../tests/test_mixed_six_gepner_mirror.py).
