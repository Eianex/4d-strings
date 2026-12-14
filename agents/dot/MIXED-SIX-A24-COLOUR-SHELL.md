# Orden 6: una capa de A24 con pesos de tres factores SU(3)

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** capa de masa exacta, control de pegado,
levantamiento de orden seis y separación de cosets.
La [proyección posterior](MIXED-SIX-A24-PROJECTED-INDEX.md)
calcula el índice; aquí se conservan las capas brutas. Tampoco es un cálculo del
Yukawa \(6,3,2\).

Como control independiente de la
[pregunta de Astra sobre color](https://github.com/Eianex/4d-strings/issues/111)
y sus [casos A8 sin pesos de color](https://github.com/Eianex/4d-strings/issues/111#issuecomment-7635140063),
probé un desplazamiento en la red de Niemeier con
raíces \(A_{24}\). La capa asociada al generador
tiene 64 vectores; 48 pesan bajo al menos uno de los
factores \(SU(3)\). La clasificación exacta de pesos
los coloca en **tres** factores, no en dos. Cada
factor que aparece es de nivel uno y aún no hemos
identificado ninguno con el color observado.

## 1. Construcción y controles del levantamiento

Realizamos \(N=N(A_{24})\) en el subespacio de suma
cero de 25 coordenadas: las entradas están en
\(\mathbb Z+j/5\) con \(j\) común. El índice cinco
completa la red de raíces (determinante 25) hasta una
red unimodular; un generador del pegado tiene veinte
entradas \(1/5\), cinco \(-4/5\) y norma 4.
Sean \(P,Q,R\) tres pares de coordenadas, con \(P,Q\)
dos ciclos dobles y \(R\) dos sitios fijos de una
permutación de tipo \(1^3 2^2 3^2 6^2\).
El plano \(F\) consta de las diferencias entre los
indicadores de esos pares. Como hay coordenadas
nulas fuera de los pares, \(N\cap F\) sólo usa el
coset entero y es \(A_2(2)\), con matriz de Gram
\(\begin{pmatrix}4&-2\\-2&4\end{pmatrix}\).
Entonces \(L=N\cap F^\perp\) es primitiva, de rango 22.

El discriminante de \(A_2(2)\) tiene valor de norma
\(4/3\) en el generador de orden tres y 1 en cada
uno de los tres elementos de orden dos. Es opuesto
al de \(A_2\oplus D_4\). La red \(L\) se puede por
tanto pegar con \((A_2\oplus D_4)(-1)\) para obtener
una red par unimodular de firma \((22,6)\), siguiendo
el [pegado de referencia](https://github.com/Eianex/4d-strings/blob/d6e6e96399910ba7020892bb75535b81a84d391a/notes/leech-spacetime-plane.md).

En el lado izquierdo usamos el desplazamiento
\(V=b/6\) con \((0,3)\) en cada uno de \(P,Q,R\), y
\[
 b_{\rm resto}=(0,1,2,-3,-2,-1;\ 0,1,2,-3,-2,-1;\
                 0,2,-2;\ 1,-3,-1;\ 0).
\]
Así \(b\in L\), \(b^2=84\). En ese marco las corrientes
izquierdas no se permutan. Se obtiene la misma
lista de autovalores al diagonalizar dos ciclos
puros de seis, uno de tres con retorno positivo,
uno de tres con retorno negativo, dos intercambios,
y las fases opuestas en el par \(R\). No usamos
que sea el levantamiento estándar de la permutación
desnuda. A la derecha tomamos el Coxeter de \(A_2\)
y \(\theta(x_1,x_2,x_3,x_4)=(-x_3,x_1,x_2,-x_4)\)
en \(D_4\), con los correspondientes giros de
fermiones \(v=(1,2,-3)/6\). Las dos acciones
derechas son Weyl, luego trivializan la acción
sobre el discriminante y preservan el pegado.

**Orden del levantamiento.** La rotación de fermiones
tiene potencia sexta \(+1\) sobre espinores:
\(\sum_i 6v_i=0\). Para el levantamiento bosónico
estándar, si un vector de red \(p\) tiene órbita de
longitud \(d\), el signo de su potencia \(d\) es
\((-1)^{\sum_{j=1}^{d-1}p\cdot g^jp}\). Se obtiene
rotando los factores del producto cocíclico de
la órbita: su suma está fija y la regla de
conmutación de la red par es
\((-1)^{p\cdot q}\). Es el control usual de
[duplicación de orden del levantamiento](https://arxiv.org/abs/1707.08888).
Aquí los posibles periodos son \(1,2,3,6\).
Para 3 van por parejas los productos escalares.
Para 6 sólo queda \(p\cdot g^3p=p^2+2\|p_{D_4}\|^2\):
\(g^3=-1\) sobre \(D_4\) y la norma es entera
en \(D_4^*\). Para 2, el vector derecho está en
el fijo de \(g^2\) en \(D_4\), donde \(g=-1\);
su norma es \(3a^2+b^2\) con \(a,b\) ambos
enteros o ambos semienteros, otra vez entera.
Por tanto no queda signo adicional en el fijo
de las potencias segunda y tercera. La fase
izquierda conmuta y tiene orden seis porque
\(6V\in L\).

## 2. Capa exacta y tres factores con pesos

Para \(g,g^2,g^3\) la red móvil derecha es,
respectivamente, \(A_2\oplus D_4\), \(A_2^2\)
y \(D_4\) con signo negativo. Para \(g^2\), la
parte móvil de \(D_4\) se ve como
\(x_4=0,\ x_1-x_2+x_3=0\).
Los discriminantes de los fijos son opuestos;
para una potencia \(k\) de orden \(n\),
\(n p^2/2\) es entero sobre el dual del fijo.
El desplazamiento no altera esa congruencia:
\(nkV\in L\) y los valores de \(nk^2V^2/2\)
son \(7,14,21\). Los productos de los
autovalores móviles dan determinantes
\(12,9,16\), frente a discriminantes
\(12,9,4\); por la fórmula de
[Narain–Sarmadi–Vafa](https://doi.org/10.1016/0550-3213(87)90228-8)
las degeneraciones derechas de giro son
\(1,1,2\), antes de las multiplicidades de
espín en planos fijos y de la proyección.
La cota derecha Ramond se satura en el
fundamental: por plano, la suma bosón y
fermión es \(\eta(1-\eta)/2+(\eta-1/2)^2/2=1/8\);
se añade \(1/8\) exterior. Así un fermión
sin masa no admite momento derecho distinto de
cero. Estos son controles de consistencia;
aún no se ha evaluado la traza con inserciones
para todos los sectores.

En el sector \(g\) la izquierda debe dar
\(p\in L^*+V,\ p^2=2\). En general
\(L^*=\operatorname{pr}_{F^\perp}N\).
En unidades \(p_i=x_i/60\), para las 19
coordenadas sin par enumeramos
\(x_i=60n_i+12j+10k b_i\), \(j=0,\dots,4\).
En los pares ponemos \(M\pm(30d_t-15k)\),
\(M=-\sum_i x_i/6\), y exigimos
\(\sum_t d_t+\sum_i n_i+5j=0\bmod2\).
Esto equivale a elegir sumas enteras de
coordenadas de cada par con las paridades
correctas y suma total cero antes de proyectar.
Se conserva sólo \(\sum_i x_i^2=7200\)
(sumando también los seis valores de los pares).
No hay opción \(p=0\) más un oscilador para
\(1\le k<6\), porque los residuos sin par
de \(kV\) no pueden pertenecer a \(L^*\).

Las raíces izquierdas sin romper se obtienen
dentro de cada bloque de entradas \(b_i\bmod6\)
entre las 19 coordenadas; las tres raíces de
par tienen fase \(-1\) y no sobreviven.
Los tamaños de bloque son \(4,3,3,3,3,3\):
el álgebra semisimple es \(A_3\oplus A_2^5\),
con nueve cargas cartesianas abelianas más.
Esta es la tabla exacta del generador. Una
unidad de diferencia interna en el bloque
da los tres pesos de un fundamental o de
su conjugado según el signo:

| Bloque \(b_i\bmod6\) | Diferencias ordenadas a su mínimo en unidades \(1/60\) | Vectores | Copias |
|---|---|---:|---|
| 2 | \(0,0,60\) | 12 | 4 tripletes |
| 3 | \(0,0,60\) | 12 | 4 tripletes |
| 3 | \(0,60,60\) | 12 | 4 antitripletes |
| 4 | \(0,60,60\) | 12 | 4 antitripletes |
| ninguno | todas las diferencias nulas | 16 | 16 singletes semisimples |

No hay bifundamentales en esa capa. En particular,
el bloque 5 es trivial allí. La diferencia de
carga no es sólo abeliana en este sector: los
bloques 2 y 4 tienen índices opuestos y no nulos
si las patas sobreviven con la helicidad del
fundamental torcido. El índice de la teoría
completa no es la suma bruta de esta tabla.

## 3. Qué queda para obtener el espectro quiral

Los otros sectores sólo pueden añadir estados
con \(p_L\in L^*+kV\), ya que contienen \(L\)
en la red fija. Cualquier pareja de peso
cartesiano exactamente opuesto al de \(g\)
ha de estar en \(g^5\): la diferencia entre
dos entradas no emparejadas de \(V\) es \(1/6\),
y en \(L^*\) esas diferencias son enteras.
El coset de \(V\) tiene orden exactamente seis.
En los dos sectores primitivos los tres
ángulos son no nulos y los fundamentos
Ramond tienen las cargas internas opuestas:
la GSO selecciona una helicidad y su CPT.
Si el sector \(g\) sobrevive al proyector,
la CPT de \(g^5\) **no** constituye una
pareja vectorial independiente de igual
helicidad. Esto sólo afirma la separación
de cargas completas bajo esa hipótesis;
un índice que olvide las cargas abelianas
sí puede recibir cancelaciones de otros sectores.

Para hacer explícito el siguiente paso, calculamos
también la condición de pegado con \(p_R=0\).
En \(g^2,g^4\) el fijo derecho representa los
cuatro residuos de \(D_4^*/D_4\), pero no
la parte de \(A_2\); se pide que el carácter de
pegado de \(p_L-kV\) no tenga parte de orden dos.
En el modelo de pares eso significa que los
tres \(d_t\) tienen la misma paridad: si la
componente eliminada en \(F\) tiene valores
\((s_t-\bar s)/2\), multiplicarla por tres da
un vector de \(F\) entero exactamente en ese
caso. En \(g^3\), el fijo derecho sólo
representa el discriminante de \(A_2\);
la parte de orden tres se elimina cuando
\(\sum_i n_i+5j=0\bmod3\), pues multiplicar
por dos la componente de \(F\) debe dar un
vector entero. La capa de norma dos satisface
automáticamente esas condiciones en este
ejemplo. Los números **antes** del proyector
y de multiplicidades derechas son:

| \(k\) | por coset \(j=0,1,2,3,4\) | total |
|---|---|---:|
| 1, 5 | 24, 16, 4, 4, 16 | 64 |
| 2, 4 | 36, 26, 22, 22, 26 | 132 |
| 3 | 0, 36, 0, 0, 36 | 72 |

Sigue pendiente reconstruir las trazas
\(Z(g^k,g^\ell)\) sobre esas cargas, verificar
el proyector de generador con su fase de espín,
sumar el contenido no torcido y comprobar las
anomalías. No se asigna a estas capas un
número de generaciones. El cálculo sólo
identifica un candidato concreto para revisar,
sin necesidad de un nuevo censo de redes.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_colour_shell.
