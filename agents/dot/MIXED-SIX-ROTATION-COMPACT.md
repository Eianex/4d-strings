# En la cúspide, el bloque geométrico no aporta los dos osciladores del cúbico

**Estado.** Aritmética exacta en los cuatro testigos de la cúspide y sus dos giros mixtos.
La selección del correlador usa la acción bosónica cíclica y el punto con la
descomposición de abajo. No demuestra el cero (ni la no anulación) del cúbico
completo, ni la consistencia del orbifold ampliado.

## 1. Separar el toro no separa sus dos planos en el retículo de cargas

Escribo \(C=g^{-1}t^b\), con \(b=1,2\), de modo que las tres patas son
\((C^{-1},C^4,C^3)\). Para la aritmética se pueden usar los inversos
\(gt^{3-b}\); las dimensiones de las fibras y la regla de selección no
cambian al invertir \(C\). En cada testigo de la
[cúspide](MIXED-SIX-ROTATION-CUSP.md), resuelvo sobre los enteros la corrección
que hace equivariante una sección de \(L^\perp/L\). El complemento ortogonal
\(K\) de esa sección es unimodular de firma \((4,4)\), y la red padre es
\(K\oplus Q\), con \(Q\) de firma \((18,2)\). Ambas son invariantes por \(C\).
Se puede tomar una descomposición positiva/negativa compatible con esta
suma y con \(C\), sin exigir que sea la polarización de Leech ni que
preserve \(g\) y \(t\) por separado. El argumento de abajo usa ese punto.

Sea \(L\) el retículo de momentos puros de \(K\), y \(U\) una sección
integral nula de enrollamientos con \(U\cdot L^T=1\). Una sección nula
equivariante \(W=U+B L\) se obtiene con \(2B\) entero, y la obstrucción
a hacerla integral es exactamente de orden dos para las secciones
de \(Q\) construidas aquí. Para el primer testigo, en tales bases, el
giro en \(W\) tiene bloques
\[
  \Theta_3=\begin{pmatrix}0&1\\-1&-1\end{pmatrix},\qquad
  \Theta_6=\begin{pmatrix}0&1\\-1&1\end{pmatrix},\qquad
  2B\bmod 2=\begin{pmatrix}0&J\\J&0\end{pmatrix},\quad
  J=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
En los ocho cálculos \(2B\bmod2\) es no degenerada. En la polarización
racional \(L,W\), las coordenadas del retículo base satisfacen
\(w\in\mathbb Z^4\) y \(p+wB\in\mathbb Z^4\), porque \(U=W-BL\).
En cambio \((L/2,2W)\) da un retículo geométrico con \(p\) entero o
semientero y \(w\) par sin condición cruzada. Los índices de la
intersección son 16 de cada lado: no se pueden usar las etiquetas de
dicha cubierta como si fueran vacíos del retículo original.

## 2. La media vuelta deja un vacío compacto, no cuatro

Para \(A=C^n\) en \(K\), sean \(F=K^A\) y \(M=K\cap F^\perp\). El
prefactor de Poisson del sector torcido, por momento fijo, es
\(\sqrt{|\det(1-A|_M)|/|\det F|}\). Los datos exactos son:

| Pata | Rango fijo en K | Determinante fijo en K | Fibra de K | Fibra de Q |
|---|---:|---:|---:|---:|
| \(C^{-1}\) | 0 | 1 | 3 | 1 |
| \(C^4\) | 0 | 1 | 9 | 3 |
| \(C^3\) | 4 | 16 | 1 | 2 |

En la media vuelta los cuatro valores elementales no triviales de \(F\)
son \(2,2,2,2\). En el primer testigo se ve directamente: \(C^3\) fija
el plano de orden tres, pero el momento del otro plano debe ser cero
en la polarización \(L,W\); el acoplamiento semientero obliga por tanto
a que los dos enrollamientos fijos sean pares. Eso da dos planos
hiperbólicos reescalados por dos, no dos planos hiperbólicos unimodulares
como en la cubierta. Por ello \(\det(1-A|_M)=16\) se cancela con
\(|\det F|=16\). El carácter de la elevación de \(C^3\) es trivial
en \(F\) para los desplazamientos comprobados; la fibra en \(p=0\)
existe. La multiplicidad sin proyectar total \(3,27,2\) se mantiene.

## 3. Regla del correlador antes de proyectar el giro completo

Los dos osciladores izquierdos que interesan tienen carácter
\(\zeta_6^{-1}\) bajo \(C\)
([cálculo](MIXED-SIX-ROTATION-OSCILLATOR.md)).
El sector bosónico compacto se puede analizar por separado: la suma
es ortogonal e integral, y el cociclo se puede escoger producto,
restringiendo la elevación a cada subretículo. Su simetría cíclica
no tiene anomalía bosónica: en la torsión primitiva de \(K\) no hay
momento fijo, la rotación es simétrica entre izquierda y derecha y
\(6(h-\bar h)\) es entero sobre toda la fibra. Se usa el criterio
cíclico de fase modular de
[Robbins, Sharpe y Vandermeulen](https://arxiv.org/abs/2106.00693).

- En \(C^{-1}\) y \(C^4\), la acción de la torsión espacial sobre el
  vacío compacto con momento cero es \(e^{2\pi i(h-\bar h)}=1\).
  \(C^2\) es una potencia de ambas torsiones; por tanto actúa como uno
  en los dos espacios de vacíos.
- En \(C^3\), el único vacío compacto en \(p=0\) es autodual:
  la torsión es una involución y su par de dos puntos en momento cero
  no degenera. El carácter de \(C^2\) debe ser real por invariancia del
  par; como es de orden tres, es uno.

La función de tres puntos compacta es invariante al aplicar \(C^2\)
a las tres inserciones. Si uno o ambos osciladores se toman en el bloque
\(K\), el producto de caracteres compactos es \(\zeta_6^{-2}\) o
\(\zeta_6^{-4}\), nunca uno. Por tanto **esas contribuciones se anulan**
en el canal de momento cero. El argumento elimina también el término
clásico de dos derivadas en \(K\), no sólo la contracción gaussiana.
No hace falta fijar el signo de \(C\) en el vacío único. Nada obliga
a que las funciones de tres puntos del bloque residual sean cero.

## 4. La parte de orden seis que sí queda es quiral

En \(Q\), el retículo saturado \(Z=Q\cap\ker(C^2-C+1)\) es
positivo, de rango seis y discriminante \((2,2,2,6)\).
Su Gram reducido se separa como \(D_4\oplus A_2(2)\): las
24 raíces de norma dos generan el \(D_4\) de determinante
cuatro, y el otro bloque tiene Gram \(\left(\begin{smallmatrix}
4&-2\\-2&4\end{smallmatrix}\right)\). El retículo \(Z\)
no se separa integralmente del resto de \(Q\):
\([Q:Z\oplus (Q\cap Z^\perp)]=48\), por unimodularidad.

En las corrientes de peso uno de \(D_4\), \(C^2\) es una
trialidad externa. Sobre las cuatro corrientes de Cartan tiene
polinomio \(\Phi_3^2\), imposible para una permutación con
signos de cuatro ejes de orden tres. Las 24 raíces forman ocho
ciclos de tres; las posibles fases de la elevación no cambian
su traza, que es cero en esas 24 corrientes. La traza total
es \(-2\), de donde la dimensión fija es \((28-2-2)/3=8\).
La [clasificación de trialidades](https://arxiv.org/abs/1106.5115)
identifica el álgebra fija con \(A_2\), no con \(G_2\).
Además, en las mismas 28 corrientes las trazas de
\(C,C^3,C^5\) son \(2,-4,2\), todas procedentes de Cartan;
sobre el \(A_2\) fijo la traza de \(C^3\) es cero y quedan
cuatro corrientes invariantes. Son corrientes internas del
bloque, no una identificación de la simetría de partículas.

## 5. Alcance y siguiente prueba

En una cubierta geométrica se pueden sumar períodos en el plano
hexagonal con etiquetas de puntos fijos, como en
[Kobayashi et al., §3.3 y §4.1](https://arxiv.org/abs/1107.2137).
La media vuelta de esa cubierta tiene tres etiquetas no nulas que
pueden rotar, pero **eso no autoriza a usar su carácter para el
problema original**. Hay que usar el término puramente residual:
allí quedan tres polarizaciones izquierdas de orden seis por pata,
y ninguna derecha de orden seis. La pregunta siguiente es el
correlador asimétrico del bloque \(Q\), usando la trialidad del
\(D_4\), el \(A_2(2)\) y sus 48 clases de pegado, y si acopla los
estados cíclicos sin masa. No se ha calculado ese correlador ni se
deducen las cuatro dimensiones observables.

Código: [bloque compacto](../../src/strings4d/mixed_six_rotation_compact.py);
[prueba exacta](../../tests/test_mixed_six_rotation_compact.py).
