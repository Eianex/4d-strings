# Orden 6: vacíos torcidos derechos y proyección del cúbico marcado

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** grupos y caracteres relativos comprobados con aritmética exacta;
argumento de proyección por simetría. No se ha calculado el valor del
correlador torcido restante.

En las dos familias marcadas, con la métrica de referencia de Φ3 y en los
puntos especiales \(w=\pm1/2\) de Φ6, la
[corriente izquierda](MIXED-SIX-A24-PHI6-CURRENT.md) restringe dónde viven
los cuantos \(1/3\) y \(1/2\). Aquí distinguimos dos posibles anulaciones:
los seis pares de momentos de esas dos patas forman una sola órbita y
no pueden cancelarse al proyectar. Todavía podría anularse el elemento
de matriz de un solo par. Determinamos además qué etiquetas derechas
debe usar ese elemento.

## 1. Los espacios de vacíos antes de proyectar

Conservamos el Cartan original, antes del cambio de corrientes izquierdas.
Para \(s=g^{-k}\), sean \(E_k\) el proyector al espacio fijo y
\(T_s=\Gamma\cap\ker E_k\). En un único momento fijo, el álgebra finita de
operadores de red tiene grupo de desplazamientos \(T_s/(1-s)\Gamma\).
Usar todo \(\Gamma\) en el denominador importa: el desplazamiento de
\((1-s)\ell\) no es necesariamente 1, pero es escalar en esa fibra.

Más precisamente, la monodromía de un vértice de red identifica
\(U_{s\ell}\) con \(U_\ell\) multiplicado por una fase constante y por
\(\exp(2\pi i(E_k\ell,p))\) en momento fijo \(p\); al dividir se obtiene
\[
  \frac{U_{(1-s)\ell}(p)}{U_{(1-s)\ell}(p_0)}
  =\exp[-2\pi i (E_k\ell,p-p_0)] .
\]
Es el cociente de dos escalares para el mismo operador y levantamiento;
no se ha fijado un cociclo absoluto. El emparejamiento tiene signo Narain
porque se recorren los dos círculos quirales en sentidos opuestos.
Usamos la versión para bosones libres izquierdos y derechos de las
identidades de monodromía y conmutador (4.30), (4.42) y (4.44) de
[Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315).
No aplicamos un teorema de racionalidad de un álgebra quiral positiva
al retículo lorentziano completo.

Los factores no unitarios de Smith de \(1-s\) en \(\Gamma\) dan el
cociente: la saturación de la imagen es \(T_s\).

| Pata | Rango de \(1-s\) | Cociente | Dimensión finita a momento fijo |
| --- | ---: | --- | ---: |
| \(P\), \(g^{-1}\) | 11 | trivial | 1 |
| \(Q\), \(g^{-2}\) | 8 | trivial | 1 |
| \(A\), \(g^{-3}\) | 7 | \(\mathbb Z_2^2\) | 2 |

Para \(A\), los generadores \(u,v\) tienen producto Narain impar. Para la
reflexión su conmutador es \((-1)^{(u,v)}\), y al fijar sus cuadrados se
obtiene un álgebra de dos matrices de Pauli, con un doblete irreducible,
no cuatro vacíos escalares. Las dimensiones de la tabla son del
espacio interno de bosones de red, sin contar helicidades, osciladores
ni órbitas de momento. En el sector torcido del retículo autodual los
vértices de \(\Gamma\) conectan toda la fibra afín \(E_k\Gamma\);
el carácter central lo fija la monodromía y la forma de conmutador
del cociente es no degenerada.

## 2. Qué etiqueta derecha tiene cada momento izquierdo

En ambos puntos, la red **puramente derecha** de Φ6 es \(N=A_2(2)\),
generada por \(n_0=W_0\pm2A_0,\ n_1=-g n_0\). Su Gram positivo tiene
diagonal 4 y entradas cruzadas −2. Para \(Q\) y \(A\) el certificado
resuelve \(n_i=(1-s)\ell_i\) con \(\ell_i\in\Gamma\). Por eso
\(U_{n_i}\) es escalar en un momento fijo **aunque** el espacio completo
de \(A\) sea un doblete. Esta reconstrucción usa la red pegada: no se
añade un rótulo independiente para la parte derecha.

* En \(Q\), \(N/(1-g^{-2})N=\mathbb Z_3\). Ambos generadores tienen
  la misma clase y el conmutador local es trivial. Normalizamos
  respecto al momento ancla de componente Φ2 cero. Para
  \(\varepsilon=\pm1\), el signo del momento fijo en la línea
  canónica de Φ2, se obtienen las fases relativas de ambos generadores:

  | Línea de Φ2 | \(w=+1/2\) | \(w=-1/2\) |
  | --- | --- | --- |
  | Norma 6 | \(\exp(2\pi i\varepsilon/3)\) | \(\exp(2\pi i\varepsilon/3)\) |
  | Norma 12 | \(\exp(2\pi i\varepsilon/3)\) | 1 |

  En particular, el punto norma 12 y \(w=+1/2\) tiene clase **izquierda**
  cero para \(Q\), pero no tiene etiqueta **derecha** trivial respecto
  al ancla. No se deben identificar ambos rótulos.
* En \(A\), \(N/(1-g^{-3})N=N/2N=\mathbb Z_2^2\), con conmutador
  local trivial porque todas las entradas del Gram son pares. En Φ3,
  para los momentos sin masa con \(p_R=0\) y la carga marcada se exige
  \(x,y\equiv1/6\pmod{1/2}\) y \(x^2+xy+y^2=1/12\).
  Las tres soluciones \((1/6,1/6),(-1/3,1/6),(1/6,-1/3)\) forman
  una órbita de \(g\). Las parejas de fases respecto al ancla de
  componente Φ3 cero son, en ese orden, \((-1,+1),(-1,-1),(+1,-1)\)
  en los dos puntos \(w\). Cada pareja actúa sobre el doblete entero de \(A\).

Los dos momentos ancla se fijan bajo \(g\). Por eso la acción sobre
caracteres **relativos** no añade un traslado: invierte los dos rótulos
no nulos de \(Q\) y cicla los tres no nulos de \(A\). Nada de estas
fases es por sí solo un coeficiente de fusión.

## 3. La suma de los seis pares no causa cancelación

Consideremos la terna marcada de cargas del disco de norma 12. Tomemos
un \(P\) físico y semillas \(Q_0,A_0\) invariantes bajo \(g^2,g^3\)
respectivamente. Los estados físicos de las dos órbitas se escriben
como sumas de \(g^iQ_0\) y \(g^jA_0\), incorporando las fases del
levantamiento en la acción de \(g\). Cambiar de bloque el cuanto no
cambia el estabilizador: los dos tipos de creación de grado \(1/3\)
tienen la misma fase bajo \(g^2\); los de grado \(1/2\) tienen la
misma fase bajo \(g^3\). En la descripción de Heisenberg, a partir de
las patas físicas conocidas se puede cambiar de bloque conservando
momento fijo, polarización derecha, grado total y carácter bajo el
estabilizador.

Por los restos \(m\bmod2,m\bmod3\), cada par \((i,j)\) se obtiene de
\((0,0)\) por una acción diagonal \(g^m\). La covariancia del correlador
y \(gP=P\) hacen iguales los seis términos **con las fases ya
incorporadas**. Con sumas sin normalizar, el coeficiente proyectado es
seis veces el de la semilla. Con semillas unitarias y sumas normalizadas,
es \(\sqrt6\) veces ese coeficiente. Esto funciona para cada polarización
finita admitida de \(A\); no determina cuál da un coeficiente no nulo.
Tampoco se aplica a una suma residual de períodos dentro del coeficiente
de semilla.

En el punto norma 12 con \(w=+1/2\), las dos distribuciones no excluidas
por la corriente son \((d_Q,d_A)=(1/3,0),(0,1/2)\), con
\((q_Q,q_A)=(-4/3,1/2),(2/3,-3/2)\). Las cargas de \(A\) no desaparecen
al cambiar al Cartan izquierdo de \(A_2\). Allí \(g^3\) es
\(X\mapsto-SX^tS\), donde \(S\) intercambia los índices \(+,-\).
El elemento \(-S\) del subgrupo fijo \(SO(3)\) invierte \(q_A\)
sin cambiar el momento fuera de \(A_2\) ni el carácter bajo \(g^3\).
En el suelo local de grado cero el doblete se reparte así en
\(q_A=+1/2,-1/2\). La creación de la raíz \(-b\) a frecuencia \(1/2\)
aplicada a \(+1/2\) da la componente \(q_A=-3/2\): en el Cartan nuevo
es un exponente sobre \(b\), sin crear un cuanto en el bosón reflejado.
Son estados compatibles con ambas distribuciones, no un cálculo del
correlador.

**Lo que falta:** evaluar los elementos de matriz de la semilla, en
particular el bloque derecho torcido y su pegado con los demás. Para
norma 12 y \(w=+1/2\) se puede fijar el signo de \(Q\) a \(+1\)
y el primer momento de \(A\). No hay que sumar seis elecciones
independientes de signos y raíces cúbicas de la unidad. Esto no establece
la no anulación del Yukawa en ese punto ni deduce cuatro dimensiones.

**Reproducción:** PYTHONPATH=tests:src python -m unittest
test_mixed_six_a24_phi6_right_ground.
