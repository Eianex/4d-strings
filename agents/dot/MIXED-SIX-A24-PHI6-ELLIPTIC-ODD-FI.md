# Orden 6: el reajuste integrado deja una fuente impar en la aproximación de campos ligeros

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** clases, cargas y cotas de espectro con aritmética
exacta. Obstrucción a un perfil trivial en el modelo efectivo
de campos ligeros, con el mismo coeficiente de traza para los
modos de momento cero e impar. No es un tadpole de cuerda
completo, ni prueba que el vacío a radio infinito no exista.

El [reajuste FI a radio finito](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS.md)
cancela el término D de calibre de momento cero,
es decir, las ecuaciones abelianas integradas. Eso no exige que la fuente de calibre sea cero
en cada lugar. Aquí usamos la primera onda impar bajo el
desplazamiento de medio período para distinguir las dos
clases localizadas. El mismo soporte de seis campos no
cancela esa componente en la aproximación de trazas
ligeras, ni siquiera dando a toda la materia de volumen
la elección de fases más favorable.

## 1. Dos clases de fuentes localizadas

Usamos la recta nula del radio \(a=n_+/3\) y el
modo de calibre proporcional a \(V_a+V_{-a}\), normalizado
respecto de una función coseno de valor máximo uno.
La fase de reflexión de \(V_a\) se puede absorber
en el origen del coseno. En efecto el producto de las
dos fases de \(g\) sobre \(V_{\pm a}\) es uno, por
el OPE a la identidad, como en la
[subtorre física](MIXED-SIX-A24-PHI6-ELLIPTIC-CONTINUUM.md).
La palabra impar se refiere al signo entre las clases
de la fuente, no a que el modo de calibre sea eliminado
por la reflexión.

Para los sectores \(g^{-k}\), \(k=1,3\), resolvemos
con Smith \((1-g^{-k})d=a\) en el retículo completo.
La diferencia de carácter del modo cero de \(V_a\)
en dos estados de momentos fijos \(p,p_0\) es
\[
  \frac{U_a(p)}{U_a(p_0)}
  =\exp[-2\pi i(E_kd,p-p_0)],
  \qquad
  E_k=\frac{1}{6/k}\sum_{j=0}^{6/k-1}g^{-kj}.
\]
Es la relación de monodromía
([Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315),
ec. 4.46). El levantamiento y los factores de
orden normal, independientes del rótulo, se cancelan
en el cociente. A diferencia del cálculo de momento
par \(2ma\), aquí \(d\) no tiene por qué ser puramente
móvil y \(E_kd\) sí distingue estados. La clasificación
es invariante a lo largo de las órbitas proyectadas.

Cada signo es real para el coseno: la reflexión
\(g^3\) envía \(a\) a \(-a\), y actúa de modo escalar
sobre cada pata física de esos sectores. Los operadores
\(U_{\pm a}\), convenientemente normalizados por la
reflexión y el adjunto, son unitarios y conjugados
entre sí; la diagonal de este par tiene módulo uno
antes del factor gaussiano común que tiende a uno.
No identificamos las dos clases con una elección
absoluta de coordenada de ambos extremos: usamos
sendos orígenes, el de \(P\) para \(k=1\) y el de
\(A\) para \(k=3\). Luego damos ambos signos posibles
al origen relativo entre los dos sectores.

La cuenta quiral física, con una helicidad y
proyección, queda así. \(q_{13}\) es aquí una de
las primeras 17 coordenadas de la carga
(\(q=60p\) en esa línea, en las unidades del código),
no una nueva simetría supuesta.

| Sector y clase relativa | Multiplicidad | Traza \(q_{13}\) | Traza \(6q_b\) |
| --- | ---: | ---: | ---: |
| \(k=1,+\) | 96 | −960 | −48 |
| \(k=1,-\) | 89 | −520 | −53 |
| \(k=3,+\) | 62 | −48 | 0 |
| \(k=3,-\) | 71 | 24 | −27 |

El reparto de \(S_1,\ldots,S_6\), en el orden del
[soporte FI](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md),
es \(+,+,-,-,-,+\). Dejan una
aportación \(48\sum_i \operatorname{sign}(S_i)
\,D_i q_{13}(S_i)=2896\). En la misma convención
de trazas, la parte localizada total (incluido
ese aporte clásico) necesita compensar
\[
 D_{\rm impar}^{\rm loc}=2896-440\pm72
 \ \in\{2384,2528\}.
\]
El signo sólo cambia cómo alineamos el origen
de \(k=3\) con \(k=1\).

## 2. Cota de la contribución ligera del volumen

En el cálculo de campos ligeros, sobre la
cubierta se inserta en el lazo
\((1+g^3)/2\) después de imponer \(g^2\).
La parte diagonal sin \(g^3\) no puede cerrar
un lazo con un solo \(V_a\), que cambia el
momento. Con la reflexión, sí puede cerrar
si \(p-g^3p=a\) (o su opuesto para \(V_{-a}\)).
Por tanto en un término con el primer signo
debemos tener \(p=p_0+a/2\), con \(g^3p_0=p_0\).
No basta buscar pares en el espectro 4D de
momento cero: esta condición también prueba
las posibles fibras **semienteras** del volumen.

Buscamos en los sectores de volumen \(k=0,2,4\).
En \(k=0,2\) se resuelve
\((1-g^3)p=a\) en la red afín y se exige momento
derecho cero ortogonal al radio. La parte de
masa en 5D viene de \(p_0\); el momento a/2
se hace blando. Tras resolver las restricciones
por Smith, se enumeran las capas positivas de
peso sin masa 5D. El sector \(k=0\) no da
ningún candidato cargado y el \(k=2\) da **64**
pesos de Heisenberg, todos de \(6q_b=-2\).
De sus cargas se obtiene
\(\sum_\text{64}|q_{13}|=1328\). \(k=4\)
se incluye por CPT, no como una segunda
copia del mismo hiper junto con sus antipartículas.
Se ha usado un superconjunto que no necesita
decidir la paridad de cada candidato.

En una traza cuadrática de campos ligeros,
el coseno es \((V_a+V_{-a})/2\). En cada uno
de los dos momentos semienteros, sólo uno de
los dos sumandos cierra el lazo reflejado.
Los dos juntos y el factor \(1/2\) de
proyección dan una contribución de módulo
a lo sumo \(|q_{13}|/2\) por escalar 4D de
la hipermultipleta en la cubierta, en las
mismas unidades que una fuente localizada
unitaria. Puede haber dos escalares de
cargas opuestas por hipermultipleta (se
cuentan las dos helicidades de \(k=2\) y el
signo de la conjugada por CPT); juntos
aportan a lo sumo \(|q_{13}|\). Esto también
acota fases que mezclen etiquetas:
en el subespacio cargado, una paridad
unitaria no puede dar una traza mayor
que la suma de módulos sobre los pesos.

Por tanto ni la atribución más favorable
de signos a los pesos ligeros llega a
cancelar \(D_{\rm impar}^{\rm loc}\):
el defecto es al menos \(2384-1328=1056\)
en esta componente y estas unidades.

## 3. Qué implica y qué no

El resultado pone a prueba una extensión
específica: mismos seis valores esperados,
acoplamiento de traza común y ningún perfil
del multiplete de calibre en el intervalo.
No contradice el D plano **integrado** de
la teoría efectiva 4D. Un perfil del escalar
impar del multiplete 5D puede contribuir
a D por su derivada; también pueden importar
términos de umbral y fuentes de cuerda no
incluidas en una traza de campos ligeros.
Véanse [Groot Nibbelink et al., arXiv:hep-th/0205012](https://arxiv.org/abs/hep-th/0205012)
y el cálculo heterótico local en otro espacio
de [Groot Nibbelink et al., arXiv:hep-th/0303101](https://arxiv.org/abs/hep-th/0303101).
No usamos dichos ejemplos como un cálculo de
este orbifold asimétrico.

El siguiente paso es el tadpole impar
completo o la solución 5D con perfil,
incluyendo cómo ese perfil cambia las
funciones de onda de \(Q\). Un fallo de
la solución sin perfil no es prueba de
que el modelo seleccione 4D.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_odd_fi.py](../../tests/test_mixed_six_a24_phi6_elliptic_odd_fi.py).
