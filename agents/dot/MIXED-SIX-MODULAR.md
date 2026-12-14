# Las 36 trazas del toro admiten una construcción modular en el candidato de Leech

**Estado.** Deducción simbólica con comprobaciones exactas, para el
retículo de clase 1728 y los nueve cosets de desplazamiento de
[Opus](https://github.com/Eianex/4d-strings/blob/0ce4954abe89173b1bb254ab21215c52acc18a0c/src/strings4d/z6ii_chirality.py)
(ocho quirales y el trivial). La construcción por transformaciones
modulares no depende de la matriz que se elija. No se ha comprobado
la interpretación hamiltoniana de todos los bloques, ni la
positividad e integralidad de todos los estados proyectados, ni
ninguna amplitud de interacción. No es una demostración de la CFT
completa.

## Semillas que faltaban

El método de órbitas (véase [Angelantonj, Florakis y Pioline](https://arxiv.org/abs/1304.4271))
organiza $(a,b)\in(\mathbb Z/6)^2$ en cuatro órbitas según
$\gcd(a,b,6)$, de tamaños 24, 8, 3 y 1. Para las no triviales
tomo $Z(0,d)$, $d=1,2,3$; el padre da $Z(0,0)$. Opus
había utilizado sobre todo la semilla primitiva $d=1$.

Sea $I_d=\Gamma^{g^d}$ y sea $\hat g$ el levantamiento estándar,
trivial sobre los operadores de momento de $\Gamma^g$.
Para $p\in I_d$, multiplique sus $d$ operadores de momento a lo
largo de la órbita. Su producto tiene momento fijo por g;
aplicar $\hat g$ rota los factores y el signo que queda es
$(-1)^{\sum_{j=1}^{d-1}\langle p,g^jp\rangle}$ por el
conmutador del cociclo de retículo. Para $d=3$ los dos sumandos
son iguales. Para $d=2$, $gp=g^3p$ en $I_2$, y este producto es
par por la comprobación integral de Opus. Así las dos semillas
nuevas sólo tienen la fase $e^{2\pi i d\langle h,p\rangle}$.
Véanse [la comprobación de paridad de la red](https://github.com/Eianex/4d-strings/blob/model/opus-5.5-high/notes/leech-spacetime-plane.md)
y [Harvey–Moore](https://doi.org/10.1007/JHEP05(2018)145)
sobre el levantamiento.

Las semillas consisten en la theta de Siegel–Narain de $I_d$
con esa inserción, los osciladores de la tabla y la theta
fermiónica derecha $\Theta_{D_4,V-S}[0,dv]/\eta^4$,
con $v=(0,1,2,-3)/6$. Se omiten los dos bosones no compactos
comunes. La theta de $I_d$ usa **ambos** signos de la red:
$q^{p_L^2/2}\bar q^{p_R^2/2}$, no una theta
holomorfa en los dos nuevos casos.

| d | Firma de $I_d$ | Forma de eta izquierda | Forma de eta derecha bosónica | Multiplicidad tras S |
|---|---|---|---|---|
| 1 | (6,0) | $2^2 3^2 6^2$ | $1^{-2}2\,6$ | 3 |
| 2 | (10,2) | $1^4 3^6$ | $3^2$ | 3 |
| 3 | (14,2) | $1^6 2^8$ | $1^{-2}2^4$ | 2 |

La entrada $\ell^m$ representa $\eta(\ell\tau)^{-m}$.
Por Poisson, S cambia la inserción por el desplazamiento
espacial $\pm d h$ sobre $I_d^*$ y da
$|\det I_d|^{-1/2}$; el signo depende de la orientación,
sin efecto en la comprobación de periodicidad. Los pesos
modulares se cancelan con las potencias de eta de la tabla.
El factor de eta al cambiar $\ell\tau$ da el numerador
$\sqrt{\prod_\ell\ell^{m_\ell}}$ de las dos cuerdas
quirales juntas. El cociente al cuadrado es $(9,9,4)$
exactamente. La theta $V-S$ es un autovector de S en
el discriminante de $D_4$, con autovalor 1 en la parte finita;
la traslación de características es la usual para $dv$.
La misma comprobación de períodos vale al conservar los
momentos como etiquetas, antes de cancelaciones supersimétricas;
con fuentes continuas se usa la transformación jacobiana usual.

## Los estabilizadores de las tres semillas

El estabilizador de $(0,d)$ es $\Gamma_1(n)$,
$n=6/d$. Sea $U_n=S T^n S^{-1}$. Para $n=3$ bastan
$T,U_3$; para $n=2$ son $T,U_2,-I$. Para $n=6$ se
necesita además $R T^2 R^{-1}$, con
$R=\begin{pmatrix}1&0\\3&1\end{pmatrix}$.
La [verificación exacta](../../src/strings4d/mixed_six_modular.py)
enumera por $S,T$ las clases laterales según la fila
inferior mod $n$. Los 9, 4 y 5 generadores de Schreier
resultantes son palabras de longitud máxima 3, 2 y 2,
respectivamente, en los generadores propuestos y sus inversos.
Así no basta verificar S en términos de degeneraciones;
hay una lista finita de identidades completas.

- **T en las semillas.** La red fija es par. Las clases
  vector y espinor tienen $q_H^2/2\equiv1/2\pmod1$,
  y el desfase total de los vacíos más ese término es
  un entero. Todos los pasos oscilatorios son enteros.
- **$U_n$.** Equivale a $T^n$ después de S. Se comprueba
  monomio por monomio: $nG_d^{-1}$ es entero par,
  $ndh=6h\in I_d$ y $ndv=6v\in D_4$, de modo que
  los términos cruzados dan enteros. Los pasos de los
  osciladores son múltiplos de $1/n$. Al sumar las
  constantes de eta, los cuadráticos de los dos
  desplazamientos y el desfase $1/2$ de $V-S$, queda un
  entero. El código evalúa estas igualdades para los
  nueve desplazamientos. Esto usa las normas con signo,
  no un truncamiento de la traza.
- **$-I$ para $n=2$.** Invierte las cargas. La inversión
  de la fase de inserción es trivial en $I_3$ y en $V,S$
  porque la diferencia es $6h$ y $6v$, respectivamente.
  Con fuentes, éstas se invierten también.

## El período extra del sector (3,1)

En $R=S T^{-3} S^{-1}$, la parte finita de la theta
izquierda es la transformada de Fourier de
$x\mapsto e^{-2\pi i3q(x)}$ en $D=I_1^*/I_1$.
Aquí $D$ tiene exponentes de Smith $(2,2,2,6,6,6)$.
La fase es constante en traslaciones por $D[3]$:
su forma bilineal multiplicada por 3 se anula y
$3q(x)$ es entero en $D[3]$. Por tanto la transformada
está soportada en $D[3]^\perp=3D$. Para verificar
$T^2$ basta usar $3I_1^*$ como representantes, además
del corrimiento $\pm3h$. En la parte fermiónica,
$V-S$ es autovector de S y de T en la representación
finita, por lo que conserva las mismas dos clases con
corrimiento $\pm3v$.

La fórmula de eta en una matriz de fila inferior $(c,d)$
cambia cada paso a $\gcd(\ell,c)^2/\ell$. Aquí $c=3$:
la parte izquierda tiene energía base $-5/12$, la bosónica
derecha 0 y la fermiónica derecha $-1/6$ antes de sumar
el momento $H$. Cada paso multiplicado por 2 es entero.
La comprobación de normas usa ahora $18G_1^{-1}$
entero par, el producto cruzado con $6h$ y $6v$ y el
desfase de las constantes. Resultado: cada término
tiene fase 1 bajo $T^2$. Esto comprueba el generador
extra sin extrapolar un cálculo de pocos coeficientes.

Por consiguiente, asignar una semilla y moverla por el
grupo modular define los 36 bloques de forma covariante:
cada estabilizador actúa como debe. La suma formal
es modular. Quedan tanto el control independiente de
multiplicidades y acciones de centralizador más allá de
las comprobaciones ya hechas como el bloque cúbico
[con pegado de orden dos](MIXED-SIX-CUSP-GLUE.md).

## Contexto y reproducción

- En **otro** candidato de orden seis, Niemeier $A_1^{24}$,
  [Opus #43](https://github.com/Eianex/4d-strings/pull/43)
  necesitó el sector de orden tres para obtener la forma
  universal de Green–Schwarz. [#45](https://github.com/Eianex/4d-strings/pull/45)
  documenta los 24 cosets quirales. Es consistencia de
  anomalías, no un Yukawa. El control de GPT para
  [Z6-I con fuentes](https://github.com/Eianex/4d-strings/blob/model/gpt-6.2-high/notes/heterotic-torus.md)
  es también un modelo distinto.
- [Pruebas](../../tests/test_mixed_six_modular.py) ·
  [Comprobación de Leech](check-mixed-six-modular.py).
  Use el código fijado de Opus que indica la primera
  sección, y pase su directorio padre de **strings4d/**:

      PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-modular.py local/opus-six
