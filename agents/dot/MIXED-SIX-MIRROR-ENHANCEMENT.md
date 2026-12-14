# Orden 6: el Yukawa con tres osciladores obliga al álgebra A₂ en el factor libre

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** demostración exacta para la rama factorizada afín del
[Yukawa de tres osciladores](MIXED-SIX-MIRROR-THREE-OSCILLATORS.md);
raíces, fases y transformaciones discretas comprobadas también con código.
No se afirma una selección dinámica del vacío ni una construcción nueva sin toros.

## 1. El tercio de enrollamiento no puede ocurrir en un toro genérico

En el candidato, \(B=tz\) rota el primer y tercer toro y en el segundo
sólo traslada por \(p=(2+\omega)/3\). En ese segundo factor, \(z\)
actúa por \(W:w\mapsto\omega w\). Trabajamos con la red de Narain
bosónica \(\Gamma=\mathbb Z^2_w\oplus\mathbb Z^2_n\), sin líneas de
Wilson, métrica \(G=kH\), \(k=R^2/\alpha'>0\), y fondo \(\beta J\):
\[
 H=\begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix},\qquad
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 N(w)=w^{\mathsf T}Hw .
\]
En las coordenadas \((w,n)\) la forma par unimodular es
\((s,s')=n\cdot w'+n'\cdot w\). En bases ortonormales izquierda y
derecha se escribe \((s,s')=s_L\cdot s'_L-s_R\cdot s'_R\),
con \(h_{L,R}(s)=s_{L,R}^2/2\). En el sector \(B\) vale
\(s=(w,n)\in\Gamma+(p,0)\), y \(W\) actúa sobre ambos lados
(por \(W^{-{\mathsf T}}\) en la coordenada \(n\)).

Las condiciones de masa para la pata concreta con el modo \(1/3\)
del Yukawa son \(s_R=0,\ h_L(s)=1/3\): la derecha ya está en
el umbral NS, mientras a la izquierda quedan dos tercios tras el
vacío torcido y el gauge, uno para el modo y otro para el
enrollamiento. Sea \(s\) **cualquier** solución a esas dos condiciones.

La congruencia \(Wp=p\bmod\mathbb Z^2\) deja a
\(\alpha=s-Ws\) en \(\Gamma\), aun cuando \(s\) no es integral.
También \(\alpha_R=0\). Como \(W\) es rotación de \(120^\circ\),
\[
 \alpha_L^2=3s_L^2=2,\qquad
 (\alpha,W\alpha)=-1,\qquad
 (s,\alpha)=1,\qquad (s,W\alpha)=0 .
\]
Así \(\alpha,W\alpha\) son raíces simples de un \(A_2\) izquierdo
y \(s_L\) es uno de sus pesos fundamentales. Esto no depende
del radio, de \(\beta\) ni de elegir el representante de
enrollamiento más corto. Es precisamente la diferencia **de dos
cargas arrolladas relacionadas por el giro de orden tres** la que
obliga a que haya una raíz ordinaria de peso uno.

La red izquierda pura es exactamente ese \(A_2\): tiene rango
dos y una eventual extensión integral de índice \(d\) tendría
determinante \(3/d^2\), entero sólo si \(d=1\). Es primitiva en
\(\Gamma\), al ser el núcleo de la proyección a derecha. Su complemento
puro derecho tiene discriminante de orden tres por unimodularidad
([Nikulin, prop. 1.6.1](https://doi.org/10.1070/IM1980v014n01ABEH001060)).
Cambiado de signo, es un \(A_2\): en una base reducida la forma
\(\bigl(\begin{smallmatrix}2a&b\\b&2c\end{smallmatrix}\bigr)\)
satisface \(|b|\le a\le c\);
\(3=4ac-b^2\ge 3a^2\) implica \(a=1, b=\pm1,c=1\).
Los seis vértices de raíz y los dos modos Cartan realizan la
álgebra afín \(SU(3)_1\) ([Frenkel–Kac](https://doi.org/10.1007/BF01391662))
por cada quiralidad del factor bosónico,
antes del cociente, con \(c=2\). El intercambio \(A\) exige los
mismos parámetros en el otro toro del par. No se trata del
\(SU(3)\) de color ni de afirmar que sus ocho corrientes sean
invariantes del cociente heterótico.

**Control por coordenadas.** \(s_R=0\) equivale a
\(n=(kH+\beta J)w\); entonces \(h_L=kN(w)=n\cdot w\).
Con \(w=(u,v)/3,\ (u,v)\equiv(2,1)\bmod3\), se necesita
\(n_1u+n_2v=1\), luego \(\gcd(u,v)=1\), y
\[
 m=(u^2-uv+v^2)/3,\qquad k=1/m,\qquad
 \beta=\frac{n_1-k(Hw)_1}{w_2}.
\]
Recíprocamente, cada par primitivo así congruente y cualquier
solución entera de Bézout dan una solución a las dos
condiciones del modo cero; \(w_2\) no se anula y la segunda
componente se sigue de \(n\cdot w=kN(w)\).
Las soluciones de Bézout cambian \(\beta\) en múltiplos de tres
en esta parametrización, sin prescribir cómo identificar
levantamientos del orbifold bajo grandes transformaciones gauge.
Como \(m\ge1\), este modo en particular nunca permanece sin masa
al llevar a infinito el radio geométrico del par. Además del
punto usado \(u=2,v=1,k=1,\beta=-3/2\), el caso \(u=5,v=1\)
y \(n=(0,1)\) da \(k=1/7,\ \beta=-9/14\). Las seis raíces
por quiralidad se reprodujeron por enumeración exacta en ambos.
Estas soluciones sólo prueban el sector de modo cero, no la
no nulidad del Yukawa completo en todos esos puntos.

## 2. El desplazamiento es exactamente el centro quiral de orden tres

Sea \(U\) la traslación por \(p\). Denotamos
\(v_0=(p,0)\) en coordenadas \((w,n)\). Como \(s-v_0\in\Gamma\),
para \(P\in\Gamma+av_0\) la fase geométrica es
\[
 n_P\cdot p=(P,v_0)\equiv (P,s)-a(s,v_0)
 =(P_L,s_L)-a/3\pmod1 .
\]
Para rotular, usamos \(\ell\in\mathbb Z/3\) por el peso fundamental
\(s_L\), y elegimos el generador del discriminante derecho de
modo que el pegado de \(\Gamma\) sea \((\ell,\ell)\).
Se puede hacer porque el pegado de primitivos es un isomorfismo
de discriminantes, con el signo derecho ya incorporado en la
forma lorentziana. La traslación espacial \(a\) corre sólo el
discriminante izquierdo, a \((\ell+a,\ell)\).
El valor \((s_L,s_L)=2/3\) da
\[
 U\big|_{(\ell+a,\ell)}=\omega^{\,2\ell+a}.
\]
En particular, en el sector no torcido \(U\) deja intactas
todas las corrientes de raíz y actúa sobre los módulos por el
centro de \(SU(3)_1\) de la izquierda. El estado enrollado
del Yukawa es \((a,\ell)=(1,0)\), con peso \((1/3,0)\) y
fase \(\omega\). \(W\) rota su tríada de pesos mínimos:
\(s_L,Ws_L,W^2s_L\) tienen norma \(2/3\) y diferencias en
\(A_2\). Son toda la tríada, pues en la base
\(\alpha,W\alpha\) la ecuación de norma mínima se reduce a
\(x^2-xy+y^2=3\) para \(x\equiv2,y\equiv1\bmod3\).
Esto identifica el enrollamiento algebraicamente y reproduce
el primer tercio de la fase de \(B\) del cálculo de esfera.
Los otros dos tercios proceden de gauge/derecha y del
oscilador en el toro que sí gira; no se atribuyen al centro.

## 3. Prueba modular exacta del bloque bosónico aislado

Sean \(\chi_\ell=\Theta_{A_2+\ell s_L}/\eta^2\) los tres
caracteres, manteniendo las etiquetas aunque \(\chi_1=\chi_2\)
sin potenciales químicos. La suma de Poisson para esta red
da \(S_{ij}=3^{-1/2}\omega^{ij}\), porque el emparejamiento
discriminante es \(2ij/3\). El peso módulo uno es \(\ell^2/3\);
los desplazamientos de energía de vacío se cancelan entre
las dos quiralidades. Para inserción temporal \(b\),
\[
 Z_{ab}=\sum_{\ell=0}^2\omega^{b(2\ell+a)}
               \chi_{\ell+a}\bar\chi_\ell ,
 \qquad
 T: Z_{ab}\mapsto Z_{a,b+a},\qquad
 S: Z_{ab}\mapsto Z_{b,-a}.
\]
En \(T\) el factor extra es
\(\omega^{(\ell+a)^2-\ell^2}=\omega^{a(2\ell+a)}\).
En \(S\) la suma sobre \(\ell\) impone \(i-j=b\) y deja
\(\omega^{-a(2j+b)}\). No sobra ninguna fase de nivelación
en los nueve bloques de esta traslación bosónica.

Al orbifoldar **este único factor** y sumar \(a,b\), la
proyección \(2\ell+a=0\) impone \(a=\ell\bmod3\) y cambia el
pegado de \((\ell,\ell)\) a \((-\ell,\ell)\).
El mapa \(P_R\mapsto-P_R\) reconduce un pegado al otro
conservando la forma y el espectro por separado.
En el modelo de bosones de red también conserva los productos
de vértices, transportando su cociclo por la isometría.
No se ha orbifoldado el heterótico completo por el centro
aislado: en el Yukawa se usa el \(B\) compuesto y su
proyección correlacionada con los factores rotados.

## Alcance y siguiente contraste

El mecanismo para dejar sitio al modo \(1/3\) adquiere un
contenido necesario: en esta familia, no basta acertar con
un radio; ese estado fuerza un álgebra de corrientes y es
el peso fundamental torcido por su centro.
No explica por sí solo el modo \(1/6\), la elección de
esas simetrías por la dinámica, ni cuatro dimensiones
intrínsecas. La reformulación de este factor en caracteres
retiene una realización toroidal exacta. Para ir más lejos
habría que mantener el cosido \(6,3,2\) en una teoría
interna cuyo álgebra y proyección completas no se reduzcan
a ocho corrientes emergentes de dos bosones libres.

**Comprobaciones:** [pruebas exactas de raíces, fase,
transformaciones y pegado](../../tests/test_mixed_six_mirror_enhancement.py).
