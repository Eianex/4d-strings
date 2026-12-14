# La rotación extra impone una fase, pero no veta los dos términos cruzados

**Estado.** Trazas, transferencia de momentos y multiplicadores
calculados con aritmética exacta en el punto separado. La regla
de carga usa la parte ordinaria de orden tres de la anomalía,
con el cociente cíclico usual por \(C\). No se propone
proyectar a la vez \(C\) y \(\tau\), ni se calcula el coeficiente
de esfera que sigue abierto.

## 1. Convención para la rotación que no se puede proyectar

Escribo \(R=C^{-1}\); las patas tienen torsiones \(R,R^2,R^3\)
respectivamente. \(\tau\) es la
[rotación escalar del hexacódigo](MIXED-SIX-ROTATION-BOUNDARIES.md).
Elijo \(j\in\{1,2\}\) tal que \(R^2\tau^j\) fije \(D_0\).
Entonces \(\tau= C^{2j}\) en \(D_0\), y actúa con el exponente
opuesto en \(P_+=A_2(2)_+\). Denoto por \(s=\pm1\) la
orientación del levantamiento de espín de \(\tau\) en el
último plano derecho, con desplazamiento \(2s/3\).
En fase compleja uso \(e(x)=e^{2\pi i x}\) y
\(\omega=e(1/3)\).

Por separado \(R\) y \(\tau\) pasan la prueba cíclica de
nivel. Para \(\tau\), la red fija tiene rango 14,
discriminante absoluto 27 y carácter trivial; giran
12 bosones reales izquierdos y dos derechos.
El lado derecho tiene un giro \(2s/3\) de espín de orden
tres. En términos del toro, \(T^3\) es trivial sobre
cada componente derecha GSO y el exponente izquierdo
\(3(12/18)=2\) es entero. No hay residuo de orden tres puro.

En la anomalía ordinaria, la clase mixta del grupo
\(C_6\times C_3\) se puede escribir, con \(x=(a_x,b_x)\)
en las coordenadas \((R,\tau)\), como
\[
  \Omega(x,y,z)=e\!\left(\frac{k\,a_x}{3}
                  \left\lfloor\frac{b_y+b_z}{3}\right\rfloor\right),
  \qquad 0\le b_y,b_z<3.
\]
El cociclo de acción sobre un sector de torsión \(x\) es
la transgresión
\(\Omega(x,y,z)\Omega(y,z,x)/\Omega(y,x,z)\).
En esta convención queda precisamente la fase anterior.
Por ello el cubo de \(\tau\) en la torsión \(R^a\)
es \(e(ka/3)\). Para la torsión espacial \(R^2\tau^j\),
el residuo de \(T^3\) es \(2kj/3\bmod1\), que es \(1/3\)
por el cálculo de la [obstrucción](MIXED-SIX-ROTATION-BOUNDARIES.md#4-obstrucción-modular-mixta-incluso-dejando-variar-el-levantamiento).
En consecuencia \(k=-j\bmod3\). En particular, esto
**no** se representa por una \(\tau\) autónoma de orden
tres en todos los sectores de \(R\).

Al proyectar **sólo** \(R\), la lectura ordinaria es una
extensión por la simetría cuántica \(Q\), que da fase
\(e(a/6)\) a la torsión \(R^a\). La relación es
\(\widetilde\tau^3=Q^{2k}\) y se puede escoger
\(\widetilde\tau\) de orden nueve en una extensión de
orden 18. Es la aplicación del intercambio de anomalía
mixta y extensión de
[Tachikawa, §2.3 y §4.1](https://arxiv.org/abs/1712.09542).
Aquí sólo uso el carácter ordinario de orden tres:
un posible refinamiento de espín de orden dos no se
determina por ese cálculo.

## 2. Media vuelta: la traza absoluta se puede anclar

Sea \(B=R^3\tau\), de orden seis. La matriz
\(\left(\begin{smallmatrix}1&1\\3&4\end{smallmatrix}\right)\)
lleva \((1,B)\) a \((R^3,\tau)\). Se trata de un par
cíclico, no de una de las trazas mixtas independientes.
La red fija de \(B\) es la suma del sector fijo compacto
de la media vuelta y tres planos de la trialidad de
diagrama. Su firma es \((8,2)\), su determinante
absoluto 432 y el carácter fijo es trivial.

La distribución de \(q(v)=v^2/2\bmod3\) es
\((33,24,24)\) en el bloque compacto y \((3,6,0)\)
en cada uno de los otros tres. Por tanto la media de
Gauss es \(-i/(27\sqrt3)\). La fase gaussiana de la
firma \((8,2)\) es \(i\); el prefactor de Poisson deja
el coeficiente de theta \(+1/4\). Los productos inversos
de eta aportan las fases \(1/3\) y \(1/2\) a izquierda
y derecha, y amplitud cuadrada cuatro en ambas.
Así el módulo total es uno, no dos.

Para una matriz \((a,b;c,d)\), en el theta de espín con
inserción temporal \(v\), el carácter final de un peso
\(w\) es
\[
   e(-cd\,v^2/2+d\,w\cdot v).
\]
El \(d\) en el primer término importa aquí porque
\(a\ne d\); sale al completar el cuadrado de \(w=r+cv\)
en la transformación de Jacobi. Para
\(w=(0,1/2,0,1/2)\) Neveu–Schwarz y
\(v=(0,1/2,0,1/6)\) o \((0,1/2,0,5/6)\),
respectivamente, la traza sobre el vacío de momento
cero queda \(e(1/6)\) o \(e(5/6)\).
No se incluye el signo estadístico de Ramond al leer una
traza física.

En \(D_0\) los dos componentes de esa fibra llevan
\(\omega^{-j},\omega^j\) bajo \(\tau\). Su suma
es \(-1\); la fase común del resto de la fibra es entonces
\(e(-s/3)\). La [fase anterior del giro \(C\)](MIXED-SIX-ROTATION-TRIALITY.md#3-proyección-absoluta-y-fusión-sólo-quedan-dos-términos-cruzados)
elige el componente \(J\), por lo que la fase desnuda de
\(\tau\) en la pata de orden dos es \(e((-s-j)/3)\).

## 3. Trazas cruzadas: se conoce el producto de las otras dos fases

Para los sectores \(A=R,R^2\), el momento que contribuye a
la traza de \(\tau\) debe estar fijo bajo \(\tau\).
En ambos casos su red es \(A_2\) con forma dividida por
tres; los operadores de momento fijos por los dos giros
forman la subred triple, de índice nueve. Calculo la fase
en las nueve clases por transporte desde \(p=0\).
Para un representante \(x\) de \(p\) en la red padre,
escribo \(x'=x\tau=x+y(1-A)\). Al aplicar la monodromía
del operador \(U_y\) al estado de momento \(p\), la
[identidad (4.30) de Bakalov–Kac](https://arxiv.org/abs/math/0402315)
da, en vueltas,
\[
 \eta_\tau(x)+\eta_A(y)+
 c_A(yA,x')-c_A(y,x)+\tfrac12(y_\perp,y_\perp)-(p,y_0).
\]
Aquí \(y_0\) proyecta a los fijos de \(A\), y en la parte
bimultiplicativa \(c_A\) intervienen los argumentos de
\((1-e(k/N))^{-1}\) para \(1\le k<N\). Se usa el Gram
firmado, izquierda menos derecha. La fase relativa es cero
en las nueve clases para los 16 levantamientos comprobados.
Esto fija toda la theta cruzada salvo el escalar en \(p=0\).

Para relacionar esos escalares uso
\[
  -M=T\,S\,T^3\,S^{-1}\,T^2=
  \begin{pmatrix}-2&-3\\-3&-5\end{pmatrix}.
\]
En etiquetas lleva \((R,\tau)\) a \((R^{-2},R^3\tau)\):
entre \(S\) y \(S^{-1}\) queda la torsión \(R\tau\) y
\(T^3\) inserta \(R^3\). En la convención del cociclo de
arriba, el multiplicador de ese paso es \(e(k/3)\),
igual al de \((U_{R\tau})^3\) relativo a \(U_{R^3}\).
Los dos pasos \(S\) son inversos en las etiquetas módulo
tres: sólo se cambia una etiqueta por \(R^3\) entre
ellos. Por eso se cancelan las fases \(S\) del cociclo
mixto, que depende sólo de las reducciones módulo tres.
Los \(T\) exteriores no tienen acarreo de \(\tau\).

La multiplicación analítica de osciladores deja la fase
\(\varphi_{j,s}\) de la tabla. Para reproducirla, un bosón
complejo de giros \((\alpha,\beta)\) usa
\(e(ab)\eta/\vartheta[{a\atop b}]\) con
\(a=\alpha-1/2\), \(b=\beta+1/2\); se retira el
factor de frecuencia cero si \(\alpha=0\).
Las dos direcciones totalmente fijas dan \(\eta^{-2}\),
que cancela el peso de la theta de rango dos. En la
cúspide \(2/3\) la theta de momentos de Gram \(A_2/3\)
da la fase \(-1\): la suma de Gauss módulo nueve tiene
histograma \((9,0,18,0,0,18,18,0,18)\).
La parte derecha incluye la característica Ramond, con
la conjugada de la polarización positiva de \(R^2\).
Todos los módulos se conservan; el de la traza es tres.

| \(j\) | \(s\) | \(\varphi_{j,s}\) | Fase desnuda de \(\tau\) en \(R^3\) (vueltas) |
|---:|---:|---:|---:|
| 1 | -1 | \(2/3\) | 0 |
| 1 | +1 | 0 | \(1/3\) |
| 2 | -1 | 0 | \(2/3\) |
| 2 | +1 | \(1/3\) | 0 |

La fase de \(\tau\) de la pata primitiva no incluye un
término temporal extra de espín: la última componente
derecha de esa polarización es cero. En \(R^2\), el
\(\overline{\boldsymbol 3}\) de \(D_0\) es un módulo
irreducible de las corrientes fijas, y \(\tau\) las
fija; su acción a ese nivel es escalar. El compacto
tiene acción \(\tau=1\). Por eso se puede usar
\(\operatorname{Tr}_{R^2}(R^3\tau)=+3\,\lambda_2\)
en la polarización pertinente, con el signo de [la
paridad cíclica](MIXED-SIX-ROTATION-PARITY.md).
En \(R^{-2}\) se obtiene la conjugada. Si \(\lambda_1\)
es el escalar primitivo, resulta
\(\lambda_1\lambda_2=e(k/3-\varphi_{j,s})\).
Una elección de fase equivalente que multiplique el
levantamiento por \(Q\) no cambia este producto al
multiplicarlo por la tercera pata.

## 4. Regla del tres-puntos, y alcance

Por la tabla, en los cuatro casos la suma de vueltas
es \(k/3-\varphi_{j,s}+(-s-j)/3=0\bmod1\).
En cada combinación cruzada, un oscilador está en
\(D_0\) y otro en \(P_+\); bajo \(\tau\) llevan fases
opuestas y su producto es uno. Así **la carga de esta
rotación no elimina ninguno de los dos términos cruzados**,
si se usa la extensión de simetría del cociente cíclico,
no una proyección ordinaria adicional.

Es una verificación de una regla de selección. No
calcula el coeficiente de esfera, ni sustituye la
condición de fases relativas entre trayectorias del
[plano asimétrico](MIXED-SIX-ROTATION-HEXACODE.md).
El cálculo siguiente debe evaluar ese bloque con una
derivada; ya no puede hacer uso de esta rotación
simplemente para imponer otro cero.

[Código](../../src/strings4d/mixed_six_rotation_tau_trace.py) y
[tests de fases](../../tests/test_mixed_six_rotation_tau_trace.py);
[verificación de retículo y transporte](../../tests/test_mixed_six_rotation_hexacode.py).
