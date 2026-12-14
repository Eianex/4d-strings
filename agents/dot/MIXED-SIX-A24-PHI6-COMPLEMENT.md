# Orden 6: los dos bloques complementarios y el pegado restante

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** descomposición y cocientes de red comprobados con aritmética
exacta. Compatibilidad local de caracteres y contracciones de cuerda
libre. Falta ensamblar los bloques en un elemento de matriz de A₂₄.

En el punto \(w=+1/2\) del disco de norma 12 ya conocemos un
[bloque quiral derecho no nulo](MIXED-SIX-A24-PHI6-GEOMETRIC-CONTROL.md).
En el resto de la teoría, los dos cuantos de orden 3 y 2 parecen
competir por varios grados de libertad. Después de cambiar el Cartan
del \(A_2\) izquierdo, los bloques torcidos complementarios se separan:
uno se refleja bajo el giro y el otro tiene orden 3. El pegado que
aún los une al bloque derecho se genera por dos enlaces primarios
distintos. No hay un tercer enlace independiente entre los dos bloques
móviles complementarios.

## 1. Cartan nuevo, red móvil y rango del vacío

Partimos de los dos puntos especiales \(w=\pm1/2\). Identificamos la
base simple \((\alpha,\beta)\) del \(A_2\) izquierdo con
\((W_0\pm A_0,-g(W_0\pm A_0))\) en la red abstracta, y escribimos
\(b=\beta,\ c=-2\alpha-\beta\), de normas 2 y 6.
El cambio de Cartan por el grupo de corrientes no cambia el
retículo abstracto; cambia la parte lineal del levantamiento sobre
él. Llamamos \(g'\) a esa parte lineal. Fija \(b\), refleja \(c\)
(y contiene las fases torales documentadas en
[el cambio de corriente](MIXED-SIX-A24-PHI6-CURRENT.md)), y coincide
con \(g\) fuera de \(A_2\). Es integral en \(\Gamma\), porque la
reflexión nueva y el giro anterior actúan ambos por negación sobre
la clase de pegado \(A_2^*/A_2\); el código comprueba además la
integralidad y la isometría directamente.

Denotamos los cuatro espacios ortogonales por \(F,B_2,B_3,N_\mathbb R\):
\[
 F=\Phi_1+\mathbb R b,\qquad
 B_2=\Phi_2+\mathbb R c,\qquad
 B_3=\Phi_3,\qquad
 N_\mathbb R=\operatorname{span}_{\mathbb R}(W_0\pm2A_0,-g(W_0\pm2A_0)).
\]
Sus rangos son \(18,4,4,2\). El último es puramente derecho y
conserva el giro primitivo de orden 6; el complemento entero
sólo tiene giros lineales de órdenes 1, 2 y 3.
Sean \(D_i=\Gamma\cap B_i\), \(N=\Gamma\cap N_\mathbb R\).

Los rangos de \(1-(g')^{-k}\) para \(k=1,2,3\) pasan a
\(10,6,6\), y todos los factores de Smith no nulos son 1.
En consecuencia, a **momento fijo completo** del Cartan nuevo,
el espacio finito de vacío se reduce a una línea en los tres
sectores: no queda un álgebra de Pauli a resolver ahí.
En el Cartan antiguo sí había un doblete para \(A\). No se
contradice ese resultado: el momento fijo antiguo de \(A\)
no incluía la carga \(q_A\) sobre \(b\). En el nuevo Cartan
el doblete se distingue mediante esa carga, como en
[la inversión de Weyl](MIXED-SIX-A24-PHI6-RIGHT-GROUND.md).

## 2. Qué subredes generan todos los enlaces

Ponemos \(F_\Gamma=\Gamma\cap F\) y definimos
\[
  H_i=\Gamma\cap(F+B_i),\quad K=\Gamma\cap(F+B_2+B_3),
  \quad X_i=\Gamma\cap(B_i+N_\mathbb R).
\]
Los siguientes datos valen para ambos signos de \(w\):

* \(\Gamma\cap(B_2+B_3)=D_2\oplus D_3\) exactamente.
  \(D_2\) **ya incluye** un pegado de índice 3 entre \(\Phi_2\)
  y la nueva dirección reflejada \(c\); no hay que separarlas.
  Los determinantes absolutos de \(D_2,D_3\) son 48 y 36.
* \(K=H_2+H_3\), con la intersección \(F_\Gamma\). El exceso
  de \(H_2\) sobre \(F_\Gamma\oplus D_2\) es \((\mathbb Z_2)^4\);
  el de \(H_3\) sobre \(F_\Gamma\oplus D_3\) es \((\mathbb Z_3)^2\).
* \(X_2/(D_2\oplus N)=\mathbb Z_3\) y
  \(X_3/(D_3\oplus N)=(\mathbb Z_2)^2\).
  \(X_2+X_3\) es todo el retículo móvil de \(g'\).
  Más aún, \(\Gamma=H_2+H_3+X_2+X_3\).
  El índice de \(K\oplus N\) en \(\Gamma\) es 12: las dos
  extensiones \(X_2,X_3\) agotan también ese índice.
  No se trata de un producto de CFT: \(X_2,X_3\) comparten \(N\).

Por tanto, el pegado no determinado por el cálculo local debe
respetar enlaces de órdenes 3 y 4 que pasan ambos por \(N\).
No hay un generador que mezcle las dos partes móviles \(B_2,B_3\)
independientemente de \(F\) y \(N\).

## 3. No hay una nueva obstrucción en los dos bloques por separado

Esta comprobación usa los **levantamientos** y no sólo la matriz
del giro. En \(B_2\), orden de campos \(P,Q,A\), \(P,A\) son
reflexiones y \(Q\) es un exponente no torcido linealmente.
En \(B_3\), \(P,Q\) son giros inversos y \(A\) es el exponente.
En ambos casos \(H_i\) incluye las direcciones fijas comunes \(F\).
El certificado comprueba el levantamiento entero
\[
                  (1-(g')^{-1})H_i=D_i.
\]
Así tenemos preimagen \(\ell=\ell_F+\ell_D\in H_i\)
para **cada** desplazamiento local \(x\in D_i\),
sin usar el otro bloque móvil ni \(N\).

Escribamos \(s\) para el levantamiento de \(P\) restringido a
\(H_i\), \(u\) para el de la pata no torcida linealmente en
\(H_i\) (\(Q\) o \(A\)), y \(t=su\) para el levantamiento
de la pata de salida, la dual de \(A\) o de \(Q\).
\(s,t\) tienen la misma matriz en \(H_i\);
\(u\) es un carácter toral, que en esa subred vale
\(\exp(2\pi i(v,\ell))\). El momento de la pata \(u\)
proyectado a \(H_i\) pertenece a \(v+H_i^*\), en la
convención en que la monodromía de \(e^\ell\) es
\(\exp(2\pi i(p_u,\ell))\). Esto es cierto también si la
fase toral no es trivial. Para un mismo \(x=(1-s)\ell\),
la relación de monodromía de [Bakalov y Kac,
arXiv:math/0402315](https://arxiv.org/abs/math/0402315), (4.30),
separa la parte de Heisenberg y el operador \(U_x\).
Comparar \(t\) con \(s\) cambia su fase en
\[
  \frac{U^{(t)}_x(p_P^F+p_u^F)}{U^{(s)}_x(p_P^F)}
   =\exp[2\pi i(v,\ell)-2\pi i(p_u^F,\ell_F)]
   =\exp[2\pi i(p_u^{B_i},\ell_D)].
\]
Las constantes de ordenamiento de osciladores de la
relación son las mismas, pues \(s,t\) tienen la misma
matriz en \(H_i\). Se usa \(p_u-v\in H_i^*\) en el
último paso. Es precisamente el carácter que aporta el
exponente con momento \(p_u^{B_i}\): al transportar su
monodromía entre los contornos de los dos campos torcidos,
el desplazamiento \(x\) se lee como \(\ell_D=(1-s)^{-1}x\).
Así los caracteres de **todo** \(D_i\) coinciden después
del exponente; no queda un rótulo discreto libre en esos
dos bloques por separado. Esto no calcula la extensión
que incluye \(X_2,X_3\).

Las contracciones de Heisenberg son las de un exponente
entre dos vacíos torcidos inversos, con cero o una
creación subunitaria. Con cero creaciones el factor
normalizado es un exponencial gaussiano no nulo. Con una
creación se multiplica por la componente del momento
en la polarización del oscilador: sale directamente al
conmutar el modo de aniquilación con el exponente.
En \(B_2\), la componente izquierda del signo de \(Q\)
tiene norma cuadrada \(1/3\), y el único oscilador que se
usa allí en \(A\) es el de esa misma dirección. En \(B_3\),
el momento izquierdo de \(A\) tiene norma cuadrada
\(1/3\); su proyección compleja en la dirección del
cuanto de \(Q\) tiene norma cuadrada \(1/6\).
En el otro reparto falta ese oscilador y queda sólo
el gaussiano. En \(F\) se satisface la neutralidad de
momentos y de \(q\). Por eso **ninguna de las dos
distribuciones restantes se anula por una contracción
oscilatoria de \(B_2\) o \(B_3\)**. La prueba no requiere
que un correlador toroidal geométrico describa \(\Gamma\).

## 4. El paso que queda

El bloque derecho \(N\) tiene multiplicidad uno y valor
no nulo para las etiquetas marcadas. Los dos bloques
complementarios no tienen una incompatibilidad local de
carácter; además, los vacíos en el Cartan nuevo a momento
fijo son líneas. Aun así, falta demostrar que los
coeficientes de extensión de los dos enlaces \(X_2,X_3\)
insertan esos bloques locales, en vez de anular su
producto. Una formulación concreta es verificar la
compatibilidad del mismo elemento de matriz con los
generadores de orden 3 de \(X_2\) y de orden 2 de \(X_3\)
sobre \(N\). No se ha supuesto que el valor del control
diagonal sea el Yukawa de A₂₄ ni se ha deducido 4D.

**Reproducción:** PYTHONPATH=tests:src python -m unittest
test_mixed_six_a24_phi6_complement.
