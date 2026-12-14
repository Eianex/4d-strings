# La dirección de orden tres no añade un nuevo Yukawa físico

**Estado:** isometría exacta del retículo de Narain, certificado
finito del pegado integral y argumento explícito del levantamiento.
No es una suma aproximada de correladores. El alcance es la
Cartan marcada de A₂₄ y las fibras de las ternas de cargas
del [censo de los discos](MIXED-SIX-A24-ONE-CYCLE-DISCS.md).

Parecía que el Yukawa podía reaparecer al mover la dirección
compleja de orden tres: a cierta distancia vuelve a admitir
una pata sin masa de nivel \(1/2\). La pregunta era si eso era
un **nuevo** punto de la teoría. No lo es: en todos los puntos
aritméticos de esa fibra, incluso lejos, un cambio integral de
momentos y enrollamientos lleva la dirección de orden tres al
valor original. El cambio deja en su sitio la dirección de
signo (orden dos) y cada punto del disco primitivo de orden
seis. Por ello no cuenta como un tercer ejemplo independiente
del Yukawa de \(1/6,1/3,1/2\).

## 1. La fibra de la pata de orden dos

La pata del sector \(g^{-3}\) no ve giro en el bloque de
autovalores primitivos de orden tres (\(\Phi_3\)). El censo de
neutralidad de las cuatro ternas da una misma carga fija para
esa pata y un único coset allí:
\[
(x,y)\in(1/6,1/6)+(1/2)\mathbb Z^2,\qquad
(u,v)\in\mathbb Z^2,\qquad
4(x^2+xy+y^2)-2(u^2+uv+v^2)=1/3.
\]
El vector \(w=(x,y,-x-y,x,y,-x-y;u,v,-u-v)\) se escribe
omitiendo componentes nulas a izquierda y derecha.
Para que el estado no tenga momento derecho, el plano
positivo debe ser precisamente \(\langle w,gw\rangle_\mathbb R\).
Los candidatos más cercanos fuera del origen tienen
\(\cosh^2 r_3=7\), pero no limitamos la prueba a esa capa.

Sea \(\omega^2+\omega+1=0\) y usemos \(g\) como multiplicación
por \(\omega\) en \(\Phi_3\). En ese bloque tomemos como marco
\(w_0=(1/6,1/6,-1/3,1/6,1/6,-1/3;0,0,0)\) y
\(a_0=(0,\dots,0;1,-1,0)\). Con \(w=\alpha w_0+\beta a_0\):
* Para \(\alpha=a+b\omega\), \(a=2x+4y\), \(b=2(y-x)\).
  Así \(\alpha\in1+(1-\omega)\mathbb Z[\omega]\); dos
  incrementos generadores en \((a,b)\) son \((1,-1),(2,1)\).
* Los vectores \(a_0,ga_0\) dan una base entera del retículo
  \(A_2\) derecho, así que \(\beta\in\mathbb Z[\omega]\).
* La forma del retículo es
  \(B(w,w)=N(\alpha)/3-2N(\beta)\), con
  \(N(a+b\omega)=a^2-ab+b^2\). La condición física de la
  fibra es \(N(\alpha)-6N(\beta)=1\).

## 2. El cambio de base conserva también el pegado de los bloques

En el marco anterior, la transformación del bloque de orden
tres es
\[
M_3=\begin{pmatrix}\alpha&6\bar\beta\\
                    \beta&\bar\alpha\end{pmatrix}.
\]
Su primera columna lleva \(w_0\) a \(w\); la segunda es
ortogonal y tiene norma \(-2\). La ecuación de norma
garantiza que \(M_3\) preserva la forma y conmuta con \(g\).

Eso **no** basta para conservar el retículo completo. Las
partes de orden 3 y 6 se encuentran pegadas: sus polinomios
\(\Phi_3,\Phi_6\) coinciden módulo 2. Para este retículo
concreto, se prolonga \(M_3\) con \(g^k\) en \(\Phi_6\),
y la identidad en \(\Phi_1,\Phi_2\). La norma fuerza
\(\alpha\not\equiv0\pmod2\), y el exponente que funciona es:
\[
\begin{array}{c|ccc}
 \alpha\bmod2 & 1 & 1+\omega & \omega\\
 \hline
 k & 0 & 2 & 4
\end{array}
\]

La verificación de pegado es **finita y cubre la fibra
infinita**. En la base integral \(\Gamma\), la matriz de la
prolongación es afín en los coeficientes de \(\alpha,\beta\)
para \(k\) fijo. Basta comprobar las diferencias por dos
veces cada uno de los cuatro incrementos generadores
(dos de \(\alpha\), dos de \(\beta\)) y un representante
de cada clase módulo 2 con \(\alpha\) impar: doce
representantes. El [certificado reproducible](../../tests/test_mixed_six_a24_phi3_duality.py)
comprueba todas esas matrices con números racionales
exactos. En las dos clases no triviales, poner \(k=0\)
no pasa la comprobación para esta prolongación. Una vez
la prolongación verifica la ecuación de norma, su
determinante es de valor absoluto uno; una inclusión
integral de ese determinante es un automorfismo de
\(\Gamma\), no una aplicación a un subretículo.

## 3. Qué se identifica de la teoría física

Una isometría integral transporta el desdoblamiento
positivo/negativo del retículo al desdoblamiento del otro
punto y con ello la teoría toroidal (véase
[Groot Nibbelink y Vaudrevange](https://arxiv.org/abs/1703.05323)).
Aquí fija la dirección de signo y \(g^k\) preserva toda
recta positiva compatible con \(g\) en \(\Phi_6\).
Además la prolongación **fija punto a punto \(\Gamma^g\)**,
incluso con el desplazamiento del modelo. Al conjugar el
levantamiento bosónico de \(g\) por un levantamiento de \(M\),
los dos operadores lineales coinciden y la razón de sus
fases es un carácter de \(\Gamma\). Ese carácter es trivial
en \(\Gamma^g\), pues \(M\) fija cada uno de sus vectores.
Por tanto se factoriza por \((1-g)\Gamma\); al extenderlo a
\(\Gamma\) se puede absorber por conjugación con un carácter
de traslación. En el lado fermiónico transportamos el marco
ortogonal derecho y su levantamiento espinorial, que
entrelaza los mismos giros; no se cambia la proyección GSO.
Así se identifica el orbifold cíclico completo y no sólo
la lista de pesos bosónicos.

En particular, en cada punto de esa fibra el espacio
correspondiente a los tres grados de oscilador, entendido
con la Cartan transportada, y su correlador coinciden con
los del problema en \(r_3=0\), manteniendo cualquier valor
de los otros bloques. Esto incluye el Yukawa de partida,
el alternativo de signo y las soluciones FI transportadas
donde ya existían, sin cálculo nuevo de un coeficiente ni
prueba de que cualquier otro punto de signo funcione. Un
correlador que no se ha evaluado en un punto de signo no se
vuelve no nulo por aplicar la dualidad.

**Consecuencia útil:** para contar candidatos físicos en
esa carta basta clasificar las líneas del bloque de orden
dos y estudiar el disco de orden seis, no multiplicar por
las soluciones de la ecuación de Eisenstein. El papel
conjunto de 2 y 3 aquí es un hecho de pegado demostrado,
no una derivación de la regla de los primos ni de 4D.
