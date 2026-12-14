# Orden 6: retículo eléctrico y compatibilidad del influjo de espín

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** retículo eléctrico perturbativo, paridad de
representaciones y ejemplo de índice comprobados con
aritmética exacta. No se calculan los niveles de cuerda,
el espectro magnético ni las fases de torsión.

El [censo del volumen](MIXED-SIX-A24-PHI6-ELLIPTIC-BULK5.md)
probó la cuantización de tres coeficientes de anomalía
por separado. Aquí identificamos qué combinaciones de
carga distinguen todos los estados perturbativos tras
el reajuste elíptico. Usamos ese grupo eléctrico para
probar la compatibilidad de las anomalías abelianas,
mixtas y no abelianas en conjunto. Un ejemplo detecta
una fase que no aparece si las cargas abelianas se
tratan por separado.

## 1. Retículo eléctrico, también para excitaciones masivas

Llamamos \(\lambda\) al peso del factor no abeliano,
\(\nu(\lambda)\) a su clase en el cociente de pesos
por raíces y \(x,u\) a las dos cargas residuales
del [censo FI](MIXED-SIX-A24-PHI6-ELLIPTIC-CHIRAL.md).
En nuestras unidades, \(\nu\) es la suma de las
diferencias entre las once coordenadas de color y
la última de ellas, reducida módulo 11. La fundamental
tiene clase \(+1\) y su conjugada, \(-1\).

En el fondo elíptico se verifica en los 28 generadores
de \(\Gamma\) y en los representantes afines torcidos
de \(k=1,2,3\) que
\[
  \lambda\in P(A_{10}),\qquad x,u\in\mathbb Z,\qquad
  u+\nu(\lambda)=0\bmod11 .
\]
Los sectores \(k=4,5\) son los conjugados CPT.
La verificación no se restringe a las capas sin
masa: en \(k\) los momentos fijos están en un
coset de \(E_k\Gamma\), y las corrientes de carga
están en el subespacio fijo común. Por eso aplicar
\(E_k\) a un generador de \(\Gamma\) no altera
ninguna de las cargas comprobadas. El oscilador
de Heisenberg no cambia sus modos cero. La
proyección puede suprimir estados, pero no
introducir una clase de carga nueva. Los valores
esperados del soporte FI son neutros para
estas corrientes residuales.

La inclusión inversa ya la da la materia que
no puede emparejarse tras el FI en este soporte:
hay singletes con \((x,u)=(-1,0),(0,11)\) y una
fundamental con \((-1,-1)\), además de las raíces
de calibre. A partir de éstos se generan todas
las ternas admitidas. En efecto, se resta un
múltiplo de la fundamental para quitar la clase
del peso, luego raíces, luego múltiplos de los
dos pasos singletes. Por tanto el retículo
generado por cargas eléctricas perturbativas
es exactamente el de la congruencia, no sólo
un subretículo compatible con ella.

El grupo conectado que actúa fielmente en
este espectro eléctrico es
\((SU(11)\times U(1)_u)/\mathbb Z_{11}\) acompañado
de \(U(1)_x\), que es isomorfo a
\(U(11)\times U(1)\). No se está midiendo un
grupo de operadores de línea ni descartando
estados no perturbativos.

## 2. Igualdad de clases de índices en el intervalo

En un fondo cerrado de espín de dimensión seis, para
una representación \(R\) ponemos
\(I(R)=\int [\widehat A(T)\operatorname{ch}(R)]_6\).
El índice de Dirac es entero y
\(I(\overline R)=-I(R)\), porque los términos de Chern
que contribuyen tienen grado impar. Es el índice
que da la anomalía de la frontera y la contribución
semientera de paridad de los fermiones del volumen.
Véanse [Freed y Hopkins, arXiv:1604.06527](https://arxiv.org/abs/1604.06527)
y [Groot Nibbelink et al., arXiv:hep-th/0205012, §6](https://arxiv.org/abs/hep-th/0205012).

- **Volumen periódico:** en cada clase conjugada
  no neutra \(\{R,\overline R\}\) hay acuerdo
  módulo dos entre la multiplicidad total del
  censo 5D periódico y la del censo quiral
  proyectado \(k=0,2,4\). La mitad de sus
  índices totales difiere por una combinación
  entera de índices de representación. El par
  conjugado adicional al radio elíptico no
  contribuye a la diferencia.
- **Volumen semientero:** las etiquetas
  intercambiadas por la reflexión dan 8, 6, 4 y 2
  singletes, con cargas \((0,-11),(0,0),(0,-22),(0,11)\).
  Cada multiplicidad es par y no afecta la clase
  fraccionaria. Para las que sí contribuyen a
  la diferencia entre extremos, los signos no
  calculados multiplican \(I(R)/2\); cambiarlos
  altera sólo un índice entero.
- **Materia localizada:** aporta índices enteros.
  Las dos fronteras deben sumar cero en el
  polinomio de anomalía residual integrado, lo que
  se verificó en el censo 4D.

Así la clase fraccionaria del influjo que exige
una frontera coincide con la clase de paridad del
volumen ligero, sin elegir sus signos. La prueba
funciona para los haces del cociente, no sólo para
los que provienen del grupo producto. Es una
igualdad de clases del polinomio en fondos de
espín, no un cálculo del acoplamiento real de
Chern–Simons ni de anomalías de torsión.

## 3. Una prueba que no se ve con los dos flujos separados

Con flujos abelianos independientes \(X,U\) (clases
primeras de Chern) y sin campo simple, los coeficientes
del índice de volumen en la base de espín son
\(44,-154,0,-3806,-308,176,176\), todos pares.
La base toma \(I(1,0),I(0,1),\int X^3,\int U^3\)
y las tres combinaciones mixtas
\(\int(X^2U+XU^2)/2,\int X^2U,\int XU^2\).
La primera mixta es entera por la identidad de Wu
en una variedad de espín. Así el test puramente
abeliano en el grupo producto da índice par.

En el cociente escribimos \(E\) para el haz de una
fundamental de \(u=-1\) y \(D=\det E\). Si
\(f=1,-1,0\) para fundamental, su conjugada y
singlete, la congruencia dice que \(j=(u+f)/11\)
es entero. El haz de la representación se obtiene
multiplicando \(E,E^\vee\) o la línea trivial por
\(D^{-j}\) y por la línea de carga \(x\).

Como prueba tomamos \(\mathbb{CP}^3\), que es
de espín y tiene \(p_1=4H^2\),
con \(H\) el generador normalizado por
\(\int H^3=1\). Sea \(E=L\oplus\mathbf1^{10}\)
con \(c_1(L)=H\), y flujo \(x=0\). El determinante
no es una potencia undécima y el haz no se
levanta al producto. Una línea de Chern \(dH\)
tiene índice \((d^3-d)/6\), al multiplicar el
carácter de Chern por \(1-p_1/24+\cdots\).
La suma exacta de volumen es **1**, impar.
El control \(E=L^{\oplus11}\), que sí se
levanta, da 3806, par. El flujo que usa
el centro revela una contribución de paridad
invisible al test puramente abeliano del producto.
Su clase sigue siendo compatible con la frontera
por la prueba de representaciones de la sección 2.

Esto no resuelve el vacío FI a radio infinito:
faltan los coeficientes que genera la cuerda,
la respuesta de la pata ligera a la fuente local
y la deducción de 4D intrínseco.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_spin_inflow.py](../../tests/test_mixed_six_a24_phi6_elliptic_spin_inflow.py).
