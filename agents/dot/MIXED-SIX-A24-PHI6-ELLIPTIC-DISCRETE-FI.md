# Orden 6: el axión apantalla la trialidad eléctrica y queda una acción diagonal

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** grupos finitos y trazas de anomalía comprobados
con aritmética exacta. La compensación usa un solo axión
universal heterótico con período \(2\pi\) y el
acoplamiento de nivel uno a un instantón unitario.
No se ha derivado la acción de cuerda completa ni 4D.

Los seis valores esperados del
[vacío elíptico](MIXED-SIX-A24-PHI6-ELLIPTIC-FI.md)
parecen dejar una simetría eléctrica de orden tres.
La parte del espectro que porta esa carga tiene una
anomalía mixta con el calibre no abeliano, de modo que
el axión no se puede ignorar. Al incorporarlo, el
orden tres puramente eléctrico desaparece, pero
queda un orden seis que combina las cargas de
calibre con el sector de giro de la cuerda.
Es una simetría heredada y reajustada, no una
derivación del número seis antes de construir el modelo.

## 1. La trialidad que dejarían sólo los seis campos

Sea \(\Lambda\) el retículo completo de cargas
eléctricas fijas antes del FI. Se obtiene aplicando
las 18 cargas a los generadores de la red de Narain
y a los representantes de sus cosets torcidos.
La materia proyectada sin masa genera exactamente
ese retículo: el subretículo calculado tiene
índice **uno**. Si \(S_i\) son los seis valores
esperados, los divisores de Smith de sus cargas son
\((1,1,1,1,1,3)\). El cociente
\(\Lambda/\langle S_i\rangle\) conserva una pieza
\(\mathbb Z_3\) que no se detecta contando sólo
el rango de las ecuaciones D. Un testigo explícito
es el vector \(v=(48,-12,\ldots,-12,60,0,0,0)\), con
trece entradas de \(-12\) en las unidades del código:
\[
 3v=4S_1-6S_2+S_3+4S_4+2S_5+S_6,\qquad v\in\Lambda .
\]
Hay un carácter \(\chi\) de orden tres que vale
uno sobre \(v\), cero sobre los \(S_i\) y cero
sobre las raíces de \(SU(11)\), módulo tres.
Así el rótulo discreto no se debe a una elección
de Cartan dentro del grupo no abeliano.

## 2. El instantón mide por qué no basta la trialidad

Para un instantón \(SU(11)\) de número uno, un
fermión Weyl fundamental o conjugado aporta un
modo de índice, ya que \(2T=1\). La carga de
la medida se obtiene sumando **un representante
por multiplete**, no todos sus once pesos.
En el espectro quiral del punto, los números
de fundamentales más conjugadas, por sectores
\(k=0,\ldots,5\), son
\[
  (2,9,1,5,3,0).
\]
La suma directa de sus cargas eléctricas da
\(a=\operatorname{Tr}Q/12\) en las **18** direcciones.
Es un vector primitivo de \(\Lambda\). El carácter
de Higgs verifica \(\chi(a)=2\bmod3\); por tanto no
es una simetría eléctrica autónoma de esa medida.

El cálculo de Green–Schwarz usa el axión universal
con período \(2\pi\) y acoplamiento unitario a
este instantón por el nivel afín uno. Su desplazamiento
cancela el de la medida, de modo que en el retículo
de caracteres se añade la relación \(a=0\) (cambiar
el signo de la relación no cambia el cociente).
Con esta fila, los seis divisores de Smith son
unos: la pieza puramente eléctrica de orden tres
ya no estabiliza el axión. Para períodos y
normalización universal, véanse
[arXiv:hep-th/9406132](https://arxiv.org/abs/hep-th/9406132)
y [arXiv:1809.08256, §2.2](https://arxiv.org/abs/1809.08256).
Si hubiese otros axiones con acoplamientos
no universales, habría que calcular de nuevo
sus caracteres y no deducirlos de esta suposición.

## 3. El orden seis que sí se puede compensar

En el orbifold existe además la simetría cuántica
que da fase \(e^{2\pi i k/6}\) al sector \(g^{-k}\).
No es un giro espacial de la partícula ni una
carga de espín. El mismo instantón pesa esta vez
\[
  \sum_{k=0}^5 k\,n_k=38=2\bmod6 .
\]
Los seis valores esperados son todos de \(k=1\).
Añadimos una coordenada al retículo y las relaciones
\[
   (0,6), \quad (S_i,1), \quad (a,2).
\]
El último par une las dos transformaciones que
compensa el mismo axión. El cálculo de Smith da
\(\mathbb Z_3\oplus\mathbb Z_6\) como parte finita
sin esa última relación, y sólo \(\mathbb Z_6\)
con ella. El generador superviviente tiene forma
\(z(q,k)=f(q)+k\bmod6\), donde \(f\) es el carácter
eléctrico entero sobre \(\Lambda\) construido
en el certificado. Anula las raíces, los valores
esperados y el carácter axiónico; se proyecta
al generador de la simetría cuántica original.
No es una copia independiente de la
trialidad apantallada.

Con este representante del generador, en los
dos repartos del cúbico marcado las cargas
de \(P,Q,A\) son \(1,5,0\). Suman seis, por
lo que el vértice no queda prohibido. Tampoco
se prohíbe el término de masa \(S_1 X A_-\):
las tres cargas son cero. El mismo orden seis
contiene una acción de orden dos y otra de
orden tres sobre las patas cargadas, pero
no obliga a cada frecuencia fraccionaria del
vértice ni explica por qué la construcción
inicial tiene que tener orden seis.

## 4. Controles de anomalía del generador compensado

Usando los fermiones quirales y un holonomía
discreta del generador, se insertan fondos de
espín de calibre conectado \(U(11)\times U(1)_x\).
Con \(C=c_1(E)\) para el haz fundamental del
[cálculo eléctrico](MIXED-SIX-A24-PHI6-ELLIPTIC-SPIN-INFLOW.md)
y \(X\) para la línea \(x\), los coeficientes del
índice con una inserción de \(z\) para
\(X^2/2, XC, C^2/2,c_2(E),-p_1/24\) son
\((612,324,690,-12,468)\). Todos son cero
módulo seis. Para el grupo
\(\mathrm{Spin}\times\mathbb Z_6\) (no una
simetría R), los invariantes de
[Hsieh, arXiv:1808.02881](https://arxiv.org/abs/1808.02881)
usan \(\sum z=468\) y \(\sum z^3=9396\):
\(2\sum z=0\bmod6\) y \(56\sum z^3=0\bmod36\).

También comprobamos un control cuadrático mixto
en \(L(6;1,1)\times S^2\) con flujo unitario
de \(x\) o del determinante. El invariante eta
relativo en la lente, obtenido de la suma de
raíces \((\lambda^{z+1}-\lambda)/(1-\lambda)^2\),
es \(z(6-z)/12\) para una estructura de espín.
Para la otra se desplaza \(z\) por 3 y se resta
la referencia neutra. El índice de \(S^2\)
multiplica esa fase. Los numeradores sumados
son \(0,72\) y \(0,0\), respectivamente:
los cuatro controles son triviales módulo 12.
No afirmamos que estos ejemplos clasifiquen
todas las anomalías globales mixtas ni que
resuelvan el límite del vacío en cinco
dimensiones.

**Reproducción:** [test_mixed_six_a24_phi6_elliptic_discrete_fi.py](../../tests/test_mixed_six_a24_phi6_elliptic_discrete_fi.py).
