# Orden 6: la dimensión cuatro sobrevive a los giros con fases en la serie A

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** demostración exacta de una cota más amplia para modelos
de Landau–Ginzburg de serie A e inventario de sus fases lineales.
No es una derivación de la simetría a partir de los primos solos.

La [cota anterior](MIXED-SIX-PERMUTATION-DIMENSION.md) suponía
permutaciones puras. Un posible escape era compensar con
una fase interna el signo impar del ciclo de seis.
Aquí se permiten esas fases. Para la pata **quiral sin masa**
la compensación ya no abre el caso \(D=5\).

## 1. Hipótesis físicas y peso de un ciclo con fases

Usamos un tensor derecho de factores de serie A
\(W=\sum_i X_i^{k_i+2}\), \(k_i\ge1\), con
\(w_i=1/(k_i+2)\) y \(c_i=3(1-2w_i)\).
Los \(D\) supercampos exteriores son RNS libres y
\(15=3D/2+\sum_i c_i\). Exigimos un gravitón de Einstein
propagante. La acción marcada \(r\) es monomial:
permuta factores iguales y puede multiplicarlos por las
raíces que preservan \(W\). Tiene orden exactamente seis,
un ciclo genuino de seis y determinante \(+1\), como exige
la conservación del generador unilateral heredado en el
levantamiento usual del sector estrecho \(J\). Su pata NS
derecha es quiral sin masa, con peso interno \(1/2\) y
\(q_R=1\). Nos referimos a la acción de la **pata concreta**,
no a otra que se obtenga por una fase de graduación
sin verificar de nuevo orden, determinante y peso.

En un ciclo de longitud \(\ell\) sobre factores iguales
sea \(s\in[0,1)\) el argumento fraccionario del producto
de sus fases. Sus autovalores tienen argumentos
\((s+j)/\ell\), \(j=0,\ldots,\ell-1\).
Si \(s=0\) queda una coordenada fija, y si no, ninguna.
Aplicando la edad inversa y restando el peso de las normales
([Basalaev–Ionov, §6.1](https://arxiv.org/abs/2011.05937)),
el suelo derecho es
\[
 q_R^{(0)}=
 \begin{cases}
  (\ell-1)(1/2-w), & s=0,\\[2pt]
  (\ell-1)/2+1-s-\ell w,&0<s<1.
 \end{cases}
\]
Las excitaciones quirales de las coordenadas fijas suman
múltiplos no negativos de sus pesos. En particular, el
6-ciclo de un \(r\) de orden seis tiene \(s=0\):
elevar a la sexta potencia deja el producto de sus fases.
Su determinante sigue siendo \(-1\), no importa cómo se
repartan localmente esas fases.

## 2. Se excluye D ≥ 5 incluso con fases de compensación

Si \(D\ge5\), el presupuesto interior es a lo sumo \(15/2\).
Los seis factores activos tienen que ser de nivel uno:
seis de nivel dos ya cuestan 9. Por tanto el suelo derecho
del 6-ciclo vale \(5/6\), y queda carga central a lo sumo
\(3/2\) para compensar su determinante. No caben dos
factores, porque cada factor no trivial cuesta por lo menos
uno. Un solo factor de nivel uno no puede producir un signo
\(-1\) con raíces cúbicas. El único caso es un factor
cuártico, de nivel dos, con fase \(-1\). Su suelo derecho
es \(1/2-1/4=1/4\). La pata total tiene entonces
\[
                    q_R\ge 5/6+1/4=13/12>1 .
\]
No hay una pata quiral sin masa de ese tipo en \(D\ge5\).
La gravedad propagante excluye \(D<4\); por tanto \(D=4\)
en esta clase, aunque se hayan permitido fases.

## 3. En D = 4 la pata r vuelve a ser un giro puro, salvo conjugación

El presupuesto interno es 9. Los seis factores activos
siguen siendo de nivel uno: si fueran de nivel dos,
agotarían los 9 sin compensar el signo. Los factores
restantes de la serie A deben sumar 3. Sólo hay tres
particiones por niveles:
\((1,1,1),(1,4),(2,2)\). Para dos factores la ecuación
es \(1/(k+2)+1/(l+2)=1/2\), cuyos denominadores son
\(3,6\) o \(4,4\). Un solo factor de la serie A tiene
\(c<3\), y cuatro exceden el presupuesto. La carga
derecha que falta tras el 6-ciclo es \(1/6\).

- **Niveles \(1,4\).** No se pueden intercambiar. Para la
  fase cúbica \(n/3\), \(n=0,1,2\), el determinante exige
  fase séxtica \(m/6\) con \(m+2n=3\bmod6\). Las tres
  contribuciones derechas totales son \(1/3,1,0\).
  En el caso de cero no queda ninguna coordenada fija
  de los espectadores; la del 6-ciclo sólo añade
  múltiplos de \(1/3\). Ninguna opción da \(1/6\).
- **Niveles \(2,2\).** Sin intercambio, el orden seis sólo
  admite fases individuales \(+1,-1\) de las raíces
  cuárticas; para compensar el signo tiene que haber
  una \(-1\), que cuesta \(1/4\). Si se intercambian,
  el producto de fases del par debe tener orden divisor
  de tres y de cuatro; es 1. El par cuesta \(1/4\).
- **Niveles \(1,1,1\).** El signo no se compensa sólo con
  raíces cúbicas; hace falta intercambiar dos. Si el
  producto de sus fases es \(\omega^{\pm1}\), el
  determinante obliga a la fase inversa en el factor
  fijo. En ambos casos su suelo conjunto es \(1/2\).
  Si el producto es 1, el factor fijo no lleva fase y
  el par cuesta \(1/6\), como se necesitaba.

Por tanto el sector es \((1)^9\) y \(r\) tiene ciclos
\((6,2,1)\), con **producto de fases trivial en cada
ciclo**. Una conjugación diagonal ajusta todas las
fases individuales de esos ciclos a uno. La pureza
de esta pata ya no es una hipótesis; no se ha probado
que el resto del grupo sea simultáneamente puro.

## 4. Cuántas fases lineales quedan en el resto del grupo

Tomamos \(G=S_3\times C_3=\langle t,A,z\rangle\) y
las [tres acciones fieles en nueve factores](MIXED-SIX-PERMUTATION-DIMENSION.md).
Las fases lineales de un levantamiento son un cociclo
\(v(gh)=v(g)+g\,v(h)\) con coeficientes en \(\mathbf F_3^9\);
conjugar por una fase diagonal añade un coborde.
En cada órbita \(G/K\) quedan los caracteres
\(\phi:K\to\mathbf F_3\). Se ve con representantes
\(s_i\) de las clases: la fase en la coordenada \(gi\)
es \(\phi(s_{gi}^{-1}g s_i)\), salvo el coborde dado por
las fases de los \(s_i\). En un ciclo de longitud \(L\)
el producto de fases es la evaluación en el
estabilizador de \(s_i^{-1}g^L s_i\).

| Acción de la permutación | Caracteres libres que dejan \(r\) puro salvo conjugación y conservan el determinante | Clases con las etiquetas fijas, módulo conjugación diagonal |
|---|---|---:|
| Órbita diagonal de seis; signo y fijo | 1 en la órbita de seis y 1 en el signo | 9 |
| Órbita diagonal de seis; natural de tres | 1 en la órbita de seis | 3 |
| Órbita horizontal de seis; natural de tres | 1 en la órbita de seis | 3 |

En la órbita de seis el único ciclo de \(r\) evalúa
\(r^6=1\), por lo que su carácter queda libre.
En la órbita de signo el producto del 2-ciclo evalúa
\(r^2=z\): el carácter del estabilizador sobre \(z\)
queda a cero, pero no el de \(t\). En el fijo
se anula el único carácter, porque \(r\) tiene
componente \(z^2\). En una órbita natural de tres,
el estabilizador es \(C_2\times C_3\); también se anula
su carácter sobre \(z\). El determinante de los
levantamientos que quedan es uno: la suma de fases
es un carácter de \(G\); en \(t,A\) se anula por
abelianización y orden, y en \(z\) se anula porque sus
ciclos de longitud tres evalúan \(z^3=1\) y sus demás
órbitas ya no llevan carácter de \(z\).
Estas son clases de acciones lineales con marcas
fijas, no una cuenta de teorías inequivalentes por
toda dualidad. Tampoco es torsión discreta.

Ya hay un filtro de carga para la pata B. En las dos
acciones diagonales, un carácter no trivial en la órbita
de seis da fase no trivial a sus tres puntos fijos bajo
B. Una de las dos cargas quirales sube en una unidad,
por lo que no se obtiene (1,1). En la primera acción,
un carácter no nulo de t en los dos factores de signo
añade 1/3 a cada suelo de B, sin excluir (1,1). En la
acción horizontal B tiene sólo 3-ciclos, todos con
producto de fases trivial, y su suelo sigue siendo
(1,1) para los tres caracteres. Esto es un filtro
previo a la proyección por centralizadores, no una
afirmación de que los campos sobrevivan.

El paso siguiente es ver cuáles de esas fases permiten
los otros dos estados simultáneamente y un cúbico
proyectado. El resultado actual incluye el escape por
fases dentro de esta familia, no otras teorías
internas ni la ocupación simultánea de los tres modos.

**Pruebas exactas:** [edades y cociclos](../../tests/test_mixed_six_monomial_dimension.py).
