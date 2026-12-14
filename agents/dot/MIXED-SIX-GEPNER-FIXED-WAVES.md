# Orden 6: la traslación residual distingue las ondas del par de toros

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** caracteres relativos de las tres ondas en
el par intercambiado y sus bloques clásicos de Fourier,
con comprobación del cero modular de otro bloque.
No se identifica aún la combinación de contracciones
y ondas del Yukawa completo en los tres toros.

El [cálculo clásico](MIXED-SIX-GEPNER-GEOMETRIC-THETA.md)
tenía nueve ternas de puntos fijos en los dos toros
intercambiados. No basta con comprobar que cada una
da un bloque no nulo: al proyectar las ondas pueden
cancelarse. Aquí se sigue uno de los caracteres
cuánticos que distingue las ondas físicas y se
encuentra qué canal clásico de Fourier selecciona
en ese par de toros.

## 1. Un carácter cuántico se convierte en traslación

En uno de los dos primeros tríos del padre de
Fermat, el grupo es \(\langle J,D\rangle\),
\(D=(0,1,2)\). Su carácter cuántico que mide \(D\)
vale \(\omega^{(x_2-x_1)-(y_2-y_1)}\):
el primer exponente de \(D\) es cero y la
diferencia entre los dos primeros es uno.
En la red neutra, \(x+y\) es escalar módulo tres,
así que los dos caracteres de peso
\(x_2-x_1,\ y_2-y_1\) son opuestos. Son caracteres
del centro de las dos álgebras \(SU(3)_1\):
se anulan en las raíces \(3e_i-J\). Por eso
el cambio de Cartan por conjugación interna
no modifica su acción en un módulo de pesos.

En la base de [Narain](MIXED-SIX-GEPNER-QUANTUM-NARAIN.md)
con \(\tau=\rho=\omega\), los numeradores de
\(p_L,p_R\) pertenecen a \(\mathbb Z[\omega]\).
Las subredes de raíces de cada quiralidad
son el ideal \((1-\omega)\mathbb Z[\omega]\).
Al reducir los numeradores módulo ese ideal
(\(\omega\equiv1\)) se obtiene en los dos lados
\[
                  m_2-m_1+n_1+n_2\pmod3 .
\]
Emparejando los discriminantes con el pegado de
la red mínima, el carácter cuántico de \(D\) es
este exponente, hasta invertir el generador.
El carácter sigue identificado en la deformación
de corrientes que conserva \(D\): es una acción
discreta sobre las etiquetas enteras de la red.

La [dualidad derecha](MIXED-SIX-GEPNER-GEOMETRIC-DUAL.md)
intercambia \(m_1,n_1\) y lleva al exponente
\(m_1+m_2-n_1+n_2\). En ese marco, al trasladar
\(\rho'\mapsto\rho'+1\), el reetiquetado que
deja los momentos intactos es
\((m_1,m_2)\mapsto(m_1+n_2,m_2-n_1)\).
El exponente pasa a ser la suma de los momentos
nuevos. Por tanto el carácter, en esa elección
del campo \(B\), es la traslación por
\[
             \pm\frac{1+\tau'}3=\pm\frac1{1-\omega},
                    \qquad \tau'=1+\omega .
\]
Los signos se eligen iguales en los dos factores
intercambiados. El producto de los dos caracteres
de \(D_1,D_2\), invariante bajo \(A\), se convierte
en una traslación simultánea que suma uno (o
resta uno) a los tres rótulos del canal. No se
supone que una traslación de un solo factor
conmute con \(A\). Para el papel de tales
traslaciones en la multiplicidad de sectores
\(T^2/C_3\), véase
[Baur et al.](https://arxiv.org/abs/2004.05200).

Los exponentes de ese carácter en las patas
originales \(r,B,A\) son \(1,2,0\):
\(r\) tiene parte positiva \(2(D_1+D_2)\),
\(B=D_1^2\) y \(A\) no tiene fase \(D\).
El flujo \(J\) no los modifica.
Al extender la comparación a los módulos
torcidos puede haber una fase escalar de
levantamiento. La diferencia de dos acciones
del **mismo** grupo sobre los operadores
locales, con defectos invertibles, es un
contratérmino de torsión discreta. Para
\(G\times C_3^{\rm tras}\), además de la
torsión de \(G\) (nula), sólo cabe el
emparejamiento mixto entre el \(C_3\) de
\(G_{\rm ab}\) y la traslación; se obtiene por
Künneth para \(H_2\). El signo de espín no
distingue una traslación de orden impar.
Así un cambio de fase en la inserción de
traslación en el sector \(qA^e\) sólo puede
desplazar su carácter por un múltiplo de \(q_3\).
Las tres patas tienen \(q_3=2\), de manera
que **sólo cambia un desplazamiento común**.
Esto basta para distinguir las tres ondas
entre sí; no fijamos su fase absoluta ni
sus contracciones cuánticas.

## 2. Qué combinaciones de las sumas se proyectan

En la base geométrica de rótulos
\((j,j+\kappa,j-\kappa)\), la traslación
simultánea en los toros actúa por \(j\mapsto j+1\)
sin girar los osciladores. Por ello la proyección
por tres caracteres \(a_0,a_+,a_-\) da
\[
 \widehat C^{m,n}
 =3\,\delta_{\sum a=0}\,
   \left[\Theta_0^{m,n}
    +\left(\omega^\Delta+
        (-1)^{m+n}\omega^{-\Delta}\right)
                      \Theta_1^{m,n}\right],
 \qquad \Delta=a_+-a_-\pmod3 ,
\]
hasta la convención inversa para los tres
caracteres. Se deduce sumando \(\omega^{j\sum a+
\kappa(a_+-a_-)}\) y usando que las clases de
pendiente opuestas difieren por
\((-1)^{m+n}\). El desplazamiento común y la
inversión no cambian la condición
\(\Delta\ne0\) de las tres patas marcadas.
En particular, sin derivadas su bloque
clásico del par es
\(\Theta_0-\Theta_1\), no
\(\Theta_0+2\Theta_1\).

En la raya
\(\rho'=3/2+i y,\ y\ge\sqrt3/2\), que contiene
la elección anterior para Fermat,
\(Q=e^{2\pi i\rho'/3}=-u\) con \(0<u<1/6\).
Las cotas de la suma anterior dan
\(\Theta_0>0\), \(\Theta_1<0\);
en consecuencia \(\Theta_0-\Theta_1>0\)
sin aproximación de gran volumen.
Para los momentos de grado a lo sumo cuatro
hay dos familias permitidas:
- \(m=n=0,1,2\): si \(\Delta\ne0\), la diferencia
  \(\Theta_0^{m,m}-\Theta_1^{m,m}\) sigue
  siendo positiva. Para \(m=1,2\), se mejora
  el resto de la clase 1 usando sus tres
  vectores de norma 4: el resto relativo es
  menor que \(2/15\). El valor absoluto de
  la clase cero es como máximo
  \(6\,3^m u^3(1+1/6)<3u(13/15)\).
- \(m-n=\pm3\): la clase cero se anula y
  las otras dos se restan. Pasan si
  \(\Delta\ne0\), y el resultado es no
  nulo por la cota de cada bloque simple.

Es una afirmación de los momentos
**separados** del par de toros. Una
combinación lineal de momentos con
coeficientes físicos aún puede cancelarse.

## 3. Un cero exacto de la proyección no marcada

La combinación opuesta, con \(\Delta=0\)
y sin derivadas, sí se anula en Fermat
en esta elección de \(B\). Es la theta total
\[
     \theta(t)=\Theta_0+\Theta_1+\Theta_{-1},
                          \qquad t=\rho'/3 .
\]
Poisson en \(A_2\), de determinante tres
y red dual obtenida por rotación y escala
\(1/\sqrt3\), da
\(\theta(-1/(3t))=-i\sqrt3\,t\,\theta(t)\).
En \(t_*=1/2+i/(2\sqrt3)\),
\(-1/(3t_*)=t_*-1\).
Por periodicidad el multiplicador distinto
de uno obliga a \(\theta(t_*)=0\).
No es un cero encontrado por truncación.
Además es el único en esa raya con
\(y\ge\sqrt3/2\): como serie en \(u=-Q>0\),
el primer término de su derivada es \(-6\),
el de norma 3 es también negativo y la
parte positiva que puede quedar a partir
de norma 4 se acota por
\(6\sum_{N\ge4}N(N+1)u^{N-1}<1\).
Su derivada es negativa, y el cero es
simple. Los momentos equilibrados de grado
dos y cuatro de ese canal no tienen el
mismo cero: el primer término negativo
domina por la misma cota con
\(N^m(N+1)\), \(m=1,2\).
Cambiar el representante entero de \(B\)
reorganiza las fases de las clases y
obliga a transformar también las ondas;
no se deduce un cero independiente
de convención de los bloques desnudos.

**Pendiente.** Queda la identificación de
la onda de la pata \(B\) en el tercer toro
y de las contracciones de osciladores,
además de los coeficientes del vértice
heterótico. En particular, el cero exacto
de la proyección igual **no** es un cero
del Yukawa marcado. Este resultado no
modifica la conclusión sobre 4D intrínseca
de esta realización.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_fixed_waves.
