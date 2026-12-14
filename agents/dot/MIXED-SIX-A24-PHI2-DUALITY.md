# Dos familias, no infinitas, para el Yukawa marcado de A₂₄

**Estado:** descenso exacto en el retículo de signo y dos dualidades
de Narain verificadas con aritmética racional. El levantamiento
preserva las fases del sector fijo y la orientación fermiónica.
Se clasifica la **familia candidata** en la Cartan marcada, no los
posibles ceros del coeficiente en cada disco ni todos los marcos
de una teoría de cuerdas.

Tras [reducir la dirección de orden tres](MIXED-SIX-A24-PHI3-DUALITY.md),
quedaban infinitas soluciones aparentes para la dirección de
orden dos, llamada de signo porque \(g\) cambia su signo. Hay
sólo dos clases de discos, representadas por los dos ejemplos de
Yukawa ya comprobados. Un descenso de enteros lleva cualquier
otra línea candidata a una de esas dos; su norma distingue las
clases. La transformación puede cambiar la coordenada del
disco de orden seis, no eliminar ese disco.

## 1. Qué cantidades hay que reducir

El [censo de cargas y cosets](MIXED-SIX-A24-ONE-CYCLE-DISCS.md)
de las tres patas deja cuatro ternas, una con norma de signo
\(1/6\) y tres con norma \(1/3\), en la pata \(g^{-2}\).
Escalamos por seis su vector \((x,u,v)\) de signo y escribimos
\((X,U,V)=6(x,u,v)\). En unidades de retículo, sus normas son
\(n=6,12\). Las cuatro fibras aseguran \(X,U,V\in\mathbb Z\)
y \(U\equiv V\bmod 2\). El cálculo de la intersección exacta
\(\Gamma_2=\Gamma\cap\Phi_2\) da precisamente
\[
 \Gamma_2=\{(X,U,V)\in\mathbb Z^3:U\equiv V\bmod2\},
 \qquad B=6X^2-3U^2-V^2.
\]
En la base \((1,0,0),(0,2,0),(0,1,1)\) su determinante es
72. Todo vector de norma 6 o 12 en ese retículo es primitivo:
dividirlo por un entero mayor que uno daría una norma que
no es un entero par. Así la norma del generador primitivo
de una línea es un invariante incluso cuando ignoramos
la orientación de la línea.

## 2. Dos cambios integrales del retículo completo

En las coordenadas físicas de signo usamos
\[
 C:(X,U,V)\mapsto(X,(-U+V)/2,(-3U-V)/2),\qquad
 B:(X,U,V)\mapsto(-3X-2U,-4X-3U,-V).
\]
\(C\) gira la parte negativa en 120 grados; \(B\) y su inversa
permiten imponer cualquiera de los signos en el término \(2U\)
de \(X'\). Para que estas matrices den **dualidades**, hay que
prolongarlas a la red total, no sólo verificar la forma de signo:

- Para \(C\), se ciclan los tres pares izquierdos orientados
  \((19,20),(21,22),(24,23)\), con índices desde cero. Es el
  mismo giro compensado por trialidad que relacionó los tres
  candidatos de norma \(1/3\) [en el primer borde](MIXED-SIX-A24-ONE-CYCLE-ALT-YUKAWA.md).
- Para \(B\), se intercambian los dos primeros pares orientados;
  además se aplica \(g^2\) en \(\Phi_3\) y la siguiente matriz
  compleja en \(\Phi_6\), donde \(\omega=-g\) satisface
  \(\omega^2+\omega+1=0\). Usando como primer vector base
  izquierdo \((1,0,-1,-1,0,1)\) y como primer derecho
  \((1,1,0,0)\) en el bloque \(D_4\), la forma hermítica
  es \(4N(a)-2N(b)\).
  Con \(\alpha=1-\omega,\ \beta=-1\), el complemento es
  \[
       \begin{pmatrix}\alpha&\bar\beta\\2\beta&\bar\alpha\end{pmatrix},
       \quad N(\alpha)-2N(\beta)=1.
  \]
  Es una isometría compleja y puede mover el módulo primitivo
  de orden seis. La reflexión \(V\mapsto -V\) en \(B\) es
  importante: un boost con la misma mezcla \(X,U\) pero sin
  reflejar \(V\) invertiría la orientación de la parte derecha
  de signo.

Para ambos mapas el
[certificado](../../tests/test_mixed_six_a24_phi2_duality.py)
comprueba la matriz entera en la base de \(\Gamma\), su
determinante de valor absoluto uno, la conservación de la
forma y la conmutación con \(g\). También verifica que la
diferencia del desplazamiento tiene fase entera en
\(\Gamma^g\). Como en el caso de \(\Phi_3\), los dos
levantamientos bosónicos difieren por un carácter trivial
en \(\Gamma^g\); se absorbe por conjugación con una traslación.
Esto verifica el pegado de forma directa, en lugar de
suponer una prolongación de isometría de
[subretículo](https://www.mathnet.ru/eng/im1677).

En \(\Phi_2\), el signo de orientación del plano negativo
es el signo de \(\det M\) dividido por el signo temporal de
\(M\). Ambos son negativos para \(B\), ambos positivos para
\(C\); por tanto los dos preservan la orientación derecha
para cualquier línea futura que se tome como referencia.
En \(\Phi_3,\Phi_6\) las partes derechas se transportan con
orientación compleja. Así la rotación derecha de signo por
180 grados no cambia de levantamiento espinorial, las
partes complejas se entrelazan con el mismo ángulo y no se
invierte la proyección GSO.

## 3. Descenso sin corte a una altura arbitraria

Normalizamos \(X>0\), pues sólo importa la recta. A norma
\(n\), la longitud de \((\sqrt3 U,V)\) es
\(R=\sqrt{6X^2-n}\). Entre los tres giros \(C^j\) y el valor
absoluto de la proyección sobre el eje \(U\), hay seis
semirrectas a intervalos de 60 grados. Para por lo menos
un \(j\), el valor resultante cumple
\[
 \frac R2\le |U_j|\le \frac R{\sqrt3}<2X.
\]
Si \(n=6\) y \(X\ge2\), o \(n=12\) y \(X\ge3\), ya se tiene
\(R/2>X\). Eligiendo \(B\) o \(B^{-1}\) según el signo de
\(U_j\), queda \(|X'|=|3X-2|U_j||<X\). El retículo integral
hace que termine.

- Para \(n=6\), al llegar a \(X=1\) la única posibilidad
  es \((1,0,0)\), el plano original.
- Para \(n=12\), la altura mínima es \(X=2\). Las seis
  soluciones de \(3U^2+V^2=12\) forman dos ternas bajo
  \(C\), las de \((2,2,0)\) y \((2,-2,0)\). \(B\) lleva
  \((2,-2,0)\) a \((-2,-2,0)\), que es la misma línea
  que \((2,2,0)\). Al dividir entre seis se recupera el
  segundo plano, \((1/3,1/3,0)\).

Un automorfismo de \(\Gamma\) que conserva el grupo de giro
conserva \(\Phi_2\) y su norma primitiva. Por eso las dos
líneas canónicas no se identifican en este grupo de
dualidades. La prueba cubre todos los candidatos de las
cuatro fibras, sin límite de rapidez. Junto al resultado de
\(\Phi_3\), da dos familias de discos como representantes;
no afirma que cada punto de ambos discos tenga coeficiente
distinto de cero. Ya hay
[un punto físico en la primera](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md)
y [otro en la segunda](MIXED-SIX-A24-ONE-CYCLE-ALT-YUKAWA.md).

**Siguiente problema físico.** La parte aritmética separa los
papeles de 2 y 3 y cierra este recuento de alternativas en la
carta marcada. Falta estudiar el coeficiente a lo largo
del disco de orden seis y qué condiciones harían necesario
el acoplamiento de materia para argumentar 4D, no sólo
posible en estos dos ejemplos.
