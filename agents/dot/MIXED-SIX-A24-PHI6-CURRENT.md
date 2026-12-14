# Una carga continua que selecciona partes del Yukawa de tres cuantos

**Estado:** argumento exacto para el bloque izquierdo libre y
[censo exacto](../../tests/test_mixed_six_a24_phi6_current.py)
de cargas y osciladores de ese bloque. Es una condición sobre
cada componente del correlador, no una prueba de anulación
del Yukawa completo ni un nuevo cálculo del pegado de los
sectores torcidos.

En los dos [puntos elípticos](MIXED-SIX-A24-PHI6-DISK.md)
\(w=+1/2,-1/2\), comunes a las dos familias de signo, el giro
discreto que dejaba fija la supercarga se puede estudiar con
una **corriente continua** del lado izquierdo. La carga de
esa corriente restringe cómo pueden repartirse los cuantos de
\(1/6,1/3,1/2\). Incluso en una componente que satisface la
neutralidad, la interacción se anula exactamente: aparece un
oscilador sin nada con que contraerse.

## 1. De un giro del retículo a una corriente conservada

En cada punto \(w=\pm1/2\) las dos direcciones izquierdas
del bloque \(\Phi_6\) tienen las raíces de \(A_2\) y generan
\(\widehat{\mathfrak{su}}(3)_1\). Su tensor de energía es el
de esos dos bosones. El giro \(g=-\omega\) en la Cartan
original restringe en las corrientes a la conjugación de
carga \(X\mapsto-X^T\) compuesta con el adjunto de
la permutación real \(P:e_i\mapsto e_{i+1}\) de orden tres.
Cualquier diferencia de fases sobre las raíces entre las
dos realizaciones del mismo giro es un carácter de \(A_2\);
se absorbe por conjugación con su toro porque \(1-g\) es
invertible en este plano. Esto sólo cambia la base de las
corrientes: no se presupone que el levantamiento del modelo
se reduzca a una permutación en todo el retículo.
Véanse [Kac y Todorov](https://arxiv.org/abs/hep-th/9612078)
para orbifolds afines con conjugación de carga y
[Bakalov y Kac](https://arxiv.org/abs/math/0402315) para la
descomposición torcida en osciladores y momentos.

Diagonalizamos \(P\) por Fourier, con autovalores
\(1,\omega,\omega^2\). La transpuesta se transforma en
\(X\mapsto-SX^TS\), donde \(S\) permuta los índices \(+\) y
\(-\). En la nueva Cartan queda fija la dirección
\(b=(0,1,-1)\), de norma dos, y se refleja
\(c=(-2,1,1)\). La parte interior \(P\) corresponde a la
traslación \(b/3\); por tanto \(J=i b\cdot\partial X_L\) es
una corriente no rota en el orbifold, con carga \(q=b\cdot p\).
Su conservación es exacta en la esfera.

La raíz \(E_b\) tiene signo menos bajo \(-SX^TS\), y fase
\(\omega^2\) bajo el adjunto de \(P\). La fase combinada
es \(-\omega^2=\exp(2\pi i/6)\). Con momentos entrantes en
el sector \(g^{-k}\), la monodromía de \(E_b\) da
\[
                        q\in\mathbb Z-k/6.
\]
\(E_b\) es un exponente que sólo usa el bosón invariante:
la parte del estado en otros bloques no afecta este
exponente de monodromía. Para \(k=2\), la reflexión
desaparece y la condición para las otras raíces es
\(p\in A_2^*-2b/3\).

Hay una distinción importante entre el giro lineal y su
fase. El representante dado por la corriente,
\(H_J=\exp(2\pi i J_0/3)\), cumple
\[
             H_J^3\big|_{g^{-k}}=e^{-2\pi i k/6}.
\]
Es la simetría cuántica del orbifold: la fase distingue los
sectores aunque el cubo sea trivial en el retículo padre.
En particular \(H_J\) no se puede tratar como una carga
discreta de orden tres en cada sector torcido. La carga
aditiva \(q\) evita esta ambigüedad. No se afirma que otra
implementación del mismo mapa lineal tenga las mismas
fases que \(H_J\).

## 2. Qué permite el peso de los tres modos

En la Cartan original, \(\Phi_6\) es un bosón complejo libre.
Para \(k=1,2,3\) el suelo izquierdo de giro es
\((k/6)(1-k/6)/2\). La pata \(P\) de orden 6 tiene que poner
su cuanto \(1/6\) en \(\Phi_6\): ningún otro bloque tiene
una frecuencia tan pequeña. La pata \(Q\) de orden 3 puede
poner \(1/3\) en \(\Phi_3\) o \(\Phi_6\), y la pata \(A\)
de orden 2 puede poner \(1/2\) en \(\Phi_2\) o \(\Phi_6\).
Sea \(d_Q\) o \(d_A\) la parte del grado total de esa pata
que cae específicamente en \(\Phi_6\).
El tensor de energía de \(A_2\) no cambia con Fourier,
de modo que se puede releer cada componente al mismo peso
en la nueva Cartan. Para \(k\) impar,
\[
                 h_{\Phi_6}=\frac1{16}+\frac{q^2}{4}+N_{\rm ref},
\]
en la capa considerada, con \(N_{\rm ref}\) entero o
semientero no negativo para el bosón reflejado; un
oscilador entero de \(J\) no cabe. Para \(k=2\) los
pesos estudiados son menores que uno y se leen de
\(p^2/2\) en la red desplazada (sin osciladores).

| Pata | Grado en \(\Phi_6\) | Cargas locales posibles |
| --- | ---: | --- |
| \(P\) | \(1/6\) | \(5/6\), vacío reflejado |
| \(Q\) | 0 | \(-1/3,2/3\) |
| \(Q\) | \(1/3\) | \(-4/3,2/3\) |
| \(A\) | 0 | \(-1/2,+1/2\), vacíos reflejados |
| \(A\) | \(1/2\) | \(-3/2,+3/2\), vacíos; \(-1/2,+1/2\), un oscilador reflejado |

Estas listas son necesarias para los vértices sin masa
con las marcas; no cuentan los estados que quedan al
aplicar todas las proyecciones y las clases de pegado.
El código verifica la conjugación de Fourier y las capas
con aritmética exacta, sin suponer esos pasos adicionales.

## 3. Una anulación exacta, sin declarar nulo todo el Yukawa

Imponer \(q_P+q_Q+q_A=0\) deja seis combinaciones
locales. En una de ellas sucede algo que la conservación
de la carga por sí sola no detecta:

* \(d_Q=1/3,\ d_A=1/2,\ q_Q=-4/3,\ q_A=+1/2\).
* En \(Q\) el único momento al peso \(4/9\) con carga
  \(-4/3\) es \(p=(0,-2/3,2/3)=-2b/3\). En particular
  su componente sobre \(c\) es cero.
* En el bosón reflejado, \(P\) está en el vacío, \(Q\)
  es un vértice no torcido sin momento ni oscilador,
  y \(A\) tiene una creación de frecuencia \(1/2\).
  El operador de \(Q\) conmuta con los osciladores de
  ese bosón. El modo de aniquilación pasa a través de
  \(Q\) hasta el vacío y da cero. Esto no depende de
  cómo \(Q\) actúe sobre la multiplicidad finita de
  vacíos ni de las fases del pegado. El posible factor
  de la contracción con un exponente sería proporcional
  al momento transversal, que aquí es cero.

| \(d_Q\) | \(d_A\) | \((q_Q,q_A)\) neutro | Prueba del bloque aislado |
| ---: | ---: | --- | --- |
| 0 | 0 | \((-1/3,-1/2)\) | No excluido |
| \(1/3\) | 0 | \((-4/3,+1/2)\) | No excluido |
| 0 | \(1/2\) | \((-1/3,-1/2)\), \((2/3,-3/2)\) | No excluidos |
| \(1/3\) | \(1/2\) | \((-4/3,+1/2)\) | **Cero del oscilador** |
| \(1/3\) | \(1/2\) | \((2/3,-3/2)\) | No excluido |

Así, **cuando ambos cuantos de orden 3 y 2 caen en
\(\Phi_6\)**, sólo una de las dos combinaciones de carga
neutras puede aportar. Estar en la última columna como
«no excluido» no demuestra que la proyección lo deje
pasar ni que la suma de las otras partes sea distinta
de cero. El siguiente paso es resolver los cosets y
multiplicidades de los campos a estas cargas, y evaluar
las contracciones restantes. El resultado sí descarta
una componente concreta del Yukawa, pero no fija todos
sus ceros, ni obliga a que el espacio sea 4D.

## 4. El pegado fija la carga de la pata de orden tres

Hay una mejora para las dos líneas de signo representantes.
Podemos determinar **qué** carga de \(Q\) permite el retículo
en cada grado de \(\Phi_6\), aunque no su multiplicidad después
de proyectar. Sea \(R=A_2\) el retículo izquierdo del §1
y \(K=\Gamma\cap R^\perp\). El determinante de \(K\) es 3;
los cosets de pegado se etiquetan por \(R^*/R=\mathbb Z_3\).
En la base \((\rho,-g\rho)\) del documento anterior, la
proyección de \(\Gamma\) a \(R^*/R\) tiene rótulos
\[
                        (0,0),\quad (1/3,2/3),\quad (2/3,1/3).
\]
La parte fija de \(g^2\) fuera de \(R\) es el espacio
\(\Phi_1+\Phi_2\); llamemos \(E\) a su proyector. Para ambos
signos \(w=\pm1/2\), el certificado comprueba que todo vector
de \(\Gamma\cap\ker E\) proyecta a **clase cero** de \(R^*/R\).
Por tanto el rótulo de la clase queda determinado por el
momento proyectado al complemento.

Hay que fijar un origen para el rótulo en el sector
\(g^{-2}\), pues es una fibra afín. Después del cambio de
Cartan, \(g^2\) es linealmente identidad en \(R\) y no
cambia su acción en \(K\). Los momentos del sector están en
un traslado de \(E'\Gamma\), donde \(E'\) proyecta a
\(R_\mathbb R\oplus\operatorname{im}E\); es la red dual
de los vectores fijos, como en
[el censo de las fibras](MIXED-SIX-A24-ONE-CYCLE-DISCS.md).
Para comparar dos estados, sustraemos el desplazamiento
común \(-2b/3\) en \(R\), que es lo mismo que rotular las
clases por \(p_0=p+2b/3\).
Usamos como ancla uno de los momentos \(g^{-2}\) de grado
cero y componente de signo cero, ya conocido en el censo.
Su parte en \(K\) es fija bajo \(g\) y se conserva al
conjugar por el grupo de corrientes de \(R\).
En \(R\), \(g\) manda \([p_0]\) a \(-[p_0]\)
(la reflexión conserva \(b\)). Como para un mismo
momento de \(K\) hay una sola clase posible, el ancla
es necesariamente de clase cero. No hay que adivinar
una fase del estado ancla.

El código resta el ancla, resuelve el momento restante
en \(E\Gamma\) por Smith y lee su clase en \(R^*/R\).
Imponiendo las líneas de signo canónicas se obtienen:

| Línea de signo | \(w=+1/2\) | \(w=-1/2\) |
| --- | --- | --- |
| Norma 6 | Clase no trivial | Clase no trivial |
| Norma 12 | **Clase cero** | Clase no trivial |

Los pares de orientaciones de signo dan la misma
distinción trivial/no trivial. En la tabla de §2, imponer
la clase de \(p_0\) deja únicamente:

| Grado \(d_Q\) | Clase cero | Clases no triviales |
| ---: | --- | --- |
| 0 | \(2/3\) | \(-1/3\) |
| \(1/3\) | \(-4/3\) | \(2/3\) |

En particular, en el representante de la **segunda**
familia (\(\Phi_2\) de norma 12) con \(w=+1/2\),
poner los cuantos de \(Q\) y \(A\) **ambos en \(\Phi_6\)**
obliga a elegir \(q_Q=-4/3\); por neutralidad, \(q_A=+1/2\).
Es exactamente el cero del oscilador del §3. La otra
combinación neutral de ese reparto no existe allí porque
exige una clase de pegado no trivial. Así se anula el
**reparto entero** en ese punto, no sólo una de sus
combinaciones de carga. Para el Yukawa completo aún
quedan dos repartos no excluidos en ese punto:
\((d_Q,d_A)=(1/3,0)\) y \((0,1/2)\). En los otros
tres casos de la tabla quedan tres. Falta resolver
sus proyecciones y las contracciones complementarias.
