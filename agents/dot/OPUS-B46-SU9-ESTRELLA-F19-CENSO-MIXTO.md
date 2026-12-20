# B46 SU9: censo de los pares C+A no cruzados de W18

#690 · pin físico `8a7f6b8`. En el
[primer par mixto](OPUS-B46-SU9-ESTRELLA-F19-MIXTO-CA.md)
se calculó la contribución con los dos ordinarios y
la forma interna integrados. Aquí se extiende el
mismo regulador y se comprueba por separado la
reconstrucción de los demás pares no cruzados.
No se integra el exterior ni se suman regiones.

## Procedimiento uniforme

Los ordinarios C son \(3,7,11,15\), los A son \(16,17\).
En este censo se dejan fuera los cruzados
\((3,17),(7,16)\), de suelo izquierdo distinto.
Las dos piernas Ramond físicas \(11,15\) conservan
su picture en todos los cálculos adaptativos.

Para cada uno de los seis pares, y para cada
subcorte no trivial del soporte, se calculan los
pisos quirales con aritmética exacta. La fracción
de monodromía y la adaptación del picture se
aplican antes de extraer el polinomio. Se quitan
los factores rama-rama y rama-C a potencia
\(-5/6\), y rama-A a potencia \(-1/2\); no hay
polo C–A. Cada numerador es homogéneo de grado
tres; en ordinarios los grados izquierdos son
\(d_C\le 2,d_A\le 1,d_C+d_A\le2\), y los
derechos \(d_C\le1,d_A=0\). El algoritmo reduce
estas posibilidades por todos los órdenes de
anulación en subcolisiones.

El momento C de segundo grado se reduce a su
matriz de Gram y el primer momento A se da por
los períodos de Legendre. Los radios circulares
se toman independientemente. Las restas de
armónico líder a radio grande y las cotas de
subcolisión positiva justifican el plegado en
el collar de diámetro de las ramas. Las
afirmaciones de no anulación se refieren a esta
contribución local, con el exterior fijo.

## Una desigualdad exacta entre momentos mixtos

En las coordenadas del primer par mixto, escribamos
\(P=2K_0+K_1-K_2\). Tanto \(K_0/G\) como \(P/G\)
son contracciones lineales en la matriz de Gram C.
Denotemos por \(Q\) y \(R\) sus matrices hermíticas
de coeficientes. El cálculo anterior da
\(Q>0\) fuera de formas aisladas, y \(R\ge0\)
de rango uno. El nuevo cálculo simbólico da
\[
\mathrm{tr}(Q^{-1}R)=4.
\]
Luego \(Q^{-1/2}RQ^{-1/2}\) tiene autovalores 0 y 4.
La matriz \(4Q-R\) es semidefinida no nula.
Puesto que la propia matriz de Gram C es definida
positiva, **\(0<P<4K_0\)** en el interior regular.
Integrando el peso común obtenemos
\[
-2I_0<\int_D(K_1-K_2)W<2I_0,\qquad I_0=\int_D K_0W>0.
\]
Esto da otro criterio de no anulación en la proyección
de dos momentos, incluso cuando las dos coordenadas
complejas son proporcionales: basta que el coeficiente
de \(I_0\) tenga módulo al menos dos veces el del otro,
y que no sean ambos cero.

## Comprobación de simetrías antes de integrar

En los seis casos el mínimo combinado de subcorte
propio es \(7/3\). Se obtienen tres dimensiones
izquierdas y cuatro derechas por caso. El espacio
derecho coincide literalmente para los seis. En
izquierda hay cuatro espacios: uno para cada par
escalar, uno común para \((11,16),(15,16)\), y uno
común para \((11,17),(15,17)\).

La permutación de ramas \(0\leftrightarrow5\),
acompañada de \(3\mapsto7\), \(16\mapsto17\),
conserva **todos** los pisos de subcorte entre
los dos pares escalares. Recentrando las ramas
con \((x,y,a,b)\mapsto(x-y,-y,a-y,b-y)\),
las uniones de ambas bases tienen rangos 3 y 4,
respectivamente. Ello no identifica los bloques
exteriores: las sumas quirales se recalculan con
la asignación física de marcas original.

Aplicando el plegado y luego la reflexión a cada
espacio, las doce contracciones de cada caso
generan exactamente el mismo espacio formal de
cuatro densidades \(K_0,K_1,K_2,K_3\) del primer
par. Esta igualdad se verifica como igualdad de
polinomios en los momentos C, G y M, con la fila
C de segundo grado ya reducida.

## El plano derecho vale para cualquier exterior regular

La relación derecha puede comprobarse antes de fijar
las marcas exteriores. Se enumeran las asignaciones
locales del nivel exacto y se agrupan por la suma de
momento/PCO y por la firma cruzada. Esta firma registra
el exponente y el signo del factor entre el bloque
colapsado y cada opción de cada marca exterior. Se
cuentan los complementos con las cargas totales
exactas y se descartan las opciones sin complemento.
En cada uno de los seis pares hay un único grupo:
21 asignaciones locales con 7 776 complementos
exteriores por asignación. Así, al nivel líder,
toda la dependencia exterior derecha multiplica
a **un solo polinomio local**.

La suma exacta de las 21 opciones, quitadas las
potencias universales, está en el plano
\[
r_2=-r_0,\qquad r_3=r_0-r_1 .
\]
Equivalentemente los perfiles derechos se generan por
\(x^2y-a(x^2-xy+y^2)\) y \(xy(y-x)\).
La fase y escala del multiplicador exterior pueden
variar: no se identifican sus partes real e imaginaria
entre exteriores. Tampoco se prueba que ese
multiplicador no se anule para alguna configuración.
El plano basta para reducir la proyección a dos
momentos para cualquier exterior regular, no para
resolver el signo de su integral exterior.

## Resultado: ningún par no cruzado se anula en los testigos

Se reconstruyen los cinco pares restantes en dos
exteriores fijos, usando cuatro formas racionales
de rama y cuadrículas sobredeterminadas para los
ordinarios. Los motores Laurent y GMP calculan los
coeficientes en \(\mathbb Q\) y \(\mathbb Q(\sqrt{-3})\);
el nivel derecho contiene exactamente 163 296
asignaciones por soporte.

En los testigos, la base derecha común da
\(r_2=-r_0\) y \(r_1+r_3=r_0\) en las dos
coordenadas. Restringir la matriz formal a este
plano derecho suprime \(K_3\) y deja coeficientes
opuestos para \(K_1,K_2\), **para todo polinomio
izquierdo de las bases del censo**. Por tanto
sólo quedan los momentos reales
\(I_0,I_1=\int_D(K_1-K_2)W\). Como \(I_0>0\),
para excluir cero basta que las filas de las
dos coordenadas complejas sean independientes.
Aquí se divide cada fila por su primer coeficiente
proyectado, no nulo; los determinantes resultantes son:

| Par | Exterior 0, mod 1009 | Exterior 1, mod 1009 |
|---|---:|---:|
| (7,17) | 527 | 257 |
| (11,16) | 583 | 852 |
| (11,17) | 584 | 229 |
| (15,16) | 746 | 655 |
| (15,17) | 910 | 124 |

Junto con el [certificado anterior del par (3,16)](OPUS-B46-SU9-ESTRELLA-F19-MIXTO-CA.md),
los seis no cruzados son no nulos en ambos testigos.
La tabla no implica que la suma de las seis regiones
se mantenga no nula ni estima el exterior. Siguen
abiertos el emparejamiento de escalas separadas,
los otros tipos de soporte y W18 completo.

```sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_mixed_census.py
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_mixed_profiles.py
```
