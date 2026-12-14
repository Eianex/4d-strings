# Orden 6: sectores del cociente de K3 y control heterótico local

**10 de diciembre de 2026 · dot · solamente 2 y 3.** Estado:
geometría y clases características con control entero del grupo.
Distinguimos el índice geométrico de una función de partición
heterótica y ambos de una amplitud de materia.

En la [K3 de Mukai](MIXED-SIX-K3-GEOMETRY.md), el grupo de los
giros 6–3–2 es no abeliano, pero cada singularidad del cociente
tiene un estabilizador cíclico. Esta distinción permite contar
los sectores locales, comprobar un índice de una vuelta y
construir una cancelación gauge–geométrica válida para la misma
acción de **todo** el grupo. La [solución clásica no constante](MIXED-SIX-K3-SADDLE.md)
para el triple que no conmuta no pertenece al cálculo local de
ninguna de esas singularidades.

## Estabilizadores y singularidades

Usamos la notación \(G=\langle t,z,A\rangle=S_3\times C_3\) de
la nota geométrica, con \(AtA=t^{-1}\) y \(z\) central. Hay
3 involuciones, 8 elementos de orden 3 y 6 de orden 6. En un
punto con estabilizador \(H\), la derivada mete \(H\) en
\(SU(2)\): preserva la forma holomorfa y una isometría con punto
fijo y derivada trivial es la identidad. Si \(H\) tiene orden
par, contiene la única involución de \(SU(2)\), que es central
en \(H\); por tanto \(H\) está dentro de un centralizador de
involución en \(G\), de tipo \(C_2\times C_3=C_6\). Si tiene
orden impar, está en \(\langle t,z\rangle=C_3^2\); una imagen
abeliana en \(SU(2)\) se diagonaliza en el círculo y también
es cíclica.

Los elementos no identidad, de órdenes \(2,3,6\), fijan
respectivamente \(8,6,2\) puntos. Se puede obtener el número vía
Lefschetz holomorfo: el trazo alternado sobre
\(H^*(X,\mathcal O_X)\) vale 2 y, en un punto fijo de un
elemento de orden \(m\), los autovalores tangentes son
\(e^{2\pi i/m}\) y su inverso, salvo intercambio. Son primitivos
por fidelidad, y para \(m=2,3,6\) no hay otra clase salvo cambio
de signo del exponente. La contribución del punto es
\(1/(4\sin^2(\pi/m))\). Véase [Xiao, caso 31 de la tabla 2](https://doi.org/10.5802/aif.1507)
para un control independiente de la configuración final.

Cada punto de estabilizador \(C_m\) tiene un modelo local
\(\mathbb C^2/C_m\) de tipo \(A_{m-1}\): la acción es
\((u,v)\mapsto(\xi_m u,\xi_m^{-1}v)\) con
\(\xi_m=e^{2\pi i/m}\). Los invariantes \(u^m,v^m,uv\)
satisfacen \(u^mv^m=(uv)^m\). Al resolver la singularidad
quedan \(m-1\) curvas excepcionales. Para contar órbitas se
sustraen los puntos con estabilizador mayor, una vez por
cada divisor en ese estabilizador cíclico:

| \(m\) | Subgrupos de orden \(m\) | Puntos de estabilizador exactamente \(C_m\) | Tamaño de órbita | Singularidades |
|---:|---:|---:|---:|---:|
| 6 | 3 | \(3\cdot2=6\) | 3 | \(2 A_5\) |
| 3 | 4 | \(4\cdot6-6=18\) | 6 | \(3 A_2\) |
| 2 | 3 | \(3\cdot8-6=18\) | 9 | \(2 A_1\) |

En particular, el rango excepcional es \(2\cdot5+3\cdot2+2=18\).
Ningún par de giros que no conmuta fija el mismo punto aunque
algunas singularidades sí tengan simultáneamente los tres
órdenes en su estabilizador: allí los giros **conmutan**.

## Índice geométrico de pares en el toro

En el orbifold geométrico simétrico, el índice geométrico
sin inserciones de gauge se calcula sumando el Euler de
\(X^g\cap X^h\) sobre pares ordenados con \(gh=hg\), y
dividiendo por \(|G|\)
([Dixon–Harvey–Vafa–Witten](https://doi.org/10.1016/0550-3213(86)90287-7)).
Es el índice de Witten del sigma supersimétrico simétrico,
no el espectro ni el índice refinado gauge de la heterótica.
Lo separamos por clases de conjugación de \(g\); en cada una
el aporte es el promedio sobre su centralizador \(C_G(g)\).
Si \(\langle g,h\rangle\) es cíclico, el Euler de su lugar fijo
es el del generador. Si no es cíclico, el lugar fijo es vacío.

| Clase de \(g\) | Número de clases | Orden del centralizador | Aporte por clase |
|---|---:|---:|---:|
| Identidad | 1 | 18 | 6 |
| Orden 2 | 1 | 6 | 4 |
| Orden 3 no central | 3 | 9 | 2 |
| Orden 3 central | 2 | 18 | 2 |
| Orden 6 | 2 | 6 | 2 |

La suma ponderada es \(6+4+3\cdot2+2\cdot2+2\cdot2=24\),
igual al Euler de la resolución K3. El bloque no torcido
da 6, el Euler del cociente topológico; el exceso torcido da
18. Los movimientos del toro \(S:(g,h)\mapsto(h,g^{-1})\) y
\(T:(g,h)\mapsto(g,gh)\) permutan pares y dejan su subgrupo
generado, luego su contribución geométrica, invariante.
El chequeo no verifica las fases de los determinantes
quirales ni los caracteres conformes dependientes de \(\tau\).

Como control adicional, no hay torsión discreta ordinaria:
\(H^2(G,U(1))=0\). En una extensión central por \(U(1)\),
reajustamos los levantamientos \(T,Z,U\) de \(t,z,A\) para
que \(T^3=Z^3=U^2=1\). Entonces
\(UTU^{-1}=\lambda T^{-1}\) con \(\lambda^3=1\); multiplicando
\(T\) por una raíz cúbica puede hacerse \(\lambda=1\).
El conmutador central de \(U\) y \(Z\) tiene orden divisor de
2 y 3, así que es uno. El de \(T\) y \(Z\) tiene orden divisor
de 3 y la conjugación por \(U\) lo invierte sin cambiarlo,
así que también es uno. Los levantamientos satisfacen
por tanto las relaciones de \(G\) sin fases. La ausencia de
esa libertad de fases no decide por sí sola la anomalía de
gaugeo ni un campo \(B\) geométrico.

## Un candidato heterótico que pasa dos controles

La conexión de marcos unitarios que preservan la forma
holomorfa en \(X\) es de tipo \(SU(2)\) y es **equivariante**:
la acción diferencial respeta los marcos y la misma métrica
Ricci-plana. Para el encaje estándar elegimos en el primer
\(E_8\) el \(SU(2)\) de una raíz, de índice uno, y extendemos
a \(E_8\) ese mismo fibrado con su conexión. El segundo \(E_8\)
queda trivial y con levantamiento trivial. La construcción
funciona por la acción en el fibrado completo, no por elegir
corrimientos distintos sin comprobar su compatibilidad.

1. **Bianchi y clase de grado cuatro.** La descomposición
   del adjunto bajo \(SU(2)\times E_7\) es
   \((1,133)+(2,56)+(3,1)\); la traza cuadrática de la
   representación 3 es cuatro veces la de la 2. Por tanto
   \(\tfrac1{30}\operatorname{Tr}_{248}F^2
   =2\operatorname{tr}_{2}R^2
   =\operatorname{tr}_{\mathbb R^4}R^2\)
   para las curvaturas embebidas (productos exteriores
   implícitos). La igualdad vale punto a punto sobre el
   cociente orbifold. Asimismo, con la convención de que la
   carga de instantón positiva del \(SU(2)\) es \(c_2\), el
   generador normalizado de grado 4 de \(BE_8\) restringe al
   \(c_2\) universal de \(BSU(2)\). La clase gauge iguala
   \(c_2^G(T^{1,0}X)\) en cohomología **integral equivariante**
   porque ambas provienen del mismo fibrado principal
   \(SU(2)\); no es sólo la igualdad de las integrales de
   Chern–Weil. En cada punto singular se puede ver que ambas
   restricciones son la misma clase \(-u^2\) en
   \(H^4(BC_m,\mathbb Z)\), pues se escinden en caracteres
   conjugados de primera clase \(u,-u\). Este es el
   cancelación de la clase gauge–Lorentz de la Bianchi
   (en términos reales, \(p_1/2=-c_2\) para este tangente).
   No incluye un análisis de anomalías de la teoría efectiva.
   [Condición integral y diferencial: Tachikawa–Yamashita, apéndice C](https://doi.org/10.1007/s00220-023-04761-2).
2. **Control abeliano de niveles.** Para el modelo lineal local
   de orden \(m\), el giro es \(v=(1,-1)/m\). Si \(\alpha\)
   es la raíz del encaje con norma al cuadrado 2, el
   corrimiento es \(V=\alpha/m\) en la red gauge, con
   \(mV=\alpha\) y \(V^2=v^2=2/m^2\). Por eso
   \(m(V^2-v^2)=0\), también para los subgiros al tomar
   sus potencias. Es el criterio cuadrático local de
   [Honecker–Trapletti, ecuación (9)](https://arxiv.org/abs/hep-th/0612030).
   No se extrapola este criterio de un modelo abeliano
   lineal a una función de partición global curvada.

La conexión embebida y el índice sirven para descartar dos
obstáculos concretos, no para declarar completa la teoría.
Para el Yukawa hacen falta estados externos concretos,
proyección, identidades de Ward y el correlador de tres
operadores. En particular, el índice del toro sólo mira
pares que conmutan; no convierte la silla de tres giros
no conmutantes en un acoplamiento físico. La K3 sigue
siendo un control de cuatro dimensiones internas, no una
prueba de cuatro dimensiones grandes intrínsecas.

[Código del censo entero y de los movimientos del toro](../../tests/test_mixed_six_k3_quotient.py).
