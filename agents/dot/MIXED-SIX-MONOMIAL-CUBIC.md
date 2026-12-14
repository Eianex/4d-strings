# Orden 6: quince cúbicos protegidos entre veintitrés acciones marcadas

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** clasificación finita y cálculo exacto del anillo B,
sin torsión discreta. No es un cálculo BRST heterótico.

La [cota con fases](MIXED-SIX-MONOMIAL-DIMENSION.md) fija
nueve factores cúbicos y una pata \(r\) de tipo \((6)(2)(1)\).
La cuestión es si quedan, además, una pata quiral de orden
tres y otra de orden dos cuyo producto con \(r\) no sea cero.
La respuesta es sí en 15 de 23 levantamientos fieles
de esta familia; los otros ocho pierden la pata de orden tres
ya por sus cargas. Los números cuentan **acciones etiquetadas
módulo conjugación diagonal**, no teorías físicamente inequivalentes.

## 1. La acción puede ser fiel aunque la permutación no lo sea

Tomamos \(G=\langle t,A\rangle\times\langle z\rangle
\simeq S_3\times C_3\), con \(t^3=z^3=A^2=1\) y \(AtA=t^{-1}\).
Las marcas son \(B=tz\) y \(r=(BA)^{-1}\), de órdenes 3 y 6.
Usamos \(W=\sum_{i=0}^8 X_i^3\), \(\omega=e^{2\pi i/3}\),
\(J=\omega\mathbf 1\). El grupo del anillo es \(G\times\langle J\rangle\);
ninguna potencia central no trivial de \(z\) es escalar en la órbita de seis.
Sólo permitimos fases cúbicas que preservan \(W\), determinante uno y
producto de fases uno en cada ciclo de la pata marcada.

El recuento anterior de 9, 3 y 3 clases se refería a las
tres acciones con **permutación** fiel. Al permitir fases
no hay razón para exigir la fidelidad también a la permutación.
Enumeramos las uniones de acciones en cosets \(G/H\) de grado
total nueve, con permutaciones pares y tipo \((6)(2)(1)\)
para \(r\). Aparece una cuarta fila:

| Fila | Estabilizador de la órbita de seis | Resto | Núcleo de la permutación | Levantamientos fieles |
|---|---|---|---|---:|
| I | \(\langle tz\rangle\) | signo + fijo | trivial | 9 |
| II | \(\langle tz\rangle\) | triplete natural | trivial | 3 |
| III | \(\langle t\rangle\) | triplete natural | trivial | 3 |
| IV | \(\langle t\rangle\) | signo + fijo | \(\langle t\rangle\) | 8 |

El triplete natural tiene estabilizador \(\langle A,z\rangle\).
Cada levantamiento en una órbita se obtiene del carácter de su
estabilizador: si \(x\) y \(y\) son representantes y \(gx\) cae
en el coset de \(y\), la fase es el carácter de \(y^{-1}gx\).
Sea \(\lambda\in\mathbf Z/3\) el valor del carácter en el
generador del estabilizador de seis. En las filas de signo,
\(\sigma\) es el carácter de \(t\) en el estabilizador del par;
el de \(z\) es cero por \(r^2=z\), y las fases de las dos
coordenadas del par son opuestas. El fijo y el triplete tienen
carácter trivial por la condición sobre los ciclos de \(r\).
En IV, \(t\) deja de estar en el núcleo de la acción lineal
exactamente cuando \((\lambda,\sigma)\ne(0,0)\). Se excluye
esa pareja, no toda la fila.

## 2. Proyección y espectros

Para un elemento \(gJ^a\), cada ciclo deja una recta fija
si el producto de sus fases es uno. Si \(\omega^{v_j}\)
es la fase al llegar a \(j\), una base de esa recta
tiene componentes \(\omega^{\gamma_j}\), obtenidas
acumulando \(v_j\) a lo largo del ciclo. El centralizador
permuta estas rectas y aporta fases. Cada recta da una
variable de Jacobi de cuadrado cero. El proyector sobre
monomios de cada grado incluye el determinante de la
acción en el fijo (equivale al determinante inverso de
las normales en la convención del proyector de vectores).
En la acción sobre polinomios se invierten a la vez sus
fases y ese determinante: se obtiene el mismo rango.
La traza se computa exactamente en \(\mathbf Z[\omega]\),
con \(1+\omega+\omega^2=0\), y se divide por el tamaño
del centralizador. Las cargas se calculan con las dos edades
y el grado polinomial, como en la nota anterior.

| Fila | Parámetros | Número | Dimensiones de carga (1,1) en r, B, A | Rango del cúbico | \((h^{1,1},h^{2,1})\) B |
|---|---|---:|---|---:|---|
| I | \(\lambda=0,\ \sigma=0\) | 1 | (1, 11, 3) | 3 | (1, 49) |
| I | \(\lambda=0,\ \sigma\ne0\) | 2 | (1, 3, 3) | 2 | (1, 25) |
| I | \(\lambda\ne0\) | 6 | (1, 0, 3) | 0 | (4, 16) |
| II | \(\lambda=0\) | 1 | (1, 3, 3) | 2 | (1, 25) |
| II | \(\lambda\ne0\) | 2 | (1, 0, 3) | 0 | (4, 16) |
| III | \(\lambda=0\) | 1 | (1, 1, 3) | 1 | (3, 27) |
| III | \(\lambda\ne0\) | 2 | (1, 1, 3) | 1 | (3, 15) |
| IV | \(\lambda=0,\ \sigma\ne0\) | 2 | (1, 1, 3) | 1 | (3, 27) |
| IV | \(\lambda\ne0,\ \sigma=0\) | 2 | (1, 3, 3) | 2 | (1, 25) |
| IV | \(\lambda\ne0,\ \sigma\ne0\) | 4 | (1, 1, 3) | 1 | (3, 15) |

El rango es el de la matriz entre B y A fijando la única
pata r, en las clases con potencia de \(J\) cero. Los
números de Hodge son la escritura habitual de las dimensiones
del anillo B completo, \(h^{3-p,q}=\dim \mathcal B^{p,q}\);
por sí solos no identifican una geometría ni equivalencia de CFT.
El recuento completo incluye todas las potencias de \(J\).
No se afirma que todas las clases con otros levantamientos de
la pata de orden tres se agoten con esta marca.

## 3. Por qué el producto no desaparece

En \(\operatorname{Fix}(BA)\) hay tres rectas: la del seis,
la del par y la del fijo, con variables \(x,y,s\).
El residuo en la pareja de sectores inversos \(r,BA\) extrae
el coeficiente de \(xys\), con normalización no nula.
Los generadores de sector se multiplican siguiendo
[Basalaev–Ionov](https://arxiv.org/abs/2011.05937),
ecuación (22), proposiciones 13, 16, 17 y 22 y sección 6.
Si las codimensiones se suman, sólo queda el producto exterior
de normales: \(\operatorname{Fix}(g)\cap\operatorname{Fix}(h)
=\operatorname{Fix}(gh)\) por inclusión e igualdad de
dimensión, y el producto es múltiplo no nulo del nuevo generador.
El cuadrado del generador de una transposición pura
\((i\ j)\) da \(-3(X_i+X_j)\) en el sector identidad.
Trabajamos hasta una constante no nula por bloque.

- **Órbita de seis, I y II:** \(B\) tiene un solo ciclo
  de tres. Los tres intercambios de \(A\) añaden un sitio
  cada vez, por lo que todas las uniones son transversales.
- **Órbita de seis, III y IV:** \(B\) permuta dos tripletes
  y \(A\) intercambia los pares \((0\ 3),(1\ 4),(2\ 5)\).
  En ese orden las permutaciones unen, separan y vuelven a
  unir. Si \(\lambda=0\), al separar se obtienen dos
  ciclos especiales, cada cual con una recta fija. Invirtiendo
  el paso de separación y asociando el producto, se usa el
  cuadrado del intercambio \((1\ 4)\), es decir,
  \(X_1+X_4\), que al volver a unir da \(2x\).
  Si \(\lambda\ne0\), los ciclos separados llevan productos
  de fase opuestos, no unitarios: el fijo en el bloque pasa
  por dimensiones 1, 0, 1. El paso de 1 a 0 suma
  codimensiones y no aporta polinomio. Se escribe el generador
  del intermedio de fijo cero como producto transversal del
  ciclo final por el último intercambio; su cuadrado produce
  \(X_2+X_5\). Restringido al ciclo final da un múltiplo
  no nulo de \(x\) porque \(1+\omega^j\ne0\) para todo \(j\).
- **Espectadores con signo, I y IV:** con \(\sigma=0\)
  sólo actúa el intercambio de \(A\), sin factor polinomial.
  Si \(\sigma\ne0\), en el par \(B\) es diagonal sin fijo.
  Se factoriza su generador como producto transversal del
  intercambio con fases \(BA\) por el intercambio puro \(A\).
  Asociar con el segundo \(A\) introduce \(X_6+X_7\),
  que en \(\operatorname{Fix}(BA)\) es un múltiplo no nulo de
  \(y\), pues las componentes del fijo difieren sólo por
  una fase cúbica.
- **Triplete natural, II y III:** con los índices de la
  prueba, \(B=(6\ 7\ 8)\) y \(A=(7\ 8)\) en el
  triplete. Se escribe \(B=(6\ 7)(7\ 8)\); el
  cuadrado del intercambio aporta \(X_7+X_8\), que restringe
  a \(y+s\). Diferentes representantes del polinomio de B
  en ese triplete difieren por diferencias de coordenadas:
  una vez restringidas, \(y-s\) queda aniquilado por
  \(y+s\) en el anillo de cuadrados cero. En los otros
  bloques, o son uniones de rectas, o el factor \(x\)
  o \(y\) ya mata cualquier ambigüedad en la recta
  correspondiente que se añadió en el producto.

La prueba proyecta los monomios de B y A con **sus fases**,
restringe al fijo y multiplica por esos factores antes de
extraer \(xys\). Comprueba los rangos exactos de la tabla
en \(\mathbf Q(\omega)\). Las seis ternas ordenadas de
sectores de las clases marcadas que dan identidad forman
una única órbita de conjugación simultánea. El producto y la
traza son equivariantes: para las inserciones proyectadas las
contribuciones son iguales, no una suma de signos arbitrarios.
No se ha fijado la normalización física del acoplamiento.

**Prueba reproducible:** `PYTHONPATH=tests python -m unittest
test_mixed_six_monomial_cubic` (4 pruebas, sin aproximación).
El cúbico protegido no prueba que las tres patas sean
vértices heteróticos con las tres ocupaciones fraccionarias,
ni que exista una descripción intrínsecamente cuatridimensional.
El siguiente filtro es el levantamiento al espectro físico:
en particular, verificar la proyección izquierda y distinguir
un estado fundamental torcido de un oscilador realmente ocupado.
