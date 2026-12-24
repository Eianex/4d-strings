# Giro Z6-I con dos bloques E₆ intercambiados, a niveles (2,1) y (1,2): ¿tres familias con N = 1, y dan las fuerzas?

> **Corrección del 24 de diciembre de 2026.** El «No» de este informe vale para lecturas dentro del Cartan de rango 14. En det 192 el rango es 22 y ahí hay tres modelos N = 1 con tres familias netas exactas a niveles (2, 2, 10/3), 26:1055, 26:1059 y 25:203, comprobados con código independiente (R6680 a R6682, [`local-det192-check.md`](local-det192-check.md)). La rama `local-index-audit` anuncia además casos en (2, 1) y (1, 2) con las 22 cargas; está en curso y sin integrar.

> **Nota de integración, 24 de diciembre de 2026.** El fallo de `Quotient` con p = 6 en las redes 35, 41, 43 y 45 ya está arreglado. `verify_z6i_levels.py` arranca en las cuatro (clase 1): diferencia cero entre motor e índice, sin taquiones y rango 22.

Tarea `z6i-levels`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `z6i-class` 0f86e1c9 (redes y clases de h)
y de `local-sixa-exchange` 20389f5b (regla del índice). Identificadores propuestos: R6450 a R6469.

## Criterio de aceptación (escrito y subido antes de calcular)

«Nivel» es el k de 1/α_a = k_a/α. «Neto» es copias menos anticopias. h es el desplazamiento que acompaña al giro.

**0. Conjunto.** Las 46 redes invariantes I′ de `e6_z6i_class.json` y todas sus clases de h (81 974), con el giro derecho
(1/6, 1/6, −1/3). No se rehace la lista. Color SU(3) y débil SU(2) son raíces sin romper del sector sin torcer o del
desplazamiento extra, con cargas en el Cartan de rango 14: raíces de norma 2 para nivel 1 y de norma 1 para nivel 2.
Si no cabe en tiempo, se recorre primero una clase de cada ocho (índice ≡ 0 mod 8 en el orden de `h_classes`) en todas
las redes, y el resultado se llama muestra.

**1. Álgebras.** Antes de recorrer h se da la lista de redes cuyas raíces contienen A2 de nivel k₃ perpendicular a A1 de
nivel k₂. Las demás quedan fuera por este argumento, no por el recorrido.

**2. Filtro sin hipercarga.** Un modelo pasa si algún par color × débil, uno por órbita del grupo de Weyl sin romper,
tiene de contenido neto exactamente 3 (3,2) y 6 (3̄,1), y nada más con color. Esto no supone ninguna hipercarga, así que
vale para todas, también con cargas fraccionarias en parejas. Es necesario para tres familias.

**3. Hipercarga.** En cada acierto: primero todos los F de I′ con F·h entero y F² = 4 (se deduce la condición en el
informe); después cualquier otra Y del Cartan con contenido neto exacto de tres familias, aunque haya cargas
fraccionarias en parejas, que se declaran como tales. Se da k_Y.

**4. Un acierto cuenta como modelo** si, además: el motor modular exacto da el mismo espectro que el índice, N = 1, cero
taquiones y Green–Schwarz exacto; se cuentan todos los bosones gauge (14 + cargados + neutros, en los doce sectores) y se
identifican los que sobren; y, si color o débil están dentro de un grupo mayor, los vevs de todos los escalares neutros
bajo el Modelo Estándar dejan solo SU(3) × SU(2) × U(1)_Y con carga. Si no, se cuenta aparte como «sin romper».

**5. Fuerzas.** Un lazo, espectro ligero real, una masa libre por tipo de extra entre 1 TeV y M_s, compañeras
supersimétricas con una masa libre por tipo entre 1 TeV y 10¹² GeV, umbrales de cuerda nulos. Datos en M_Z:
1/α₃ = 1/0,118; 1/α = 127,95; sen²θ = 0,2312. M_s = 5,27·10¹⁷ GeV · g_st, 1/α_st ≥ 1. El error es el mayor
|1/α_i(M_s) − k_i/α_st|.
- **Pasa** si el error es ≤ 0,5. **Cae** si es > 1,5. Entre medias: «depende de los umbrales», que es la tolerancia que
  les doy (1,0 en alguna 1/α; en S5c, la diferencia entre fuerzas es unas diez veces menor).
- Se da en dos versiones: A, solo lo anterior; C, con tripletes de color de carga normal ≥ 10¹⁶ GeV (protón) y cargas
  fraccionarias ≥ 10¹² GeV. El veredicto es el de A; superviviente limpio es el que pasa C.
- Dos métodos: programa lineal y caras del poliedro alcanzable.

**6. Vacío.** Solo se enuncia la primera pregunta para los supervivientes. No se resuelve ninguno.

**7. Resultado negativo.** Si ningún modelo pasa el filtro 2, se dice sobre qué conjunto y se contrasta el índice con el
motor exacto en una muestra de modelos a estos niveles. La paridad de Q se da como observación sobre el conjunto.

**Ampliación (24 de diciembre, escrita y subida antes de calcularla).** Tras ver la muestra de una clase de cada cuatro
(ningún acierto), añado los otros proveedores de estos niveles que tiene la clase: la diagonal de dos factores de nivel 1.
- (1,2)′: color SU(3)₁ y débil = diagonal de SU(2)₁ × SU(2)₁.
- (2,1)′: color = diagonal de SU(3)₁ × SU(3)₁ y débil SU(2)₁.
El filtro 2 es el mismo, sobre las cargas de la diagonal. Un acierto necesita además un escalar sin masa bifundamental,
neutro bajo el Modelo Estándar, que rompa a la diagonal (punto 4). El resto del criterio no cambia.

---

# Resultados

## Respuesta

**No.** En las 46 redes y las 81 974 clases de h de `z6i-class` no hay ningún modelo con tres familias netas a niveles
(2,1) ni (1,2), con los proveedores de color y débil y el alcance que se detallan en «Límites». El resultado sale en dos pasos:

1. Con color y débil sobre **raíces** de esos niveles, ninguno de los 546 689 pares pasa el filtro 2. Esto no supone
   ninguna hipercarga.
2. Con color o débil como **diagonal** de dos factores de nivel 1, 9 892 pares sí pasan el filtro 2, pero ninguno acaba
   en tres familias: en 5 972 falta el escalar sin masa que uniría las dos mitades, y los demás (166 espectros distintos)
   no admiten ninguna hipercarga con k_Y ≤ 26/3, aunque se permitan cargas fraccionarias en parejas.

Ningún modelo llega al punto 5, así que **no hay cálculo de fuerzas** y no se plantea ninguna pregunta de vacío.

## 1. Qué álgebras dan estos niveles (*calculado*, sin recorrer h)

Una raíz de norma 2 es de nivel 1; una de norma 1, de nivel 2. Las raíces sin romper de cualquier h son un subconjunto
de las de h = 0, así que basta mirar 46 sistemas de raíces.

| Niveles (color, débil) | Redes que lo permiten | Quedan fuera |
|---|---|---|
| (2,1) | 43 de 46 | 42, 43 y 45 |
| (1,2) | 45 de 46 | 22 |

- Color de nivel 2: de A, D o E enteros de nivel 2, o de las raíces cortas de F4 o C_n.
- Débil de nivel 1: de factores de nivel 1 o de las raíces largas de F4, B_n o C_n.
- La tabla por red está en `data/e6_z6i_levels.json`.

**El rango de las redes de det 192 es 22, no 14.** El giro lleva 16 raíces a su opuesta en cada una de esas 21 redes, y
ninguna en las 25 de det 768. Son 8 parejas ±x, perpendiculares entre sí; cada una deja un bosón gauge sin carga en el
Cartan de rango 14, y h no lo afecta. El motor exacto cuenta 22 neutros en los tres modelos de det 192 probados y 14 en
los tres de det 768. Por eso, en det 192, varias raíces «de nivel 2» tienen más de un bosón: parecen diagonales de un
grupo mayor. El índice sigue siendo correcto con las 14 cargas, pero no ve las otras 8.

## 2. Hipercargas admisibles (*deducido*)

Sean a, b corraíces de color (norma 2k₃) y w la de débil (norma 2k₂). Se define F = Y + (2a + b)/3 + w/2.

- Las cargas eléctricas de los estados sin color son enteras en todos los niveles de masa si y solo si F ∈ I′ y F·h ∈ ℤ.
- F·a = k₃, F·b = 0, F·w = k₂, y **F² = k_Y/2 + 2k₃/3 + k₂/2**. I′ es par, luego F² es par.
- Un e^c sin masa pide k_Y ≥ 1.

| Niveles | F² = 2 | F² = 4 | F² = 6 |
|---|---|---|---|
| (2,1) | k_Y = 1/3, imposible | **13/3** | 25/3 |
| (1,2) | k_Y = 2/3, imposible | **14/3** | 26/3 |

La condición F² = 4 se mantiene como valor mínimo, con otro k_Y. Si se admiten cargas fraccionarias, F no tiene que
estar en I′ y solo queda exigir tres familias netas.

## 3. Recorrido completo (*calculado por código*)

Identidad de Green–Schwarz comprobada en todos los modelos con algún par.

| Proveedor | det | Modelos | Pares | Aciertos del filtro 2 |
|---|---|---|---|---|
| (2,1), raíces | 768 | 25 718 | 140 826 | 0 |
| (2,1), raíces | 192 | 21 142 | 123 219 | 0 |
| (1,2), raíces | 768 | 12 777 | 72 009 | 0 |
| (1,2), raíces | 192 | 37 571 | 210 635 | 0 |
| (2,1), color diagonal | 768 | 282 | 2 568 | 0 |
| (2,1), color diagonal | 192 | 4 912 | 55 519 | 12 |
| (1,2), débil diagonal | 768 | 3 424 | 14 293 | 32 |
| (1,2), débil diagonal | 192 | 24 543 | 208 900 | 9 848 |

**Por qué fallan las raíces.** Es una regularidad observada en todo el conjunto, no demostrada:
- En (2,1), los 124 326 contenidos netos con color no nulos llevan sextetes netos. El más común es un sextete y siete
  antitripletes.
- En (1,2), los 23 260 no nulos llevan (3,3) o (3̄,3) netos, es decir, tripletes de color que son tripletes débiles.

**Paridad de Q.** El número neto de dobletes de quarks **no es siempre par** a estos niveles. En raíces de det 768
aparecen 1, 3, 5 y 9 en (2,1), y 1 y 3 en (1,2). En raíces de det 192 aparece 3 en (2,1) (214 pares) y todos son
pares en (1,2). No doy el porqué: es de la tarea de paridad.

## 4. Hipercarga de los 9 892 aciertos diagonales (*calculado, dos métodos*)

Están en 2 220 modelos. El nivel solo existe si un escalar rompe las dos mitades a su diagonal.

| Grupo | Pares |
|---|---|
| Sin escalar sin masa que una las dos mitades | 5 972 |
| Espectro repetido | 3 754 |
| Espectros distintos con escalar, buscados | 166 |
| De ellos, con tres familias netas | **0** |

- **Método 1:** búsqueda completa en todas las direcciones Y del Cartan que dejan neutro al escalar, con k_Y ≤ 26/3.
  Ninguna de las 166 búsquedas quedó a medias.
- **Método 2:** mínimos cuadrados sobre sumas de potencias de las cargas netas, 40 arranques. El menor residuo es 0,818;
  haría falta 0.
- **Control positivo:** en 18 modelos (2,2) con tres familias conocidas, ambos métodos encuentran la hipercarga en los 18.
  El control se cortó ahí por tiempo.
- Obstáculo típico: los seis antitripletes netos tienen la misma carga y no se separan en tres u^c y tres d^c.

## 5. Motor exacto frente a índice (*calculado*)

| Red / clase | det | Diferencias | Taquiones | Bosones cargados + neutros |
|---|---|---|---|---|
| 23 / 176 | 768 | 0 | 0 | 42 + 14 |
| 3 / 63 | 768 | 0 | 0 | 50 + 14 |
| 5 / 161 | 768 | 0 | 0 | 82 + 14 |
| 26 / 600 | 192 | 0 | 0 | 50 + 22 |
| 31 / 105 | 192 | 0 | 0 | 50 + 22 |
| 30 / 40 | 192 | 0 | 0 | 84 + 22 |

Todos tienen N = 1 y Green–Schwarz exacto. Todos los vectores están en el sector sin torcer: no hay ninguno en el
desplazamiento extra ni en θ³. En los tres de det 768 coincide además el recuento hamiltoniano. Ese recuento no está
preparado para det 192, así que allí no se aplica.

## Límites

- El conjunto son las 46 redes de `z6i-class`. No incluye otras clases, ni las redes de rango 12 de `quotient-three`.
- Solo Cartan de rango 14. En det 192 faltan las 8 direcciones extra: color, débil, hipercarga o h que las usen **no
  están cubiertos**. El «no» es más débil ahí.
- Solo raíces y diagonales de dos factores iguales de nivel 1. No se han mirado otras inmersiones de índice 2 ni
  mezclas que cambien los dos niveles a la vez.
- Hipercarga hasta k_Y = 26/3, solo en los 166 espectros con escalar. En los 5 972 sin él no se ha buscado, porque esos
  niveles no se alcanzan con un vev sin masa bifundamental. El escalar se juzga por sus cargas; no se ha probado que su
  vev sea plano.
- Motor exacto en seis modelos, no en los 2 220. En las redes 35, 41, 43 y 45 no arranca: `Quotient` de
  `e6_z6i_models.py` no trata el caso p = 6 sin entrada invertible.
- Memoria: el tope era 300 MB. Los recorridos usaron hasta 289; la búsqueda de hipercarga llegó a 359 y el motor a 318.

## Propuestas para el registro (sin registrar)

- **R6450** (`numerical`): In the Z6-I class with exchanged E6 blocks (46 lattices), colour and weak roots of levels (2,1)
  occur in 43 root systems and of levels (1,2) in 45.
- **R6451** (`numerical`): No class of h of that set gives net 3(3,2)+6(3bar,1) without other net colour on roots of levels
  (2,1) or (1,2); every nonzero net coloured content has sextets, respectively colour triplets that are weak triplets.
- **R6452** (`numerical`): Diagonal suppliers of levels (2,1) and (1,2) give 9 892 such pairs; none has both a massless
  bifundamental scalar and a hypercharge with three net families and k_Y <= 26/3.
- **R6453** (`symbolic`): Integral charges at levels (k3,k2) require F^2 = k_Y/2 + 2k3/3 + k2/2 even; the least k_Y is 13/3
  at (2,1) and 14/3 at (1,2).
- **R6454** (`numerical`): The 21 lattices of determinant 192 of that class have gauge rank 22 in the invariant-shift models.

R6453 está deducido a mano y evaluado por `table`; si el registro exige un guion simbólico, falta escribirlo.
No encuentro contradicción con ningún identificador registrado. R6454 pone número a algo que
`z6i-class` ya advertía: que en det 192 el rango es mayor que 14 y esas direcciones no se recorrieron.

## Siguiente paso

Rehacer las 21 redes de det 192 con el Cartan completo de rango 22 y repetir el filtro 2. Es el hueco mayor de este «no» y
no necesita ningún vacío. Antes hay que arreglar `Quotient` para p = 6.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts` y, como primer argumento, `e6_z6i_class.json`:
- `e6_z6i_levels.py` con `algebras`, `reversed` y `scan LOG s8 o0` … `s8 o7`.
- `e6_z6i_levels_y.py` con `table`, `search` y `moments`.
- `verify_z6i_levels.py CLASES LOG 23 26 3:63 5:161 31:105 30:40`.

Ejecutado: esos guiones y `ruff check` sobre ellos. No: pytest completo, Lean ni Actions.
