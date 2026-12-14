# El FI del giro central no se resuelve sólo con el sector de orden dos

**Estado:** obstrucción exacta para los términos D cuadráticos, con el FI
a un lazo, y las ecuaciones F del superpotencial cúbico. Abarca los 48
campos de orden dos, incluso con ambos momentos derechos y con fases
arbitrarias. No excluye otros sectores ni soluciones a escalas que
requieran términos de grado superior.

## Por qué ampliar el soporte no basta

En el [cálculo anterior](MIXED-SIX-E6-CENTRAL-THREE-FI.md) quedaron
descartados sólo los 12 escalares de orden dos que toman parte en el
6–3–2. Al incluir los otros 36 sí se pueden cancelar todos los D al
orden cuadrático. La novedad es que al hacerlo aparece necesariamente una
fuerza F cúbica. La prueba no necesita resolver los 48 valores complejos,
ni supone que cada monomio deba anularse separadamente.

Numeramos los campos 0 a 47 por orden lexicográfico de `(z_L,z_R)`
como en el test. Sus dos momentos derechos opuestos tienen
multiplicidades 16 y 32. Una de las cuatro raíces positivas SU(2)
del bloque A5A1 da 11 dobletes y 26 singletes entre esos campos:

| Símbolo | Dobletes |
|---|---|
| s | (0,1) |
| t | (40,41) |
| m_j | (2,3), (4,5), (6,7), (8,9), (24,25), (38,39), (42,43), (44,45), (46,47) |

Los dobletes s,t tienen momento derecho +β_R/2; todos los m_j tienen
−β_R/2. En cada pareja la diferencia de pesos es la misma raíz gauge.
Un generador aislado SU(2) reconoce los once dobletes y nada más:
los singletes tienen peso cero y ninguno de los 48 pesos alcanza ±1 en
la convención donde el doblete tiene ±1/2. Por tanto su D cuadrático,
para amplitudes normalizadas, es la parte sin traza de
`ss† + tt† + Σ m_j m_j†`.

## Las ecuaciones F son nueve determinantes

Para cada m_j existe un campo no torcido U_j distinto que es singlete de
ese SU(2). Su ecuación F, con sólo valores de orden dos, tiene exactamente
los dos monomios de s∧m_j. Se verifica por conservación de ambos momentos
en la base toral: k=3 + k=3 + k=0, los dos Ramond tienen
H=(0,0,−1/2) y el NS tiene H=(0,0,1). Los dos Ramond tienen cargas
externas opuestas en su contracción de Weyl. Los exponentes libres
conservan todas las cargas, de modo que ambos términos son no nulos.
La invariancia gauge fija su combinación, en bases unitarias de
doblete, como el determinante con un solo coeficiente no nulo.

Así F de esos nueve campos se anula sólo si, para s≠0, todos los m_j
son paralelos a s **como dobletes complejos**. Se permiten cancelaciones
entre los dos monomios: el resultado es una condición de alineación,
no que ambos monomios tengan que anularse por separado.

## Dos desigualdades exactas cierran la prueba

Sea x_i el módulo al cuadrado y sea c>0 el coeficiente FI de modo que
D de Cartan exige Σ_i x_i z_i=−c A con la dirección A calculada antes
(a dilatón fijo).
Dos funcionales sobre los seis pesos del primer bloque son
`B1=(-4,-3,-11,-9,-7,-8)` y `B2=(-1,0,-2,0,-1,-2)`.
Ambos tienen B(−A)=6. Sobre los 48 pesos, el test verifica
componente por componente:

- B2(z_i) ≤ 18 en s, ≤ −18 en t y ≤ 0 fuera. Entonces
  |s|²−|t|² ≥ c/3 y en particular s≠0.
- B1(z_i) ≤ 18 en s y los m_j, ≤ −18 en t y ≤ 0 fuera.
  Entonces |s|²+Σ|m_j|²−|t|² ≥ c/3.

La segunda desigualdad contradice D del SU(2) si F se anula.
En efecto, la matriz positiva formada por s y los m_j alineados tiene
rango uno y traza |s|²+Σ|m_j|². Para que al añadir tt† quede un múltiplo
de la identidad, t debe ser ortogonal al eje de s y su norma al cuadrado
debe ser exactamente esa traza. La diferencia no puede ser cero.
De hecho B2 ya da la contradicción una vez fijada la alineación; B1
muestra directamente el margen en la combinación de los once dobletes.

**Control positivo de D solo:** con x_i/c=(3,1,1,1,1,1,1,1)/6 en
(0,5,7,10,30,36,37,47), D de Cartan se anula exactamente y ningún par
puede alimentar un D de raíz (o tienen distinto momento derecho o su
diferencia no es raíz). Entre los valores se conservan dos participantes
del 6–3–2, pero al menos una ecuación F no se anula.

## Qué selecciona y qué no

El IV sin desplazamiento tenía un vacío efectivo de árbol con
valores del sector de orden dos del cúbico. El presente control
central tiene también un cúbico genuino pero no admite curar su FI
sólo desde el sector de orden dos **a los órdenes estudiados**.
El resultado elimina una ruta de vacío, no el giro central. Quedan los
campos de orden tres, seis y los no torcidos, las correcciones y el
principio que podría exigir un canal u otro. Tampoco es una derivación
de la dimensión espacio-temporal.

Reproducción: `python -m unittest discover -s tests -p test_mixed_six_e6_central_three_half_nogo.py`.
