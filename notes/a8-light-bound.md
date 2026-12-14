# La carga bariónica de A₈³ y una cota para las masas pequeñas

Continuación del [equilibrio de veinte campos](a8-balance.md) y del
[cálculo de determinantes de #78](https://github.com/Eianex/4d-strings/issues/78).
El cálculo usa las 238 componentes de materia de helicidad positiva. Los
resultados de cargas y multiplicidades son racionales exactos. La interpretación
de las matrices como masas requiere las hipótesis de las secciones siguientes.

## Qué mide la simetría adicional

**Comprobado por código.** En el espacio de 22 corrientes se impone a X el
valor +1 en los tripletes de color, −1 en los antitripletes y cero en los
75 pesos neutros bajo el grupo visible. El sistema lineal tiene rango 22,
es compatible y fija X de manera única para esa normalización. Se resuelve
por separado para las dos elecciones de hipercarga. X conmuta con las raíces
de color y las dos raíces débiles. En el sector de quarks mide tres veces el
número bariónico. Fuera de él tiene cargas adicionales.

Sea w el peso débil en unidades donde un doblete tiene pesos +1 y −1.
Escribimos y = 6Y, seis veces la hipercarga. Entonces 6Q = 3w + y mide la
carga eléctrica en sextos de la carga del protón. En todo el espectro,
X y 6Q son congruentes módulo tres. Las 86 componentes sin color de carga
eléctrica entera tienen X = 0. En particular, los cinco pesos eléctricamente
neutros adicionales que aparecen al permitir ruptura débil tampoco rompen X.

Para los quarks, 6Q es congruente con cuatro veces la trialidad módulo seis.
La trialidad de un peso de color de etiquetas a, b es a + 2b módulo tres.
Se suma al formar productos. Por tanto **todo compuesto sin color construido
solo con estos quarks y sus conjugados tiene carga eléctrica entera**. No añade
una fila fraccionaria por mezcla directa. Un barión sí puede actuar como
inserción neutra de carga X = 3 y el antibarión aporta −3.

| Componentes | Suma de X w² / 2 | Suma de X y² |
|---|---:|---:|
| 18 coloreadas | 3 | −54 |
| 134 fraccionarias sin color | −3 | 54 |
| 86 restantes | 0 | 0 |

La primera suma cuenta cada doblete una vez, la segunda usa y en lugar de Y.
También se comprueban las sumas de X, X³, X²y y X a² / 2, nulas en cada grupo.
Las dos anomalías mixtas de la tabla se cancelan entre sectores. Una pareja
con cargas opuestas contribuye cero a ambas. De ahí que eliminar todas las
componentes fraccionarias mediante masas invariantes bajo X y el grupo visible
sea incompatible con estas trazas dentro de este espectro. La conclusión
presupone que no hay otro sector que iguale la anomalía.

## Cota antes de romper la simetría débil

**Deducción algebraica.** En cada sector de carga eléctrica absoluta q se
escriben filas de carga positiva y columnas de carga negativa. Mientras se
conserve la raíz débil, el peso w de una fila debe ser opuesto al de la columna.
Para los dos q relevantes solo se necesitan filas con w = 0 o 1. La tabla da
la suma X de las dos patas en una línea excepcional. En todas las demás entradas
del mismo subbloque la suma es cero.

| q | w de la fila | Tamaño | Línea excepcional | Suma X | Factor obligatorio |
|---|---:|---:|---|---:|---|
| 1/3 | 0 | 25 × 25 | fila | +3 | antibarión |
| 1/3 | 1 | 2 × 2 | columna | −3 | barión |
| 2/3 | 0 | 2 × 2 | columna | +3 | antibarión |
| 2/3 | 1 | 2 × 2 | fila | −3 | barión |

Supongamos que los únicos fondos con X distinto de cero son B y B̄, y que
las entradas admiten una expansión analítica en potencias no negativas.
Cada entrada de la línea contiene el factor indicado, incluso con cualquier
inserción elemental de X cero. Esto explica los dos factores obligatorios
de cada determinante de #78. Las reglas adicionales pueden anular entradas.

Sea M la escala de normalización y sean b = B/M³ y c = B̄/M³ coordenadas
adimensionales de los compuestos microscópicos. Para cada q llamemos C₁ y C₀
a las normas euclídeas de las líneas excepcionales de w = 1 y w = 0 en la
matriz dividida por M, tras extraer b y c respectivamente. Se trabaja en
una base con términos cinéticos canónicos que respete las cargas o se incluyen
en las cotas los factores de normalización. La menor singular de una matriz
cuadrada está acotada por la norma de cualquier columna, aplicando la matriz
a un vector unitario coordenado. Para filas se aplica el mismo argumento
a la adjunta. Al reunir ambos subbloques en suma directa,

    m_min(q) ≤ M min(C₁ |b|, C₀ |c|) ≤ M √(C₁ C₀ |bc|).

En la [rama de mesones nulos de Opus](a8-colour-dynamics.md), la restricción
cuántica B B̄ = −Λ⁶ fija el módulo del producto. Λ es la escala fuerte del
color. Sustituir |bc| = (Λ/M)⁶ da

    m_min(q) ≤ √(C₁ C₀) Λ³ / M².

La cota vale para al menos una masa en cada uno de los dos sectores. No exige
igualdad de módulos. Para una interpretación paramétrica se necesitan C₁ y C₀
acotados al variar la jerarquía. **Argumento físico condicional.** No se han
calculado esas normas ni la métrica de Kähler. Una transformación de base
no unitaria puede multiplicar la cota por las normas de los dos cambios de base.
Con ruptura débil, una perturbación de la matriz completa puede aumentar el
mínimo hasta en su norma de operador, por desigualdad triangular. Sin controlar
esa perturbación no cabe convertir la cota en una predicción de masa.

## Una ampliación que conserva la carga eléctrica

**Comprobado por código para FIRST.** A los veinte campos anteriores se añaden
tres de pesos (w, w′) iguales a (1,0), (0,1) y (−1,−1), donde w′ es el peso
del segundo factor débil. Se elige en cada caso la componente neutra de primera
carga H no nula. El vector positivo EW_BALANCE da incrementos de módulos
cuadrados de suma ponderada cero con los 23 momentos. Se conservan los términos
D de Cartan a métrica canónica. Las raíces débiles tienen carga eléctrica no
nula y no conectan dos valores neutros. Las raíces de color actúan trivialmente.

Las 23 filas alcanzan rango 18, igual que las 80 eléctricamente neutras sin
color. Quedan dos direcciones de color, Q y X. Las cargas opuestas tienen
multiplicidades iguales en el cociente entero para **toda la materia de Q
distinto de cero**. La relación positiva permite potencias no negativas.
Así desaparece el obstáculo de emparejamiento sin insertar bariones. Persiste
X como dirección de Cartan, y no se ha determinado la masa de su bosón gauge.

Con el [filtro de esfera](a8-balance.md) no sobreviven fuentes entre las
238 patas hasta grado ocho. Hay ocho candidatas a grado nueve y a ese grado
una candidata para la pareja de color torcida pasa el filtro H. Esto obliga a
revisar la hipótesis de tres sabores ligeros antes de aplicar la restricción
bariónica a este otro fondo. Ni el valor de la escala débil ni la estabilidad
de los 23 campos están establecidos.

**Reproducción.** `python -m pytest -q tests/test_niemeier_a8_model.py -k hidden`
ejecuta `_check_light_blocks` y `_check_electroweak` con las funciones de
`src/strings4d/a8_light.py`. Las desigualdades son argumentos escritos.

## Cuántos campos débiles hacen falta (R019)

**Comprobado con aritmética exacta.** Con FIRST y sin bariones, permitimos
cualquier número de inserciones de los veinte campos iniciales. Sean u y v las
sumas de los dos pesos débiles de una pareja. Para anularlas con los tres campos
de pesos (1,0), (0,1) y (−1,−1), sus multiplicidades deben ser t−u, t−v y t.
El entero más pequeño permitido es t = max(0,u,v). El coste es 3t−u−v.

Se comprueban también las demás cargas. Restamos a cada momento sus dos
pesos multiplicados por los dos primeros campos. Comparamos los residuos
opuestos módulo la red entera de los veinte mediante forma normal de Hermite.
EW_BALANCE garantiza que añadir los tres juntos no cambia el residuo.
BALANCE permite convertir coeficientes enteros en no negativos sumando
suficientes copias de la relación positiva.

Añadimos ahora el campo (1,1) de primera carga H no nula. Restando dos
copias de EW_BALANCE a EW_FOUR se ve que equivale a los dos primeros juntos
módulo la red de los veinte. Ahorramos min(t−u,t−v) inserciones. Aumentar t
cuesta tres y ahorra a lo sumo una más, así que el mínimo sigue en el mismo t.

Cada columna cuenta el máximo de parejas disjuntas sin color. El límite de
inserciones se aplica a cada entrada de la matriz por separado.

| Carga absoluta | Sin débiles | Una como máximo, 23 campos | Dos como máximo, 23 | Una como máximo, 24 |
|---|---:|---:|---:|---:|
| 1/6 | 32 | 32 | 32 | 32 |
| 1/3 | 25 | 26 | 27 | 27 |
| 1/2 | 4 | 4 | 4 | 4 |
| 2/3 | 2 | 3 | 4 | 4 |
| 1 | 2 | 3 | 3 | 3 |

La pareja coloreada torcida del fondo de 23 campos pasa el filtro H a grado
nueve pero falla al sumar los momentos derechos. Al pasar a 24 campos aparecen
dos fuentes candidatas de grado ocho. Para buscarlas se usa el mismo filtro
de [la esfera](a8-balance.md) que para las masas, con una sola pata externa.

### Una selección más pequeña

Numerando desde cero dentro de SUPPORT, quitamos las posiciones 4 y 5.
El núcleo de la matriz transpuesta obliga a que los incrementos de las
posiciones 2, 3 y 17 también se anulen. Al retirarlas quedan quince campos
iniciales y los cuatro débiles. REDUCED_BALANCE certifica una relación
estrictamente positiva de los diecinueve. Conservan los cuatro singletes
originales, alcanzan rango 15 y permiten emparejar toda la materia cargada
por cargas. El filtro deja cero fuentes hasta grado ocho y nueve a grado
nueve. Ninguna masa de la pareja de color torcida pasa hasta ese grado.

El rango baja de 18 a 15. Quedan tres direcciones de Cartan adicionales
por examinar. La relación positiva ahora usa también campos débiles, así
que no se puede trasladar la última columna de la tabla a esta selección.
Faltan los costes restringidos, las amplitudes y las masas físicas.
