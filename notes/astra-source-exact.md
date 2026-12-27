# La fuente de grado nueve de B565, clase 23

## R2402 · Qué se puede demostrar exactamente

La suma de imágenes **no es idénticamente nula**. Su parte real toma ambos
signos, incluso tras el promedio completo. También cambia de signo el
integrando real que queda tras hacer las integrales gaussianas de abajo.
**El signo y la no anulación de la integral total siguen abiertos.**

Parto de los estados, unidades y primera asignación de R2400 en
[la nota anterior](astra-force-rank.md). Condiciono el cálculo a los
vectores en unidades de 1/432, la base y la tabla de fases del motor
de vértices. No certifico la construcción de esa base. El script
[source_kernel](../agents/astra/scripts/source_kernel.py) recupera los
enteros con tolerancia de entrada de 1e-7, usa los cociclos del motor,
y calcula productos, fases relativas y potencias con aritmética racional.
No ajusta los exponentes a partir de las estimaciones de la integral.

### Los ocho términos

Sean y,a,b,c,d,e,f los cuadrados de las posiciones de cubierta, en el
orden 18,20,112,112,202,200,234 del motor sin osciladores. Inicialmente
y = 1. Los exponentes de las sumas y diferencias coinciden y la diferencia
entre exponentes izquierdo y derecho es entera. Se pueden multiplicar
ambos factores usando la diferencia de cuadrados. Para cada variable, el
jacobiano del cuadrado, contando las dos hojas, es 1/(2|z|) para posición
cuadrada z. Su dependencia en |z| cancela el incremento unitario de los
dos exponentes en la cubierta. Suprimo constantes comunes positivas.

Escribo K como el producto de |x| elevado a −2s para las veinte formas
lineales x siguientes. Cada fila indica el valor de 6s.

- 3 para a,d,e.
- 2 para b,c,y−b,y−c,a−f.
- 5 para f.
- 4 para y−d,y−e,y−f,a−b,a−c,b−d,b−e,b−f,c−d,c−e,c−f.

La integral en las seis variables complejas tiene densidad
$K H\overline Q$, donde

$$
H=de(y-f)(b-c)^2,\qquad
T(b,c,d,e)=[(y-b)(a-c)f+b(c-f)(y-f)](b-d)(c-e)^2(y-d),
$$

$$
Q=\frac{T(c,b,d,e)-T(b,c,d,e)-T(c,b,e,d)+T(b,c,e,d)}{(b-c)(d-e)}.
$$

Los ocho pesos son ±32/27. El script contrasta la suma racional completa
con esta expresión, omitiendo el 32/27 común en la definición de Q.
La antisimetría del numerador en cada par da divisibilidad exacta por
ambas diferencias. Así Q es un polinomio de grado cinco. Esto elimina
los dos polos explícitos de Q, sin eliminar las singularidades de K.

Para cada término antes de sumar, el menor margen de integrabilidad es
al menos 1/3 en las variables cuadradas. Se comprueban los subconjuntos
de m puntos que chocan entre sí, con 0, con 1 o que escapan al infinito.
Se suma a los exponentes internos la dimensión radial 2(m−1) para un
choque libre o 2m para uno fijo, incluyendo en este caso los enlaces al
punto fijo. En el infinito se toma el opuesto de 2m más todos los exponentes
incidentes, contando una vez cada enlace. Para ver por qué basta, se pueden
agrupar los puntos por componentes conexas a cada escala diádica de
distancia. En cada componente las distancias son a lo sumo siete veces
la escala, y entre componentes superan la escala. Fijada la jerarquía,
cada separación de dos hijos libres aporta un área acotada por una constante
por el cuadrado de la escala. Al reducir una componente un nivel, el
exponente de esa cota con los pesos es justamente el margen anterior.
En el infinito se aplica primero la inversión, incluyendo su jacobiano.
Hay finitas jerarquías sin repeticiones y las repeticiones de escala suman
series geométricas convergentes.

### Dos cotas de signo contrario

En coordenadas logarítmicas de las posiciones cuadradas, la densidad es

$$
G=|y|^{-4/3}\left(\prod_{z=y,a,b,c,d,e,f}|z|^2\right) K H\overline Q .
$$

En efecto, cada variable libre da un factor de área |z|². La suma de los
s es 34/3, por lo que la expresión es homogénea de grado cero y coincide
con la densidad en y = 1. Cambiar la referencia resta su logaritmo a
los demás, con jacobiano absoluto uno. La inversión cambia el signo de
todos los logaritmos. Los 64 signos relativos desaparecen al cuadrar.
Los intercambios b,c y d,e dejan G invariante. Quedan 2520 sumandos con
multiplicidad 256 cada uno.

Para posiciones de cubierta enteras positivas distintas, G es real y su
cubo racional. [source_orbit](../agents/astra/scripts/source_orbit.py)
encierra cada raíz cúbica entre dos múltiplos consecutivos de 10 elevado
a −16 mediante raíz entera. Para la inversión se usa un múltiplo común
de las posiciones dividido por cada una. La suma de los 2520 términos
sin multiplicidad satisface las siguientes cotas estrictas más holgadas.

- En (1,2,3,4,5,6,7) está entre 1510 y 1511.
- En (3,11,13,73,76,79,96) está entre −23277 y −23276.

Por continuidad hay abiertos de medida positiva de ambos signos. Esto
descarta tanto la cancelación punto a punto como la positividad de este
promedio. No compara los pesos integrados de los dos abiertos.

### Una integral racional equivalente

Dejo y libre e inserto exp(−|y|²) en la integral de K H por el conjugado
de Q. Sustituyendo las otras seis posiciones por y veces sus coordenadas
relativas se obtiene el factor |y| elevado a −2/3 y, tras integrar y,
π Γ(2/3), positivo. Para cada forma x introduzco un parámetro positivo t
por la identidad de Euler

$$
|x|^{-2s}=\frac1{\Gamma(s)}\int_0^\infty t^{s-1}\exp(-t|x|^2)\,dt .
$$

La convergencia absoluta anterior permite intercambiar las integrales.
Sea M la matriz de la forma |y|² más la suma de t|x|². Es definida
positiva porque las formas abarcan las siete coordenadas. Sea A su
adjunta clásica. Para cada uno de los cinco factores lineales de H,
contando repeticiones, multiplico su vector de coeficientes por A y
llamo a los resultados v1 a v5. Defino B como el coeficiente del producto
de cinco variables auxiliares distintas en Q evaluado en la combinación
lineal de esos cinco vectores con dichas variables.

Al completar el cuadrado con fuentes independientes u,v, la integral
gaussiana genera π⁷ exp(uᵀ M⁻¹ v)/det M. Derivar cinco veces por cada lado
empareja cada factor de H con una derivada en Q. Esto da π⁷ B/(det M)⁶.
El código extrae el coeficiente por diferencias finitas en el cubo de
cinco dimensiones, exactas por homogeneidad. Al poner t = r⁶ para cada
enlace queda, salvo constantes positivas, la integral real racional

$$
\int_{(0,\infty)^{20}} \frac{B}{(\det M)^6}\prod_i r_i^{6s_i-1}\,dr_i .
$$

El [test](../tests/test_astra_source_orbit.py) da B positivo con todos
los t iguales a uno y negativo para una elección entera de unos y
cincuentas. No basta la positividad de M.

### Integración exacta de un enlace

Elimino el peso t de y−b, con s = 1/3. Es una actualización de rango
uno. Cada menor es afín en t por multilinealidad, ya que escoger dos
columnas de la actualización da determinante nulo. Por tanto el
determinante es A₀ + A₁ t con ambos coeficientes positivos (al retirar el
enlace queda el grafo conectado), y B es de grado a lo sumo cinco. Seis
valores enteros recuperan sus coeficientes Bₖ por interpolación.

Al sustituir t por A₀/A₁ veces u/(1−u), el monomio de grado k se integra
con la beta de argumentos s+k y 6−s−k, ambos positivos. Dividiendo por
el factor común positivo del término constante, queda

$$
\sum_{k=0}^5 B_k (A_0/A_1)^k
\prod_{j=0}^{k-1}\frac{s+j}{5-s-j}.
$$

El test de los 19 pesos restantes certifica ambos signos incluso después
de esta integración exacta. Para seguir se necesita controlar el peso
relativo de las regiones, por ejemplo acotando la contribución de los
sectores de escala separados antes de subdividir la región central.

### Reproducción

Con el entorno del repositorio activo, desde la raíz:

```bash
D=agents/opus-5.5-high
export PYTHONPATH=src:$D/scripts
python "$D/scripts/b565_top_rule_couplings.py" fields local/astra-fields.pkl
python agents/astra/scripts/source_kernel.py local/astra-fields.pkl
python agents/astra/scripts/source_orbit.py
python -m pytest -q tests/test_astra_source_orbit.py
```
