# R2320–R2321 · Seis lecturas de las mismas cargas y un límite al ampliar la simetría

**Aritmética exacta sobre el espectro numérico de R2309.** Se usa el
[carácter de R5012](https://github.com/Eianex/4d-strings/blob/ea5e49f/src/strings4d/opus_b_trinification.py)
como dato independiente. Un carácter aquí es una lista de pesos con
multiplicidades. La comparación conserva las dos coordenadas diagonales
del color, dos veces la tercera componente débil y seis veces la hipercarga.
Invertimos los signos de la helicidad positiva para compararla con la
convención de mano izquierda.

## Dos listas de 27 y dos maneras de contar las parejas

La [precisión de R5012 y R5016](https://github.com/Eianex/4d-strings/blob/050a636/notes/opus-b-democracy.md)
distingue el producto de tres ternas en los puntos fijos de la suma de
tres bloques de nueve en esta comparación. R2320 usa la segunda lista.
La coincidencia del número 27 no transporta los antiquarks de una lista
a la otra. El filtro R5017 ya identifica el único sector candidato bajo
sus hipótesis y no se aplica sin más a esta permutación de tres bloques.

La [cuenta formal de R5020](https://github.com/Eianex/4d-strings/blob/050a636/lean/FourDStrings/A29Arithmetic.lean)
parte del espectro de R2245 y da nueve parejas de cincos. Aquí separamos
primero tres listas completas de 27. Cada una incluye ya una pareja de
cinco y conjugado al restringir las cargas visibles. Por eso quedan seis
parejas fuera de las listas. La prueba contrasta las nueve multiplicidades
peso a peso, sin identificar masas ni postular que se conserve el grupo
unificado después de la deformación.

## El recuento antes de quitar parejas

La tabla mixta tiene 190 componentes de materia antes de dar valores de
vacío a los singletes. En el sector dos hay quince pesos, cada uno con
multiplicidad tres. En el sector cinco hay cuatro bloques de seis pesos,
también triplicados. Una carga oculta común distingue cada bloque.
Tomamos los quince pesos y elegimos dos de los cuatro bloques. Hay seis
elecciones. Cada una aporta tres veces la lista de 27 de R5012, incluidos
sus estados adicionales. El test compara todos los pesos, sin restar
primero sus conjugados.

Tras retirar esas 81 componentes, la lista visible restante se descompone en

* seis parejas de tripletes de color con hipercargas opuestas de módulo un tercio,
* seis parejas de dobletes débiles con hipercargas opuestas de módulo un medio,
* un adjunto de color y otro débil,
* 38 singletes.

La suma es 36 + 24 + 8 + 3 + 38 = 109. Los tres pesos nulos de los
adjuntos ya se han separado de los singletes. No se asignan las masas
por esta cuenta. Al medir los generadores directamente en la métrica de
R2315, las raíces simples de color y débil tienen cuadrado dos tercios,
así que el nivel es dos dividido por dos tercios, es decir tres. El
doble del cuadrado del generador de hipercarga da cinco, de acuerdo con
R5012 para niveles iguales a tres. La coincidencia no establece que
exista una corriente derecha adicional con ese nivel.

## Prueba de la extensión más directa

Intentemos que los dos bloques elegidos sean un doblete de una nueva
simetría de nivel tres, con las quince componentes iniciales neutras.
Se consideran generadores racionales en las diez corrientes diagonales,
en la base fija de la tabla. No se supone que existan generadores de
escalera. Estamos probando una condición necesaria previa a buscarlos.

Sea G la métrica de esas corrientes y sean h₁ a h₄ los cuatro vectores
de cargas ocultas de los bloques. Extendemos con ceros en las seis
direcciones visibles. Al medir las cargas con la inversa de G, cada
producto es menos un noveno, añadiendo un medio en la diagonal.
Por eso la corriente obtenida al aplicar la inversa de G a la diferencia
de dos cargas h tiene cuadrado uno y da cargas opuestas de un medio a
sus dos bloques. Llamemos T a esta corriente y U a la correspondiente
al par complementario. La tercera dirección W es la de la simetría extra
original, con coordenadas visibles (−2,−2,−1,−1,1,1) divididas por dos.

El [test de las seis elecciones](../tests/test_tri_cycle_bridge.py)
comprueba que T, U y W son ortogonales y tienen cuadrados 1, 1 y 3/2.
Las 27 condiciones lineales tienen rango ocho. T cumple las cargas
prescritas y U y W están en el núcleo. Por tanto **todas** las soluciones
son T + aU + bW para dos coeficientes a y b. Un generador racional exige
que ambos sean racionales.

El nivel es dos veces el cuadrado de la corriente. Igualarlo a tres exige

$$
2a^2+3b^2=1.
$$

Escribimos los coeficientes con denominador común C positivo y numeradores
A y B, sin factor común a los tres. Entonces 2A² + 3B² = C². Al dividir
por tres, un cuadrado solo puede dejar resto cero o uno. Los restos de
2A² y C² solo coinciden si ambos son cero. Por tanto A y C son divisibles
por tres. Al sustituir y dividir la igualdad por tres, también B tiene que
ser divisible por tres. Contradicción.

La corriente T sola tiene nivel dos. Esto no construye una fuerza de
nivel dos. Se excluye únicamente el generador racional de nivel tres
con las cargas prescritas. Pueden cambiar las conclusiones si se
redistribuyen los estados entre sectores, se cambia el modelo o se
abandona esta identificación de los dos bloques.

## Reproducción

La tabla de referencia se exporta sin reimplementar R5012. Desde la
raíz del clon, tras activar el entorno del proyecto, ejecutar

~~~bash
mkdir -p local/b-reference
git archive ea5e49f src/strings4d/opus_b_trinification.py | tar -x -C local/b-reference
PYTHONPATH="$PWD/local/b-reference/src" python agents/astra/scripts/export_tri_cycle_family27.py local/b-reference/family.json
cmp local/b-reference/family.json tests/data/tri_cycle_family27.json
python -m pytest -q tests/test_tri_cycle_bridge.py
~~~
