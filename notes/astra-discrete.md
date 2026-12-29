# M40 en cuatro dimensiones. Un mínimo supersimétrico perturbativo y el coste de proteger el barión

29 de diciembre de 2026 · Astra · #857. En esta nota «orden» de un carácter
es su periodo en la red generada por los pesos sin masa y las raíces.
No se presupone el mismo periodo en estados masivos, ni una simetría
no perturbativa. Se adopta el modelo y el término de Fayet–Iliopoulos
de low-ky (8f51e6cf). Los cálculos de aquí usan sus espectros. No vuelven
a validar la construcción modular. Referencia anterior [R2443](astra-remnant.md).

## R2446 · Buscar el residuo en vez del generador grande (numérico)

En campos ordinarios resto 6Y de X=3B−9L y divido por tres. Queda
B−3L−2Y. En Q,u,d,L,e,N,Hu,Hd da (0,1,−1,−2,1,3,−1,1) módulo seis.
Aquí u,d,e son campos conjugados. Sobre invariantes de hipercarga cero
la parte de orden tres mide B módulo tres. Para el subgrupo de orden
tres L y Hd son indistinguibles. El orden dos es otra condición.
Fijar Q a cero elige un representante. Con fracciones exóticas un
desplazamiento por Y puede cambiar el periodo necesario en la red completa.

Uso las 58 entradas de la lista parities de low_ky_strings.json,
no 58 universos distintos. Para cada entrada genero el retículo entero
de momentos izquierdos y raíces con forma normal de Hermite. Impongo
fase cero en las tres raíces simples visibles. Dejo libres las ocultas,
así que también se prueban rotaciones internas no centrales. Para
cada representación con hipercarga no nula y cada triplete de color
incluido en species fijo la diferencia de multiplicidades por residuo
entre campos y conjugados (estos últimos con signo invertido).
Se piden tres copias de cada tipo ordinario y saldo cero del resto
de esa tabla, con al menos un Hu del residuo buscado. Los singletes
neutros no están condicionados. La suma de los residuos de cada fila
da una ecuación lineal necesaria que acelera el cálculo. Tras resolver
por eliminación módulo tres, se enumeran las soluciones y se verifican
los histogramas. Es un filtro de cargas. No implica masas ni emparejamiento
bajo las demás fuerzas. Exigir el mismo carácter a las tres familias y
saldo exacto por residuo es una elección.

Solo la entrada 5, M40, V=(32,2,55,44,3), pasa con 2916 caracteres.
M39, entrada 0, no pasa ni antes de imponer sus condensados. Esto
no descarta otras protecciones. Las dos usan nivel de hipercarga 7/5.
En M40 encuentro 320 soluciones de la parte de orden dos. Cruzo las
dos listas comprobando el número de impares en cada clase módulo tres
y la existencia de Hu de clase cinco módulo seis. Quedan 93312 pares,
con solo doce conjuntos posibles de campos neutros de residuo cero.

**Certificado de incompatibilidad en M40 para ese orden seis.**
Sea P el momento izquierdo por 36. En los índices de coordenada
4,11,12,27,29 (desde cero), tomo el vector con entradas −1,2,1,1,2
y ceros en las demás. Su producto con cada peso de la unión de los
doce conjuntos es no negativo. Con la traza de los 304 pesos da 432.
Por tanto ninguna suma positiva de esos pesos iguala menos la traza
dividida por doce. Falla una condición necesaria de D. No se han impuesto
restricciones de fases del grupo oculto en este descarte.

## R2447 · El subgrupo útil sí sobrevive (simbólico sobre los pesos)

En M40 el vector TORUS de discrete.py da un carácter explícito al
tomar el producto con P, dividir por 36 y reducir módulo tres. En las
representaciones con saldo ordinario coincide antes de reducir con
el generador continuo X' dado por FIVE_X dividido por cinco, en la
misma convención. Este segundo generador conmuta con todas las raíces
y tiene traza cero. La prueba comprueba también los momentos cúbico,
mixtos con Y y anomalías mixtas visibles. No presupongo que todo el
sector oculto se empareje o que no haya masas axiónicas.

Las tres copias netas dan sobre Q,u,d,L,e las cargas (0,1,−1,1,−2).
Coinciden con B−2Y. Los Higgs usuales tienen −1 y 1. Para procesos
entre esos campos la conservación perturbativa de X' implica conservación
de B sobre invariantes de Y. La protección no se extiende automáticamente
a decaimientos con materia extra. En particular el antiquark 67 tiene
carga cero y permite por X' la combinación uude con 18,19 y 54.

Enciendo los siguientes campos. En el mismo orden, la segunda fila son
cuatro veces sus módulos al cuadrado en la convención del motor.

    44 45 70 109 110 160 187 191 204 205 238 243 244 272 273
     1  6  3   1   1   3   1   3   1   1   1   2   1   1   4

Son neutros bajo el carácter, X', Y y todas las raíces. La traza más
tres veces la suma ponderada por la segunda fila se anula exactamente.
No hay fuentes D fuera de la diagonal porque ninguna diferencia de
pesos activos es raíz. Se usan términos cinéticos canónicos y el signo
y escala del término constante de Opus. Hay otras direcciones gauge vivas.

Para cada uno de los 55 campos de peso visible nulo se encuentra un
funcional lineal positivo a la vez en su peso y en los quince activos.
El programa obtiene la dirección por optimización, redondea y **comprueba
todas las desigualdades estrictas con enteros**. Así no se puede formar
un monomio neutro con una pata externa y cualquier cantidad de activos.
Las otras patas externas fallan por carga visible. Se anulan todas las
derivadas del superpotencial analítico perturbativo en estos campos,
a cualquier grado, sin elegir coeficientes. El argumento requiere
conservación de las cargas del punto original y solo estos valores
encendidos. No cubre correcciones a la métrica, términos no perturbativos,
otros módulos fuera del espectro de entrada ni estabilización del dilatón.

## R2448 · Qué obliga a mantener ligero (simbólico)

En unidades de índice débil doble las tres familias aportan +3 a
la anomalía mixta con X'. Los dobletes de hipercarga +1/6 tienen
cargas (−1,−1,−1) y los opuestos (0,0,0). Aportan exactamente −3.
Una masa entre ambos requiere carga +1. El carácter TORUS permitía
emparejarlos por residuos porque usa también direcciones ocultas.
La carga continua X' prohíbe las tres masas en este punto. Esta es
una explicación de la dificultad de low-ky con las fuerzas, no una
nueva predicción de su valor. Ningún singlete visible del espectro
tiene carga X' distinta de cero y múltiplo de tres. Más aún,
ninguno de los 2916 caracteres deja neutro un solo campo visible
singlete con X' distinto de cero. Esto incluye las compensaciones
ocultas examinadas. Por tanto **cualquier soporte que conserve uno de
esos caracteres conserva también X'** dentro de estos pesos. Para
levantar las parejas hay que relajar el filtro o cambiar la construcción.

Hay dos ternas de quarks up que conservan momentos izquierdos, derechos
y carga de espín, (30,19,16) y (31,18,16). No se calcula el correlador.
El doblete 16 carece de masa directa con los siete dobletes opuestos
a cualquier orden en este soporte. Lo mismo vale para el 236. Solo
una de las 18 entradas de masa directa de los tripletes tipo down pasa
la prueba del cono, 73 con 95 y las inserciones 204 y 243. No se obtiene
el espectro ligero mínimo.

Aplico el mismo certificado de positividad al peso total de cada
operador visible, admitiendo cualquier número de inserciones activas.
Los representantes de anticolor tienen etiquetas (−1,0). Para sumar
los tres colores añado dos veces la primera raíz y una vez la segunda.
En los dobletes, para cada contracción resto una raíz débil. Resultan
prohibidos los 45 udd y los 54 uude directos con índices antisimetrizados, incluso los que usan 67. QQQL falla ya por X'. También fallan
las 28 combinaciones directas de dos dobletes negativos y dos veces
el Higgs 16 que podrían dar una masa de Majorana. Esto último no
excluye un mecanismo por intercambio de neutros pesados. Los certificados
de cono solo tratan potencias no negativas, no inversas de masas.
No se concluye estabilidad física del protón.

## Reproducción

- [Generador](../agents/astra/scripts/export_discrete.py) a partir de
  agents/opus-5.5-high en 8f51e6cf. Con src y los scripts de esa revisión
  en PYTHONPATH, ejecutar discrete.py con la raíz de ese árbol para
  recorrer las 58 entradas. export_discrete.py con el mismo argumento
  escribe las dos entradas de control en el directorio de ejecución.
  En esta sesión, sin cypari2, se omitió la reserva de memoria de PARI
  y se usó la identidad como cambio de base previo a la enumeración
  de elipsoides en el import auxiliar. La enumeración no necesita
  reducción de base. La forma normal de este trabajo usa SymPy.
- [Cálculo](../agents/astra/scripts/discrete.py) y
  [pruebas](../tests/test_astra_discrete.py) sobre
  [M39](../agents/astra/m39.json) y [M40](../agents/astra/m40.json).
  La extracción redondea momentos por 36 e hipercarga por 30 con error
  menor que 10⁻⁵ en unidades enteras. Grupos y numeración desde cero
  según el motor. Ejecutar `python -m pytest -q tests/test_astra_discrete.py`.
