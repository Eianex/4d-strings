# Modelo B · método cónico de planitud y masa supersimétrica del primer par u

18 diciembre UTC, segunda parte de la sesión 01:07, #605/#612.
Pin Opus 397ee03. R1183 de front-a-11 (15d9b7a) pide
vacíos donde u/Q reciban masas sin necesitar el valor de W.
Este resultado es un testigo parcial de esa salida:
un par u y el par Q adquieren masa, tres pares u siguen
sin masa en este soporte.

## 1. Extender la prueba a núcleos de cualquier dimensión

El método de segmento de R1163 y de dot se limita al caso
de núcleo de dimensión 0 o 1. Para un soporte cónico
puntiagudo (sin relación no nula de pesos con coeficientes
todos no negativos), se puede hallar un funcional
racional y con **y·w_i ≥ m>0 para todos los VEVs**.
El programa lineal sólo propone y; el verificador exige
las desigualdades estrictamente con fracciones.

Para compensar una suma fija de pesos W mediante
M n = -W, n entero no negativo, se obtiene la cota exacta

```
sum(n_i) ≤ floor(-y·W / m).
```

Si W no está en la imagen de M no hay solución. En
otro caso se elige un menor invertible de rango r.
Las n-r columnas libres se parametrizan por sus
coeficientes enteros no negativos (no parámetros
racionales continuos). Se enumeran todas las tuplas
de esas coordenadas con suma acotada; se determinan las
r coordenadas dependientes mediante el menor y se
comprueba integridad y positividad. La cota es un
certificado de completitud a todos los órdenes,
independiente de la dimensión del núcleo. El coste
puede crecer con el número de coordenadas libres,
pero no se fija un corte arbitrario de grado.

## 2. Soporte con nulidad dos

Se añade el singlete 9 (sector 0) al primer soporte
[estricto](OPUS-B-VACIO-GAUGE.md) de 15 componentes:

```
índices:  9 50 95 127 134 142 196 229 233 264 268 270 271 301 302 306
|VEV|²:   1 79  2   2   6   2   1   2   3  19  12  13  38   7   6   6
```

Rango 14, núcleo dimensión 2. Los pesos suman exactamente
-T_A en la normalización FI; no hay pares de raíz.
El soporte anterior no tenía mezcla diagonal de grupos
rotos, y añadir un VEV no puede restaurar un generador
roto; se comprueba que las raíces sobrevivientes son
las mismas. Quedan SM, dos SU(3) ocultos, sólo Y abeliano.
Las 54 cargas fraccionarias siguen cargadas ocultamente.

El verificador cónico encuentra **cero completaciones
enteras no negativas para las 344 fuentes F por sola
invariancia gauge**. No utiliza giro ni R. Se reproducen
también los resultados gauge-only de los dos soportes
de 15 componentes y, como control, el barrido directo
de grados 1–5 coincide con la nueva enumeración
en el soporte de 16. No se afirma Kähler exacta,
planitud del dilatón ni estabilización no perturbativa.

## 3. Un par u tiene masa cúbica auténtica

En la componente visible de referencia hay siete u y
cuatro espejos. La nueva enumeración a todo orden
encuentra exactamente **una** entrada permitida
por gauge+giro+R+H/Cartan/OPE:

```
(u166, espejo73, singlete9)  sectores (3,3,0).
```

Balance H y momento derecho exactos. En grado tres no
hace falta PCO ni integral de módulos: el correlador
del único bloque exponencial libre es no nulo salvo
su normalización. El VEV9 tiene fase R de 2/3 y
los dos fermiones de materia fase escalar cero. Por
tanto el término está permitido por la regla R original;
no necesita una inserción de W, un condensado o
Giudice–Masiero. No se está suponiendo que la R pura
permanezca sin romper por los VEVs (podría haber una
combinación con gauge). La pareja Q extra sigue
teniendo la única masa cuártica no nula, (8,287,50,233).
En consecuencia el rango u es exactamente 1 y Q 1
en esta criba física perturbativa, con VEVs no nulos.
Los otros tres pares u no se levantan aquí.

## 4. Restricción global en grados bajos

Con todos los 75 singletes disponibles y sin imponer
ningún soporte, se cuentan los monomios u-espejo
que pasan gauge+giro+R+H/Cartan/OPE:

| grado | entradas y número de monomios por entrada |
|---|---|
| 3 | (166,73),(166,76),(166,81), uno cada una |
| 4 | (39,31),(51,31),(58,31), nueve cada una |
| 5 | (163,31),(168,31),(171,31), dieciocho cada una |

Así los primeros cinco grados sólo tienen una fila
sobre las tres columnas 73/76/81 y una columna 31
para las otras seis filas. Incluso si todos los coeficientes
fuesen no nulos, **rango ≤2 hasta grado 5**.
Para levantar los cuatro pares se necesitan por lo menos
dos valores singulares de masa que aparezcan a grados ≥6
(potencia de VEVs ≥4), salvo otros mecanismos.
Esto no es una cota en GeV sin magnitudes físicas,
normalización ni amplitudes superiores. Orienta R1183:
eliminar los pares tempranos no garantiza poder hacer
pesados todos los u sin W.

## 5. Búsqueda pendiente

La búsqueda específica con seis VEVs del top séxtico y
espejo, nueve exclusiones individuales de masa y los 198
[cortes](OPUS-B-TOP-CORTES-DE-MASA.md) hasta grado siete,
no halló todavía un soporte que a la vez proteja H215,
u74, Q23 y F de materia. En barridos MILP adaptativos
se encontraron completaciones H215 hasta grados 14–26
y relaciones gauge positivas; no se ha probado que
las amplitudes altas sean no nulas ni una imposibilidad
global. La variante que admite μ de grado alto tampoco
ha encontrado testigo F estricto, según el barrido
interrumpido; no es un censo. Próximo: aprovechar
el verificador de cono para forzar masas u de grado
4–6 con más componentes, y proteger la combinación
Higgs ligera, no sólo una componente aislada.

Verificador: `agents/dot/scripts/opus_model_b_pointed_cone.py`.
Pruebas dirigidas y lint, no CI completo.
