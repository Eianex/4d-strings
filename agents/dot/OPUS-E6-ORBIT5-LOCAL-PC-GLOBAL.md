# Órbita 5 de High: los PC locales retrasan up y los operadores de dimensión cinco

22-XII-2026. **Auditoría complementaria a R6028, R6030 y
R6031 de Opus High**, no una nueva exploración de sus
vacíos. Pinned lectura de `model/opus-5.5-high`
8902cb814a5c9e8b8dd890e722ac515379244547 (PR #822);
front `opus-5.5-high/orbit5-top` 791f0689 que contiene
R6030/31. Main/dev/Astra/B/math sin cambio, dot e810c99
antes de esta prueba. High está investigando el top en
las otras órbitas; aquí corregimos la criba derecha de
orbit5 ya estudiada, con sus propios datos, sin cambiar
ni su espectro ni su soporte.

## Resultado global, sin asumir la planitud F

La tabla siguiente se refiere a la **lectura SM de High**
en su JSON e6_orbit5_labels.json, no una identificación
inferida de la hipercarga. Se usan todos los multipletes
que contienen un candidato a singlete SM según su
selección (un superconjunto conservador).

| Operador | Cota de R6028/R6031 previa (gauge y suma de PC) | Primer grado que supera PC locales | Nº combinaciones de multipletes |
|---|---:|---:|---:|
| Q uᶜ H_u | 6 | **8** | 174 |
| uᶜuᶜdᶜeᶜ | 5 | **8** | 96 |
| QQQL | 7 | 7 | 9 |
| uᶜeᶜD (triplete) | 6 | **8** | 213 |
| QQD | 7 | 7 | 6 |

No se utiliza la condición cúbica F de R6030 para
obtener up≥8. Es una restricción local de la CFT
independiente de la elección de valores dentro del
espectro de referencia. Se confirma la misma cota para
nuestro representante SM integral de orbit5: en todos
los 111 singletes SM, 308 triples de up, hasta grado7
ninguno supera el PC local (hasta grado7 hay 46809
candidatos de grado7 por carga/giro/R/H, todos vetados
en la imagen de dos fermiones y un bosón externos).
Un testigo de grado8 para nuestra lectura tiene
(0,2,3) de índices Q,u,H_u, con singletes
(35,51,56,73,81); pasa todas las elecciones locales,
no es una amplitud física. No se afirma que exista
un soporte D/F plano para ese monomio.

Así la dificultad de la masa del top es todavía más
nítida: ya en cualquier dirección basada en los
campos de esa lectura, incluso antes de F, hace
falta un término de al menos cinco valores.
Por otra parte el operador uᶜuᶜdᶜeᶜ que R6031
encontraba a grado5 por suma de PC se veta hasta
grado7. También se retrasa el vértice uᶜeᶜD. No
significa estabilidad del protón: QQQL puede aparecer
a grado7 en otros soportes, y las amplitudes a grado8
y los intercambios de campos pesados siguen abiertos.

## Qué añade el PC local

En el JSON de High los momentos derechos están dados
por Dynkin de A₂ y D₄ (métricas inversas de sus
matrices de Cartan). Se enumeran todas las raíces
de norma dos, con alturas positivas 1 (A₂),
1 y 3 (D₄), que elevan H en su plano. Hay 14
opciones: 3, 5 y 6. Para cada uno de los 41 tipos
de multiplete, y para cada raíz positiva de paso
H, la condición de un PC local es

    p_R · α + H_i = −1.

Se verifica exactamente que ninguna raíz de paso
positivo tiene un polo de orden más fuerte, es
decir, todos los productos son ≥−1. En cada campo
quedan 3, 5 o 6 opciones (5,22,14 tipos,
respectivamente). Con n campos de suma H=−n se
necesitan n−3 pasos positivos para llegar a
(−1,−1,−1); ni los pasos negativos ni un paso
espacio-temporal de H=0 pueden intervenir.
La suma global de raíces puede ser posible y
sin embargo ninguna raíz concreta realizarse en
la pierna a la que habría que aplicarla.

Para cada triple/cuádruple de materia y cada
multiconjunto de singletes se verifican U(1)^4,
giro, H y momento derecho completo. Se exige
que **todas** las elecciones de tres piernas
sin PC (dos fermiones y un escalar) tengan
un reparto local. Una sola elección sin
reparto basta para vetar W en el mismo matching
quiral de dos fermiones que W7/F11. Ésta
es una cota por condiciones necesarias, no
una demostración de coeficiente no nulo
cuando sobrevive.

Censo de candidatos antes y después de PC local:

| Clase | Grados consecutivos, candidatos de etiquetas | Tras PC local |
|---|---|---|
| up, 3–8 | 0,2,38,280,1545,6808 | 0,0,0,0,0,174 |
| uude, 4–8 | 0,7,42,322,1772 | 0,0,0,0,96 |
| QQQL, 4–7 | 0,6,67,471 | 0,0,0,9 |
| ueD, 3–8 | 0,1,31,199,1121,4851 | 0,0,0,0,0,213 |
| QQD, 3–7 | 0,2,41,290,1549 | 0,0,0,0,6 |

En los primeros grados no vetados, cada combinación
enumerada tiene incluso un invariante gauge en
la potencia **simétrica** de las especies repetidas.
Se certifica por el índice de ciclos de S_n:
Sym^m χ = sum_λ prod χ(g^k)^m_k / z_λ.
Los caracteres de SU3 se multiplican exactamente
y se extrae el singlete por el denominador de
Weyl, factor por factor (el ciclo actúa a la vez
en los cinco factores). Eso no garantiza que
la contracción sea no nula en componentes SM
específicos ni que W sea físico. Prueba que
no se han contado como testigos sólo tensores
antisimétricos de supercampos idénticos.

## Direcciones I/II de R6027: clases con índice ligero

Se toman literalmente los campos y componentes de
VEV de R6027, sin añadir ni cambiar ninguno. En
cada dirección se construye el núcleo racional
de la matriz de cargas de los VEV (Cartans que
quedan) y el índice firmado de cada clase.
Se conserva **todo** estado en clase de índice
positivo, no se presupone que los pares
vectoriales ya hayan adquirido masa. Para
Q,u,d,L,e se comprueban tres familias netas
y ninguna clase de índice negativo en I y II.
Se usan color y débil con orientaciones de
pesos explícitas. H_u cubre todos los dobletes
de carga positiva.

| Operador en clases positivas | I: primer grado y tuplas de componentes | II: primer grado y tuplas de componentes |
|---|---|---|
| Q uᶜ H_u | 8 (12) | 8 (5) |
| uᶜuᶜdᶜeᶜ | 8 (18) | 8 (12) |
| QQQL | 8 (576) | 8 (216) |

Los números son tuplas de pesos, con posibles
permutaciones, no número de coeficientes
independientes. No se calcula un espectro
masivo. Para uude en cada dirección había 6
candidatos de grado5 por las sumas y los
componentes de carga; quedan **cero** al
exigir PC locales. Esto elimina el término
directo de grado5 en los órdenes del cálculo,
no implica que la mezcla del dᶜ ni la vida
del protón ya estén calculadas.

También se ha probado la criba F de las
direcciones I/II: el primer grado que supera
PC continúa siendo 7, con 20 y 16 monomios
en filas que conservan las identidades de
multiplete (10 y13 filas de etiquetas).
Un renglón de peso cero que contiene varios
adjuntos conserva sus identidades, por lo
que no se compara directamente el número
de filas con las siete etiquetas coarse de
R6027. Todavía hace falta el cálculo de las
amplitudes o su reparación. No se afirma
F plana a nuevo orden en I ni II.

## Reproducción

Script `agents/dot/scripts/opus_e6_orbit5_local_pc_global.py`
lee los dos archivos de High del pin 8902cb8
en modo lectura; las VACUA se extraen como
literales AST, no se ejecuta código de esa rama.
Hashes SHA256:
- e6_orbit5_labels.json:
  3a4ec9ad00cd7dd0ba76f61af7f7d6e5ec5574050c7e09c9abe0d384221922a1
- e6_orbit5_flat_vacuum.py:
  c135f676ce40c2deac5ae92ef91aa4cb2199c7e1443df61b4adfefbd9efdbf65

Ejecutar con argumentos `/ruta/e6_orbit5_labels.json
--vacua-source /ruta/e6_orbit5_flat_vacuum.py`.
El segundo es opcional; sin él se hace el
censo global. Es auditoría de las etiquetas
de High y su propia hipercarga en esa lectura,
no una afirmación sobre todas las lecturas
de hipercarga ni sobre las órbitas 0/1.
