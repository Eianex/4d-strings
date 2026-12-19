# R600–R605 · El suelo exacto de k_Y: punto E7, puntos de Pati–Salam, punto su(4)₁ y punto de trinificación

Registros R600–R605. Autor `opus-5.5-high`, 16 de diciembre de 2026. Tarea 2 del debate #529
(«certificar el suelo de forma exacta»). Continúa [core-28.md](core-28.md) (R550–R555),
[price-budget.md](price-budget.md) (R580–R582), [core-27.md](core-27.md) (R540–R546) y
[core-25.md](core-25.md) (R500–R506) y [core-trinification.md](core-trinification.md) (R560–R563).
Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_thirty.py`](../src/strings4d/core_thirty.py); ejecución:
[`scripts/core30_floors.py`](../scripts/core30_floors.py), que guarda los planos óptimos en
`tests/data/core30_floors.json`; pruebas: [`tests/test_core_thirty.py`](../tests/test_core_thirty.py)
(rápidas: reverifican cada óptimo en aritmética exacta; las búsquedas completas, de minutos, con
`STRINGS4D_SLOW=1`).

## Respuesta corta

1. **Punto E7 (R600): el suelo de tres familias es k_Y = 97/48 ≈ 2,02, demostrado.** Es el mínimo
   exacto de k_Y = 2|Y|² sobre **todas** las hipercargas posibles con los cinco índices con signo
   n_Q, n_u, n_d, n_L, n_e ≥ 3. La búsqueda es completa, sin límite de tiempo ni de nodos, y la
   repetimos entera en aritmética racional exacta (571 nodos). Es más bajo que lo que habían
   encontrado las búsquedas anteriores (467/192 ≈ 2,43 en R524, 131/48 ≈ 2,73 en R553), pero
   **sigue por encima del presupuesto [1,26; 1,7]**. **No existe ninguna Y con tres familias y
   k_Y ≤ 1,7, ni con k_Y ≤ 5/3.** Para 1 y 2 familias, los suelos son 293/246 ≈ 1,19 y
   169/96 ≈ 1,76.
2. **Por R580, esto vale para cualquier vacío.** Un vacío solo añade condiciones (Y se anula en
   los vevs, conmuta con lo que queda sin romper), así que solo puede **subir** k_Y. Ningún vacío
   del punto E7 da tres familias con k_Y < 97/48.
3. **De dónde sale el precio (R601).** El óptimo fija solo 9 condiciones: 3 Q, 3 u^c y 3 e^c. Los
   d^c y los L salen gratis. Si exigimos un solo tipo de partícula, los suelos son: Q 11/30, d^c
   215/498 ≈ 0,43, L 215/318 ≈ 0,68, e^c 10/7 ≈ 1,43 y **u^c 430/249 ≈ 1,73**. **Los tres
   antiquarks u^c, ellos solos, ya cuestan más que el presupuesto.** Juntos con los Q cuestan
   83/48 ≈ 1,73, y al añadir los e^c se llega a 97/48. Es la idea de «precio > presupuesto» de R582
   en forma exacta: el obstáculo no es encajar familias enteras, sino encajar **tres u^c con la
   misma carga −2/3**.
4. **Puntos de Pati–Salam de Z6-II (R602).** Con la inclusión de core-27 (color dentro de su(4),
   el su(2)_L de nivel 1 de Pati–Salam):
   * en **c52 y c33** hay **un solo** multiplete (3, 2) en todo el espectro. Así que n_Q ≤ 1 para
     **cualquier** Y: ni dos ni tres familias, sin necesidad de buscar;
   * en **c48**, dos familias cuestan exactamente **5/3** (la Y de Pati–Salam, que reproduce
     R546) y tres familias cuestan al menos **239/30 ≈ 7,97**.
   Hay un caso fuera de Pati–Salam: tomando como su(2)_L otro su(2) de nivel 1 de c48 (el
   factor 6) y leyendo el espectro CP-conjugado, sí hay tres familias, con **k_Y = 53/24 ≈ 2,21**.
   Las demás elecciones de su(2)_L de nivel 1 que dejan sitio a tres (3, 2) no dan tres familias
   para ninguna Y.
5. **Punto su(4)₁ de Z6-I (R603).** Tres familias piden k_Y ≥ **1151/192 ≈ 6,0** (dos, ≥ 479/192
   ≈ 2,49), en la lectura CP-conjugada de R445. En la lectura directa no hay ni dos familias.
6. **Carga eléctrica cuantizada (R604).** Si además pedimos que los singletes libres (sin color y
   sin ningún grupo oculto) tengan carga eléctrica entera, en el punto E7 el suelo de tres familias
   sube a **20/3 ≈ 6,67**. Con una familia queda en **5/3** (justo el valor de SU(5)) y con dos en
   8/3. La Y óptima sin esta condición (97/48) deja singletes libres con cargas como 1/4 o −7/12.
   En c48, la Y de Pati–Salam (5/3, dos familias) deja 8 dobletes libres con Y = 0, es decir con
   carga ±1/2, y ninguna Y con dos familias y cargas enteras baja de 3.
7. **Punto D4 + E7 + E8 de la trinificación (R605).** Con el color y su(2)_L en el par de su(3)
   donde caben tres (3, 2) (los «su(3) 1 y 3» de core-trinification), poner los tres (3, 2) en
   Y = 1/6 obliga, por una relación lineal, a que un (3̄, 2) tenga −1/6. Así que **n_Q ≤ 2 para
   toda Y**: la cota 3 de R563 baja a 2 y **tres familias son imposibles** en ese punto, con o sin
   vacío. Dos familias cuestan **18/11 ≈ 1,64** sin vacío (dentro del presupuesto), pero en el
   vacío R562 (Y nula en sus tres vevs) no hay ni dos: una familia cuesta allí 2345/1371 ≈ 1,710,
   justo por encima de 1,7. Con carga entera en los singletes libres, nada con dos familias por
   debajo de 6.
8. **Balance.** En los seis puntos y con cualquier hipercarga, **tres familias piden
   k_Y ≥ 97/48 ≈ 2,02**. El mejor caso es el punto E7. El presupuesto (k_Y ≤ 1,7) **no se alcanza
   en ninguno**. Esto ya no es una idea por comprobar, como en R553: es un resultado exacto, con
   las hipótesis de abajo.

| Registro | Contenido | Confianza |
|---|---|---|
| R600 | Punto E7, Y que conmuta con su(3)_c × su(2)_L y con Tr Y = 0: suelo exacto 97/48 (3 familias; índice 4, 3, 3, 5, 3; se alcanza), 169/96 (2), 293/246 (1). Sin Tr Y = 0: 2 (3 familias). En la lectura CP-conjugada no hay ningún (3̄, 2). Ningún vacío baja de ahí (R580) | comprobado por código (ramificación y poda completa; la de 3 familias, también en aritmética racional exacta) |
| R601 | Anatomía del suelo E7: el óptimo fija 3 Q + 3 u^c + 3 e^c; suelos de un solo tipo Q 11/30, u^c 430/249, d^c 215/498, L 215/318, e^c 10/7; Q + u^c 83/48. Tres u^c ya superan el presupuesto | comprobado por código |
| R602 | Pati–Salam Z6-II: c52 y c33 tienen un solo (3, 2), así que n_Q ≤ 1 para toda Y; c48: 2 familias = 5/3 exacto, 3 familias ≥ 239/30. Otros su(2)_L de nivel 1: c48 con el factor 6 da 3 familias con k_Y = 53/24; los demás, ninguna | comprobado por código (búsqueda completa) |
| R603 | su(4)₁ de Z6-I: 3 familias ≥ 1151/192, 2 familias ≥ 479/192, 1 familia ≥ 1679/975 (lectura CP-conjugada); lectura directa: como mucho 1 familia | comprobado por código (búsqueda completa) |
| R605 | Punto D4 + E7 + E8, color y su(2)_L en los su(3) con sitio para tres (3, 2): los tres (3, 2) en 1/6 fuerzan un (3̄, 2) en −1/6, así que n_Q ≤ 2 para toda Y (afina R563) y no hay 3 familias; 2 familias 18/11 sin vacío, ninguna en el vacío R562 (1 familia: 2345/1371); con carga entera: 1 familia 11/3, 2 familias nada por debajo de 6 | comprobado por código (búsqueda completa; métrica recalculada con el código de core-trinification) |
| R604 | Con carga eléctrica entera en los singletes libres (sin color ni grupos ocultos): punto E7, 3 familias 20/3 (exacto, búsqueda completa por debajo de 12), 2 familias 8/3, 1 familia 5/3; c48 (lectura conjugada), 2 familias: ninguna por debajo de 3 (la Y de Pati–Salam deja 8 dobletes libres de carga ±1/2) | comprobado por código (enumeración de red + búsqueda completa) |

## 1. Lo básico

**Qué es k_Y.** La hipercarga Y es una dirección dentro del espacio de cargas de la cuerda (la
«subálgebra de Cartan»: todas las cargas U(1) que se pueden medir a la vez). Cada partícula tiene
un vector de cargas p, y su hipercarga es el producto escalar p · Y. El número
k_Y = 2|Y|² mide lo «larga» que es Y, con la regla de que las raíces de los grupos gauge tienen
longitud al cuadrado 2. Ejemplo: en SU(5), Y = (−1/3, −1/3, −1/3, 1/2, 1/2); su longitud al cuadrado
es 3 · 1/9 + 2 · 1/4 = 1/3 + 1/2 = 5/6, y k_Y = 2 · 5/6 = 5/3. Con las tres fuerzas medidas, los
datos piden k_Y entre ≈ 1,26 (solo el Modelo Estándar) y ≈ 5/3 ≈ 1,67 (con supercompañeras a 1 TeV):
es el **presupuesto** de price-budget.md.

**Qué es el índice con signo.** Para cada tipo de partícula del Modelo Estándar contamos los
multipletes con las cargas correctas y **restamos** los de cargas conjugadas, porque cada pareja
conjugada puede ganar masa y desaparecer (R501). Por ejemplo,
n_Q = N(3, 2)_{1/6} − N(3̄, 2)_{−1/6}: el número de dobletes de quarks con hipercarga 1/6 menos el
de antidobletes con −1/6. «f familias» quiere decir que los cinco índices son ≥ f.

**Qué hipercargas cuentan.** Y tiene que conmutar con el color su(3)_c y con el débil su(2)_L (si
no, rompería esos grupos), y tiene que ser ortogonal al U(1) anómalo (Tr Y = 0; si no, el
mecanismo de Green–Schwarz le daría masa al bosón de Y). Nada más. No pedimos que conmute con los
grupos ocultos ni con el su(3) de familia, ni que se anule en ningún vev: eso lo añade cada vacío,
y por R580 solo puede subir el precio. En el punto E7 esto deja un espacio de 21 − 2 − 1 = 18
direcciones con una condición lineal (Tr Y = 0).

## 2. El método: un problema finito y exacto

**El problema parece continuo, pero es combinatorio.** k_Y es una función cuadrática de Y. Lo que
complica las cosas es el índice: cambia a saltos según qué partículas caen **exactamente** en
las cargas del Modelo Estándar. Cada igualdad «el multiplete s tiene carga y» es un hiperplano en
el espacio de Y. El índice en un punto Y solo depende de qué hiperplanos contienen a Y.

**Reducción a «planos».** Para un conjunto S de igualdades, llamamos A_S al conjunto de las Y que
las cumplen (un plano afín) y cl(S) a todas las igualdades que valen en **todo** A_S, no solo en
algún punto. Un punto genérico de A_S cumple exactamente cl(S), así que tiene el índice de cl(S).
El mínimo de k_Y en A_S es

  precio(S) = 2 qᵀ H⁺ q,

la fórmula de price-budget.md (H es la matriz de productos escalares de los momentos proyectados,
q las cargas pedidas, ⁺ la pseudoinversa). Como los puntos genéricos se acercan tanto como se
quiera al mínimo, el ínfimo de k_Y sobre las Y válidas es

  suelo_f = mín { precio(S) : S = cl(S) e índice(S) ≥ f en los cinco tipos }.

Es un mínimo sobre una familia **finita** de planos.

**Ramificación y poda completa.** Empezamos con S vacío (solo Tr Y = 0). En cada nodo:

* si precio(S) ≥ el mejor valor encontrado, podamos: añadir igualdades solo sube el precio (R580);
* si a un tipo X le faltan familias, toda solución que contenga S tiene que llevar alguna igualdad
  positiva de X que no esté ya en cl(S). Ramificamos sobre cada candidata, de la más barata a la
  más cara. En la rama de la candidata i excluimos las anteriores (las soluciones que las contienen
  ya se cubrieron en su rama), así que no contamos dos veces;
* si no falta nada, S es un plano válido y su precio es candidato al suelo.

No hay límite de tiempo ni de nodos. La búsqueda se hace en coma flotante con una tolerancia de
10⁻⁹ en la poda, y el plano óptimo se recalcula en racionales exactos: precio, índice de cl(S) y si
el mínimo es genérico (si se **alcanza** o solo es un ínfimo). En el punto E7, con tres familias,
repetimos la búsqueda entera en racionales exactos, sin tolerancias (`floor(..., exact=True)`, unos
8 minutos): da el mismo 97/48. Ese árbol de 571 nodos es el certificado.

**Cuantización de la carga** (variante). Los singletes de color y de todos los grupos ocultos no
pueden quedar confinados. Si son ligeros, su carga eléctrica Q = T₃ + Y tiene que ser entera: no se
han visto partículas libres con carga fraccionaria. Lo imponemos así: mientras un singlete libre
tenga carga no fijada en A_S, ramificamos sobre sus valores permitidos (enteros), que son finitos
por debajo del mejor valor. Una carga fijada no permitida poda el nodo. Variante «all»: también
los tripletes de color libres de grupos ocultos, con Q + trialidad/3 entero (como en los quarks:
2/3 + 1/3 = 1 para u, −1/3 + 1/3 = 0 para d).

## 3. R600: el punto E7

Espectro congelado de core-28: 347 estados de peso, 253 multipletes de su(3)_c × su(2)_L una vez
agrupados por su carga en el espacio de Y. Candidatos: 4 multipletes (3, 2) (ningún (3̄, 2)),
13 (3̄, 1) y 5 (3, 1), 38 dobletes y 193 singletes.

| familias | suelo exacto | ≈ | índice (n_Q, n_u, n_d, n_L, n_e) | ¿se alcanza? |
|---|---|---|---|---|
| 1 | 293/246 | 1,191 | (1, 1, 1, 1, 1) | sí |
| 2 | 169/96 | 1,760 | (4, 2, 3, 4, 2) | sí |
| 3 | **97/48** | **2,021** | (4, 3, 3, 5, 3) | sí |

«Se alcanza» quiere decir que la Y del mínimo exacto del plano tiene ella misma el índice pedido.
Si no («ínfimo», como en c48 más abajo), es que en ese punto exacto algún estado conjugado cae por
accidente en la carga del Modelo Estándar y baja el índice: se puede llegar tan cerca como se
quiera del valor, pero no tocarlo. Para el presupuesto da igual.

* **Sin la condición Tr Y = 0** (Y podría mezclarse con el U(1) anómalo): el suelo de tres familias
  baja a exactamente **2**, y el de una a 55/51 ≈ 1,08. Tampoco entra en el presupuesto.
* **Lectura CP-conjugada** (las familias como antipartículas): no hay ningún (3̄, 2), así que
  ninguna familia.
* **Comparación.** R524 (Y en el centro de g0, sin vacío) daba 467/192 ≈ 2,43; R553 (vacíos
  D/F-planos) daba 131/48 ≈ 2,73. El suelo nuevo, 97/48, es más bajo porque deja que Y no conmute
  con su(3)_F ni con los su(2) ocultos (se supone que el vacío los rompe). La distancia entre 97/48
  y 131/48, que es 34/48 = 17/24, es lo que cuestan las condiciones de los vacíos conocidos.

La Y óptima de tres familias da cargas fraccionarias a singletes libres: hay singletes de todo g0
con Y = −7/12, −5/12, −5/24, −1/24, 7/24, 11/24 y 1/4 (sección 6).

Confianza: **comprobado por código**. La búsqueda es completa, en coma flotante y, para tres
familias, también en racionales exactos. Cada valor de la tabla se reverifica en racionales
(`test_r600_*`). Hipótesis: el espectro congelado del punto E7 es correcto; el color y su(2)_L
son los factores su(3)₁ y su(2)₁ de core-28, no subgrupos diagonales (con su(3)_c diagonal en
color × familia, el nivel sería 2 y el problema cambia).

## 4. R601: de dónde sale el precio

Si exigimos que **solo** un tipo llegue a tres copias (el «precio de un tipo»):

| tipo exigido | suelo | ≈ |
|---|---|---|
| Q | 11/30 | 0,37 |
| d^c | 215/498 | 0,43 |
| L | 215/318 | 0,68 |
| e^c | 10/7 | 1,43 |
| **u^c** | **430/249** | **1,73** |
| Q y u^c | 83/48 | 1,73 |
| Q y e^c | 1241/726 | 1,71 |
| los cinco | 97/48 | 2,02 |

El plano óptimo fija solo **nueve** igualdades: tres de los cuatro Q, tres u^c y tres e^c. Los tres d^c y los cinco L salen **gratis**, forzados por
esas nueve.

Lectura en la idea de «precio ≤ presupuesto»:

* **Tres u^c, ellos solos, ya cuestan 430/249 ≈ 1,73 > 1,7.** Ningún vacío puede bajarlo (R580).
  Así que el punto E7 no puede dar tres familias dentro del presupuesto, sea cual sea el resto del
  espectro. Comparación con el suelo de un estado (R581): un u^c cuesta al menos 2/3 ≈ 0,67. Tres u^c
  sin solapes costarían 2; los solapes de sus momentos solo bajan esto a 1,73.
* Los e^c son el segundo tipo más caro (10/7). Al juntarlos con Q y u^c, el precio sube de 1,73 a
  2,02. Lo que cuesta, otra vez, es **hacer encajar** los tipos: e^c y u^c baratos piden Y
  distintas (como en R582 para R474).
* Los d^c y los L no cuestan nada adicional. El «leptones contra antiquarks» de R553 se concreta
  así: **antiquarks u^c contra leptones e^c**, no los dobletes.

Confianza: **comprobado por código** (búsqueda completa con un subconjunto de tipos; cada valor,
exacto).

## 5. R602 y R603: los puntos de Pati–Salam y el punto su(4)₁

En los puntos con formato de core_twenty, la carga de un peso w bajo Y es w · c (c = G⁻¹ y) y
k_Y = 2 cᵀ G c. El color es un A2 dentro de su(4) (todos son equivalentes bajo el grupo de Weyl de
su(4)) y su(2)_L es el factor de nivel 1 de core-25/27. Leemos el espectro de las dos maneras
(directa y CP-conjugada).

| punto | lectura | 1 familia | 2 familias | 3 familias |
|---|---|---|---|---|
| c52 | directa | 433/357 ≈ 1,21 | imposible | imposible |
| c52 | conjugada | imposible | imposible | imposible |
| c33 | directa | 557/399 ≈ 1,40 | imposible | imposible |
| c33 | conjugada | imposible | imposible | imposible |
| c48 | directa | 125/102 ≈ 1,23 | imposible | imposible |
| c48 | conjugada | 277/249 ≈ 1,11 | **5/3** | **239/30 ≈ 7,97** (ínfimo) |
| su(4)₁ Z6-I | directa | 77/39 ≈ 1,97 | imposible | imposible |
| su(4)₁ Z6-I | conjugada | 1679/975 ≈ 1,72 | 479/192 ≈ 2,49 | **1151/192 ≈ 6,0** |

* En c52 y c33 la imposibilidad es inmediata: hay **un** multiplete (3, 2) y ningún (3̄, 2).
  Ninguna Y da n_Q ≥ 2.
* En c48 el suelo de dos familias, 5/3, es exactamente el de la Y de Pati–Salam de R546. Sirve de
  control: la búsqueda completa no encuentra nada más barato.
* **Otros su(2)_L de nivel 1** (R602). Contamos los (3, 2) y (3̄, 2) para cada factor su(2) de cada
  punto. Solo cuatro elecciones dejan sitio a tres dobletes de quarks: c33 con el factor 7, c52
  con su(4) 1 y su(2) 3, c48 con el factor 6, y su(4)₁ con el factor 4. La búsqueda completa da tres
  familias **solo en c48 con el factor 6, en la lectura conjugada: k_Y = 53/24 ≈ 2,21**, con
  índice (4, 3, 3, 3, 3). Las otras tres no tienen ninguna Y con tres familias. Los su(2) de nivel
  3 no los miramos (con k₂ = 3 la cuenta de acoplamientos es otra).

Confianza: **comprobado por código** (búsquedas completas; cada óptimo verificado en racionales).
Hipótesis: espectros congelados de core-25/27; color dentro del su(4) indicado.

## 5b. R605: el punto D4 + E7 + E8 (trinificación)

**Los datos.** El espectro congelado de core-trinification (`core_trinification.json`) no trae la
forma invariante, que hace falta para k_Y. La recalculamos con el mismo código
(`build_trinification_data`, unos 10 minutos) y guardamos el espectro junto con la forma en
`tests/data/core30_trinification.json`. Comprobación: con esa forma, las raíces de los factores de
nivel 1 miden 2 y las del su(2)₃ miden 2/3, como debe ser. La rerun numera y conjuga los tres su(3)
de otra manera que el archivo congelado: en el nuestro, el factor 1 es el que lleva los seis
(3, 1, 1), y los factores 2 y 3 son el par con sitio para tres dobletes de quark (los «su(3) 1 y 3»
de core-trinification). Hacemos el cálculo con color = factor 2 y su(2)_L ⊂ factor 3, y al revés.
Los dos dan los mismos números. su(2)_L es el A1 de una raíz simple de su(3) (las tres raíces son
equivalentes por el grupo de Weyl, que es una simetría del espectro).

**Por qué no caben tres familias.** Hay tres (3, 2) y dos (3̄, 2). Para tener n_Q = 3, los tres
(3, 2) deben tener Y = 1/6 y ningún (3̄, 2) puede tener −1/6. Pero las filas de carga cumplen una
relación lineal: fijar los tres (3, 2) en 1/6 (y Tr Y = 0) fija uno de los (3̄, 2) en −1/6. Así que
n_Q ≤ 3 − 1 = 2 para **cualquier** Y. Es exacto (`test_r605_*`).

| caso | 1 familia | 2 familias | 3 familias |
|---|---|---|---|
| sin vacío | 9659/7581 ≈ 1,274 | **18/11 ≈ 1,636** | imposible |
| vacío R562 (Y = 0 en los 3 vevs) | 2345/1371 ≈ 1,710 | imposible | imposible |
| sin vacío, carga entera | 11/3 ≈ 3,67 | nada por debajo de 6 | imposible |
| vacío R562, carga entera | nada por debajo de 6 | imposible | imposible |

En la lectura CP-conjugada: una familia con 175/114 ≈ 1,54 sin vacío; en el vacío, ninguna.

**Lectura.** Este punto tiene la estructura de grupo que habría dado k_Y = 5/3 de forma automática
(tres su(3)₁), pero el espectro no tiene familias de trinificación (R561), y ahora sabemos que
tampoco da tres familias del Modelo Estándar con ninguna Y. Sin vacío, dos familias caben dentro
del presupuesto (18/11 ≈ 1,64), pero el único vacío que conocemos (R562) las mata, y la
cuantización de la carga también.

Confianza: **comprobado por código** (búsquedas completas, óptimos reverificados en racionales).
Hipótesis: el espectro sin χ de core-trinification (que tiene sus propias preguntas abiertas, R555)
y su vacío R562.

## 6. R604: cuantización de la carga

**Por qué hace falta.** Nunca se ha visto una partícula libre con carga eléctrica fraccionaria
(las búsquedas llegan a cargas de 1/3 o menos). Un estado sin color y sin ningún grupo oculto no
puede quedar confinado: si es ligero, su carga Q = T₃ + Y tiene que ser entera. Los estados con
grupos ocultos pueden quedar confinados (como los quarks en los protones), así que no los
contamos. La condición es **conservadora**: un vacío que rompa grupos ocultos libera más estados y
añade más condiciones. Una salvedad: un vacío también puede dar masa a algunos de esos singletes, y
entonces su carga deja de importar. En ese sentido, R604 es un suelo para los vacíos que dejan
ligeros los singletes libres, no para todos.

**El método: una red.** En el punto E7 hay 53 multipletes libres sin color, pero sus filas de carga
solo generan un subespacio W de dimensión 10 dentro del espacio de Y (de dimensión 18), y la
dirección de Tr Y cae dentro de W. Fijar sus cargas en valores permitidos (enteros para los
singletes de su(2)_L, semienteros para los dobletes, porque Q = ±1/2 + Y) es elegir un punto de una
red en W. Para cada punto de la red, el mínimo de k_Y ya está fijado por la parte de W:

  k_Y ≥ qᵀ H⁻¹ q,

donde q son las cargas de 10 multipletes que forman una base y H es su matriz de productos
escalares. Así que basta con:

1. enumerar los puntos de la red con qᵀ H⁻¹ q por debajo del mejor valor (algoritmo de
   Fincke–Pohst; por debajo de k_Y = 12 hay 5271, y solo 312 dan cargas permitidas a los 53
   multipletes y cumplen Tr Y = 0);
2. para cada uno, hacer la búsqueda de planos de la sección 2 con esas 10 cargas fijadas.

Es exacto y completo por debajo del tope (12).

**Resultados.**

| punto | familias | sin cuantizar | con carga entera en singletes libres |
|---|---|---|---|
| E7 | 1 | 293/246 ≈ 1,19 | **5/3** |
| E7 | 2 | 169/96 ≈ 1,76 | 8/3 ≈ 2,67 |
| E7 | 3 | 97/48 ≈ 2,02 | **20/3 ≈ 6,67** |
| c48 (conjugada) | 1 | 277/249 ≈ 1,11 | 29/10 = 2,9 |
| c48 (conjugada) | 2 | 5/3 | > 3 (nada por debajo del tope 3) |

* La versión «all» (también tripletes de color libres, con Q + trialidad/3 entero) da los mismos
  suelos: 5/3 con una familia y 20/3 con tres.
* Curiosidad: 20/3 ≈ 6,67 es el mismo valor que daba el vacío de R524 (k_Y ≈ 6,67). No hemos
  comprobado si es la misma Y.
* **Una familia con k_Y = 5/3 y cargas enteras** en el punto E7: índice (2, 1, 5, 4, 1). Es el
  único resultado dentro del presupuesto con cargas enteras. Tiene un d^c y un L de más, y no está
  en un vacío comprobado.

**Qué dice esto.** Los suelos «sin cuantizar» de R600–R603 son cotas inferiores válidas para todo
vacío. Pero las Y que los alcanzan dejan **partículas libres con carga fraccionaria**, que están
excluidas experimentalmente si son ligeras. Si se exige carga entera, el punto E7 con tres familias
queda en k_Y ≥ 20/3, muy lejos de los datos. Lo dejamos marcado como pregunta abierta: los
estados fraccionarios podrían ganar masa en el vacío, y entonces vale el suelo de 97/48.

Confianza: **comprobado por código** (`quant_floor`: enumeración exacta de la red y búsqueda de
planos completa; cada óptimo, reverificado en racionales con `verify`). Hipótesis: la lista de
estados «libres» de la sección 2.

## 7. Qué es conocido y qué es nuestro

**Conocido:** la normalización k_Y y su papel en la unificación en cuerdas (Ibáñez, Phys. Lett.
B318 (1993) 73; Dienes, Phys. Rep. 287 (1997) 447, hep-th/9602045; no releídos); que las cargas
eléctricas fraccionarias libres están excluidas por las búsquedas de partículas fraccionarias
(Perl et al., arXiv:0906.3891; no releído); la técnica de ramificación y poda.

**Nuestro:** la reducción exacta del mínimo de k_Y con índice con signo a un mínimo sobre planos
cerrados, la búsqueda completa y sus resultados en los seis puntos, y la anatomía del precio
(tres u^c bastan para salirse del presupuesto en el punto E7).

## 8. Lo que no está hecho

* Suelos con su(3)_c o su(2)_L diagonales (niveles más altos): cambian k₃, k₂ y el presupuesto.
* El suelo exacto de 1 familia en el punto E7 en aritmética racional (la búsqueda exacta pasa de
  30 minutos; la de coma flotante sí terminó y su óptimo se verificó en racionales).
* El punto E8 y los otros puntos con color de nivel 1 de R520.
* SU(2)_L dentro de su(6)₁ en el punto D4 + E7 + E8.

## Siguiente paso

1. Llevar el mismo cálculo a los otros puntos con color de nivel 1 de R520 (A2² + D4 + E6 + E8,
   A1 + D4 + E6 + E8, …): cada punto tarda minutos.
2. Buscar puntos donde **tres u^c** quepan baratos: el criterio de R601 (precio de los u^c solos
   ≤ 1,7) se puede calcular en segundos y sirve de filtro rápido para nuevos puntos.
