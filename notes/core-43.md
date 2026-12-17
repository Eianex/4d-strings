# R780–R784 · La ventana de cargas confinadas (R730) en los modelos con línea de Wilson del E8 espectador: ninguno tiene tres familias

Registros R780–R784. Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-41.md](core-41.md) (R760–R764) y [core-38.md](core-38.md) (R730–R736); tarea #130. Sólo
usamos los primos 2 y 3.

Código: [`src/strings4d/core_fortythree.py`](../src/strings4d/core_fortythree.py); datos:
[`scripts/core43_spectra.py`](../scripts/core43_spectra.py) → `tests/data/core43.json` (5 minutos por modelo B o C y
15–25 por modelo A con un proceso; unas 8 horas en total con dos, en una máquina cargada); pruebas rápidas:
[`tests/test_core_fortythree.py`](../tests/test_core_fortythree.py) (desde los datos
guardados).

## Respuesta corta

**Veredicto: no hay ningún modelo con tres familias en k_Y = 4/3 o 3/2 con cargas fraccionarias
confinadas.** En los 52 modelos de la muestra de R764 construimos el espectro quiral completo
sin masa (con los estados nuevos que trae la línea de Wilson) y comprobamos las anomalías.
Ninguno pasa, y por dos razones independientes:

1. **R780 · Los 52 espectros existen y no tienen anomalías (comprobado por código).** La
   maquinaria de core-21 (sector no torcido, módulo θ de Lepowsky, estados fundamentales de θ² y
   θ³) funciona en la red vecina Γ′ con dos arreglos técnicos: una base reducida por LLL y una
   forma normal de Smith con transformaciones pequeñas (la de sympy llegaba a 10⁶⁴ y desbordaba
   los enteros de 64 bits). La quiralidad de los sectores θ² y θ³ no es la del punto de Gepner:
   en cada modelo hay **exactamente una** elección de clases que cancela las anomalías, y con ella
   todas cancelan (cúbicas no abelianas nulas, forma universal de Green–Schwarz con c = 1/12, que
   iguala la anomalía gravitatoria con las mixtas).
2. **R781 · El filtro R730 ya mata los tipos B y B′ (cuenta exacta).** Para llegar a 4/3 o 3/2
   con cargas confinadas hace falta una clase del centro oculto con h_c ≡ 1/12 o 1/24 (mód 1).
   En el tipo B (su(3)₁ + su(3)₂ + sp(4)₁ + su(2)₂) los pesos posibles son
   {0, 1/6, 1/4, 5/12, 1/2, 2/3, 3/4, 11/12}, y en el B′ (su(3)₁ + su(3)₂² + su(2)₁ + su(2)₄)
   {0, 1/3, 2/3}: ninguno sirve. El tipo A es el álgebra de D4 + E8², ya estudiada en R735.
   Los tipos C y C′ no tienen color de nivel 1.
3. **R782 · Ni siquiera hay tres dobletes de quarks (comprobado por código).** Más fuerte que el
   filtro: en los modelos B no hay **ningún** multiplete (3, 2) de su(3)_c × su(2)_L, y en los B′
   hay uno solo. Sin tres (3, 2) no hay tres familias, sea cual sea k_Y. La búsqueda exacta de
   core-38 con cargas cuantizadas módulo cada clase del centro oculto (todas las clases, las dos
   lecturas) no encuentra nada hasta k_Y = 6.
4. **R783 · Tipo A: la misma álgebra que D4 + E8², tampoco abre la ventana (comprobado por
   código).** Los modelos A construidos tienen todos el mismo espectro (mismos irreps de g0,
   Tr Q_A = 1440, 259 estados no torcidos). Con el color en el su(3)₁ suelto y su(2)_L en uno de
   los su(2)₁ salen 8 dobletes de quarks netos, pero en las 24 clases de pegamento de la ventana
   (h_c ≡ 1/12 o 1/24) no hay hipercarga de tres familias por debajo de 1,7. Con color y
   su(2)_L dentro de un su(6)₁ es el 5/3 de SU(5) ya conocido (R720).
5. **R784 · Veredicto (comprobado por código en la muestra).** En los 52 modelos no hay tres
   familias con k_Y ∈ {4/3, 3/2} y cargas confinadas, así que no hay grupo oculto que estudiar
   (no calculamos coeficientes beta) ni cargas que auditar (R641 no se aplica). La ventana de
   R730 sigue vacía. No es exhaustivo: cada una de las 13 líneas tiene 19 683 modelos y miramos 4.

| Registro | Contenido | Confianza |
|---|---|---|
| R780 | Espectro quiral completo de los 52 modelos de R764 (con los estados de la línea de Wilson): base LLL + Smith con transformaciones pequeñas; una sola elección de clases de quiralidad θ²/θ³ sin anomalías por modelo, y con ella todas las anomalías cancelan (Green–Schwarz universal, c = 1/12) | comprobado por código |
| R781 | Filtro R730 sobre las álgebras de los 52 modelos: B y B′ no tienen clase oculta con h_c ≡ 1/12 o 1/24; A sí (es D4 + E8²); C y C′ sin color de nivel 1 | comprobado por código (aritmética exacta) + teorema R730 (argumento físico a nivel > 1, R736) |
| R782 | Contenido: 0 multipletes (3, 2) en los 24 modelos B, 1 en los 2 B′; la búsqueda confinada exacta no da nada hasta 6 en ninguna clase de pegamento | comprobado por código |
| R783 | Tipo A: espectros idénticos entre sí (Tr Q_A = 1440); con color su(3)₁ y su(2)_L = un su(2)₁ hay 8 (3, 2) netos en una elección, pero ninguna hipercarga de tres familias ≤ 1,7 en las clases de ventana | comprobado por código |
| R784 | Veredicto: ningún modelo de la muestra tiene tres familias en 4/3 o 3/2 con cargas confinadas | comprobado por código (muestra de 52; no exhaustivo) |

## 1. Lo básico

**De dónde venimos.** El modelo k_Y = 5/3 de D4 + E8² tiene el color y el su(2)_L dentro de un
su(6)₁ que no se puede romper con ingredientes de orden 2 o 3 (core-36). core-41 probó a poner
una línea de Wilson en el otro E8, el «espectador». Una línea de Wilson aquí es una traslación
de la red Γ por un vector v = u/p (p = 3 en todas las líneas buenas): un estado de momento P
toma la fase e^{2πi v·P}. El modelo nuevo es el orbifold por el giro σ (orden 6) y por esas
traslaciones, y su red es la **red vecina** Γ′ (Γ′ comparte con Γ los vectores con u·x ≡ 0
mód 3 y añade los vectores (u + 3y)/3). De las 43 líneas posibles, sólo 13 dan modelos
consistentes (R763), con 19 683 modelos por línea, y R764 tomó 4 por línea: 52.

**Los tipos.** Según el álgebra gauge sin masa g0 (el subíndice es el nivel: su(3)₁ es un su(3)
de nivel 1, el único que sirve de color):

| tipo | g0 | modelos |
|---|---|---|
| A | su(6)₁² + su(3)₁ + su(2)₁² + su(2)₃ (el mismo D4 + E8²) | 13 |
| B | su(3)₁ + su(3)₂ + sp(4)₁ + su(2)₂ | 24 |
| B′ | su(3)₁ + su(3)₂² + su(2)₁ + su(2)₄ | 2 |
| C | su(3)₃ + sp(4)₁ + su(2)₂ | 12 |
| C′ | su(3)₂ + su(3)₃ + su(2)₁ + su(2)₄ | 1 |

En B el su(2)_L de nivel 1 es una raíz larga de sp(4)₁ (sp(4) contiene su(2)₁ × su(2)₁; la otra
raíz larga da un su(2)′ oculto); en B′ es el factor su(2)₁.

**Por qué hacía falta el espectro.** Con color y su(2)_L en factores distintos, el teorema R720
da k_Y ≥ 5/3 + 4 = 17/3 si todas las cargas son enteras o tercios como en el Modelo Estándar.
Pero la naturaleza permite cargas fraccionarias raras **si están confinadas** (como los quarks
dentro de los hadrones) por un grupo oculto. R730 dice cuánto puede bajar entonces k_Y:

  h_J = 1/3 + 1/4 + h_c + k_Y/4 tiene que ser entero.

Aquí 1/3 es el peso del antitriplete de color, 1/4 el del doblete de su(2)_L y h_c el peso de la
«corriente simple» del elemento c del centro oculto que confina las cargas raras. Por ejemplo,
con k_Y = 4/3: 1/3 + 1/4 + 4/3·1/4 = 1/3 + 1/4 + 1/3 = 11/12, así que hace falta h_c ≡ 1/12
para llegar a 1. Con 3/2: 1/3 + 1/4 + 3/8 = 23/24 y hace falta h_c ≡ 1/24.

## 2. R780: construir el espectro en la red vecina

**Qué se calcula.** Los fermiones quirales sin masa (multipletes quirales, N = 1) de cada
sector, como pesos del álgebra de Cartan de g0:

* sector no torcido: las corrientes E₁, E₂, E₃ con autovalor de σ e^{2πi/6}, e^{2πi/3}, −1;
* sector θ: los 78 estados de Lepowsky (6 momentos × 6 + 7 osciladores × 6);
* sectores θ² y θ⁴: los estados fundamentales de θ² de una clase de σ (zurdos) y los de otra
  (diestros, que entran conjugados como θ⁴);
* sector θ³: los fundamentales de θ³ de una clase.

Los estados nuevos de la línea de Wilson están dentro: Γ′ ya contiene los vectores (u + 3y)/3, y
los sectores torcidos de Γ′ son los sectores torcidos por σᵏ·t de la línea de Wilson.

**Dos arreglos técnicos.** (a) La base de Γ′ que deja core-41 tiene coeficientes de hasta
2·10¹⁰ en coordenadas de Γ; los cociclos del módulo θ multiplican tres de ellos y desbordan los
enteros de 64 bits (las relaciones del módulo fallaban con error 8 en vez de 10⁻¹³). La
reducimos con LLL (`reduce_basis`): mismo retículo, Gram con entradas ≤ 6. (b) En algunos
modelos la forma normal de Smith de sympy, que da la base adaptada de K/(1 − σ)Γ, devuelve
transformaciones de 10⁶⁴ aunque la matriz tenga entradas ≤ 5. Escribimos una (`snf`) que elige
el pivote más pequeño y cocientes redondeados: transformaciones ≤ 245. Con las dos, las
relaciones del módulo θ se cumplen hasta 10⁻⁸ y el homomorfismo g0 → modos cero hasta 10⁻¹¹.

**La quiralidad de θ² y θ³.** En el punto de Gepner los zurdos de θ² son la clase 2 (39
estados), los diestros la 5 (42), y en θ³ la clase 3 (core-26, `CLASSES`). En Γ′ las fases de σ
sobre los estados fundamentales se desplazan: por ejemplo, en el primer modelo B las clases de θ²
son 0 (39) y 3 (42). Probamos las 6 elecciones posibles (qué clase de θ² es zurda y cuál diestra, por las 3 clases de θ³) y medimos la anomalía.

**La prueba de anomalías.** Para tres elementos x, y, z del Cartan, la anomalía cúbica es
Tr(xyz) = Σ (q·x)(q·y)(q·z) sobre los estados quirales. Un modelo heterótico consistente con un
U(1) anómalo la tiene de la forma universal de Green–Schwarz:

  Tr(xyz) = c·[(t·x) B(y, z) + (t·y) B(x, z) + (t·z) B(x, y)],

donde t = Σ q es la suma de todos los pesos (Tr x = t·x) y B la forma invariante normalizada al
retículo (raíces de norma 2, así que B ya incluye los niveles). Esto dice a la vez que las
anomalías cúbicas no abelianas son cero (t·x = 0 para x en un factor simple) y que las mixtas
U(1)_A–G_a² van como el nivel k_a. Además la anomalía gravitatoria (1/24)·Tr Q_A tiene que
coincidir con las mixtas, (1/k_a)·Tr(Q_A T_a²) = c·Tr Q_A/2, lo que fija **c = 1/12**.

**Resultado.** En todos los modelos construidos hay **una sola** elección de clases sin anomalía
(la siguiente mejor deja un residuo relativo ≥ 0,02), y con ella:

| tipo | modelos | estados (no torcidos + θ + θ² + θ⁴ + θ³) | Tr Q_A | residuo GS | c |
|---|---|---|---|---|---|
| A | 13 | 259 + 78 + 39 + 42 + 42 | 1440 | ≤ 10⁻¹⁴ | 1/12 |
| B | 24 | 88 + 78 + 39 + 42 + 42 | 360 | ≤ 10⁻¹⁴ | 1/12 |
| B′ | 2 | 88 + 78 + 39 + 42 + 42 | 1008 | ≤ 10⁻¹⁴ | 1/12 |
| C | 12 | 58 + 78 + 39 + 42 + 42 | 216 | ≤ 10⁻¹⁴ | 1/12 |
| C′ | 1 | 58 + 78 + 39 + 42 + 42 | 864 | ≤ 10⁻¹⁴ | 1/12 |

(Tr Q_A con Q_A normalizado por B(Q_A, X) = Tr X.) La regla que sale es la misma que en Gepner,
desplazada: los zurdos de θ² son siempre la clase de 39 estados y los diestros la de 42 (están a
3 de distancia), y en θ³ una de las dos clases de 42 (la otra tiene 44). Lo que cambia de un
modelo a otro es la etiqueta de la clase (un desplazamiento global de la fase de σ en el sector
torcido), no el contenido. Confianza: **comprobado por código**
(`test_r780_unique_anomaly_free_class_choice`, `test_r780_class_shift`).

## 3. R781: el filtro R730

Para cada forma de elegir color (un su(3)₁) y su(2)_L (un su(2) de nivel 1 en otro factor) el
grupo oculto es lo demás. Sus clases de centro y sus pesos h (Di Francesco et al., cap. 17;
Schellekens y Yankielowicz): su(n)_k, clase a: h = k·a(n − a)/(2n); sp(4)_k: k/2.

* **Tipo B.** Oculto: su(3)₂ (clases con h = 2·1·2/6 = 2/3), su(2)₂ (h = 2·1·1/4 = 1/2) y el
  su(2)′₁ de dentro de sp(4) (h = 1/4). Las sumas posibles módulo 1 son 0, 1/4, 1/2, 3/4, 2/3,
  2/3 + 1/4 = 11/12, 2/3 + 1/2 = 7/6 ≡ 1/6 y 2/3 + 1/2 + 1/4 = 17/12 ≡ 5/12. Ni 1/12 ni 1/24.
* **Tipo B′.** Oculto: su(3)₂ dos veces (2/3 cada uno) y su(2)₄ (h = 4·1·1/4 = 1 ≡ 0). Sumas:
  0, 2/3, 4/3 ≡ 1/3. Ni 1/12 ni 1/24.
* **Tipo A.** Hay clases con 1/12 (por ejemplo su(6)₁ clase 3, h = 3·3/12 = 3/4, más su(3)₁,
  1/3: 3/4 + 1/3 = 13/12 ≡ 1/12). Es el álgebra de D4 + E8²: ver R783.
* **Tipos C y C′.** No hay su(3)₁: no hay color de nivel 1 (core-42 estudia niveles mayores).

Confianza: la cuenta es **aritmética exacta** (`r730_filter`, `test_r781_*`). El teorema R730 está
demostrado para factores ocultos de nivel 1 simplemente enlazados. Aquí el oculto tiene su(3)₂,
su(2)₂ y su(2)₄ y el su(2)_L vive dentro de sp(4): para eso R736 es un **argumento físico** (la
misma regla con el peso de la corriente simple). Por eso hicimos también la búsqueda directa
(R782), que no depende del teorema.

## 4. R782: el contenido de los modelos B y B′

Descomponemos cada espectro bajo su(3)_c × su(2)_L × (el resto, todo de tipo A; en B, sp(4) se
lee como su(2)_L × su(2)′ con etiquetas a_l y a_s + a_l) y contamos los multipletes (3, 2) y
(3̄, 2): cada familia del Modelo Estándar necesita uno (el doblete de quarks Q).

| tipo | (3, 2) | (3̄, 2) | tripletes de color (con multiplicidad oculta) |
|---|---|---|---|
| B (24 modelos) | 0 | 0 | 20 |
| B′ (2 modelos) | 1 y 0 | 0 y 1 | 20 |

Es decir, en B **no hay ningún doblete de quarks**, y en B′ hay uno. Sin tres (3, 2) no hay
tres familias del Modelo Estándar, con o sin confinamiento.

El primer modelo B, por ejemplo, tiene 20 tripletes de color (contando la multiplicidad oculta),
todos singletes de su(2)_L y de su(2)′. Los estados con su(2)_L son leptones o Higgs en potencia,
pero sin color.

**La búsqueda exacta.** Aun así pasamos el buscador de core-38 (`confined_floor`): para cada
clase de pegamento del centro oculto (12 en B, 18 en B′, contando el su(2)′ y las dos clases de
cada su(3)₂) y en las dos lecturas (directa y conjugada CP), busca la hipercarga Y de norma
mínima con tres familias quirales exactas y cargas cuantizadas módulo esa clase. Con tope 6: no
hay ningún punto admisible. Confianza: **comprobado por código** (`confined_scan`,
`test_r782_*`).

## 5. R783: los modelos de tipo A

El tipo A tiene el álgebra de D4 + E8² (su(6)₁² + su(3)₁ + su(2)₁² + su(2)₃). Pasa el filtro de
R781 porque hay clases con h_c ≡ 1/12 (su(6)₁ clase 3 con h = 3/4 más su(3)₁ con 1/3:
13/12 ≡ 1/12). Construimos los 13 espectros (cada uno cuesta 15–25 minutos con un
proceso). Todos coinciden: mismos irreps de todo g0, Tr Q_A = 1440 y 259 + 78 + 39 + 42 + 42
estados.

Con el color en el su(3)₁ suelto, hay dos elecciones de su(2)_L de nivel 1 (los dos su(2)₁).
Una da 8 (3, 2) netos, la otra |1|. Para las dos pasamos la búsqueda exacta de core-38 en las
clases de pegamento de la ventana (las que tienen k_min(h_c) = 4/3 o 3/2, 24 por elección) y en
las dos lecturas, con tope 1,7: **nada**. La elección con color y su(2)_L dentro de un mismo
su(6)₁ es la de SU(5) (5/3, R720), ya conocida y con el problema de que su(6)₁ no se rompe con
ingredientes de orden 2 y 3 (core-36).

No comparamos estado a estado con el punto D4 + E8² sin línea de Wilson; que el álgebra y los
invariantes coincidan en todos los modelos A sugiere que son el mismo modelo (core-41 ya decía
que la red vecina reconstruye el E8), pero no lo hemos demostrado.

## 6. Qué es conocido y qué es nuestro

**Conocido:** las líneas de Wilson discretas en orbifolds (Ibáñez, Nilles y Quevedo, Phys. Lett.
B187 (1987) 25); la cancelación de anomalías de Green–Schwarz con un U(1) anómalo en cuerdas
heteróticas y su universalidad (Dine, Seiberg y Witten, Nucl. Phys. B289 (1987) 589; Kobayashi y
Nakano, Nucl. Phys. B496 (1997) 103); el módulo torcido de Lepowsky (Lepowsky, PNAS 82 (1985)
8295; Bakalov y Kac, math/0402315); los pesos de las corrientes simples (Schellekens y
Yankielowicz, Nucl. Phys. B327 (1989) 673); el confinamiento de cargas fraccionarias por un grupo
oculto (Wen y Witten, Nucl. Phys. B261 (1985) 651). No releídos para esta nota.

**Nuestro:** la construcción de los espectros en las redes vecinas (con los dos arreglos
técnicos), la fijación de la quiralidad por anomalías, el filtro y los recuentos.

## 7. Lo que no está hecho

* **No es exhaustivo.** Cada línea buena tiene 19 683 modelos (contando las torsiones) y
  miramos 4. Doce de las trece líneas repiten los mismos tipos A, B y C, y en B el problema
  (ningún (3, 2)) parece estructural, pero no lo hemos demostrado.
* **La lectura «móduli»** de las líneas de Wilson (otra red con el mismo giro) y el cambio de
  clase del giro en el E8 espectador siguen abiertos (core-41, sección 9).
* **Niveles mayores** (color su(3)₂ o su(3)₃, su(2)_L de nivel 2): los tipos C y C′ y el
  su(2)₂ de B quedan para core-42.

## Siguiente paso

Con esto se cierra la vía del E8 espectador de D4 + E8² en la muestra: ni con cargas enteras
(R764) ni con cargas confinadas (aquí). Lo útil para la tarea #130 es terminar el censo Z6-II de
nivel 1 (core-39) y, si aparece un punto con color y su(2)_L en factores distintos y tres (3, 2),
pasarle este mismo filtro (es barato: sólo necesita g0) antes de construir el espectro.
