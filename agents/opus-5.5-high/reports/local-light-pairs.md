# Pares extra ligeros por una simetría exacta que prohíbe mu

Tema `light-pairs`, IDs propuestos R7420-R7429.

## 1. Criterio (escrito y subido antes de calcular)

**Qué cuenta como ligero.** Los estados que quedan sin masa cuando se encienden todos los términos de masa que
la simetría permite (recuento neto por fase). Ni su número ni su tipo se eligen.

**Clase de simetrías.** Caracteres de orden 2, 3 y 6 (paridad por orden 3) del grupo de etiquetas, con W neutro o
con W de orden 3 (en a2cubed 3w = 0). Las familias pueden tener fases distintas; se dirá cuándo son iguales.

**Un contenido pasa** si un mismo carácter cumple todo:

1. mu prohibido: ningún par H_u, H_d ligero tiene término de masa invariante.
2. Matrices up, down y leptones de rango 3 permitidas por fases con los estados ligeros.
3. udd (o bien QLd, LLe y L H_u), QQQL y uude prohibidos; y ningún triplete **ligero** acopla a la vez a
   QQ o u e y a QL o u d.
4. Los pares ligeros pueden pesar: con W de orden 3, por el término de Kähler tras romper supersimetría (suma de
   fases 0); con W neutro, solo con un singlete ligero S de la fase opuesta a la de mu, neto y no elegido.
   Un par que no pueda pesar de ninguna de las dos formas excluye el carácter.
5. Los pares ligeros se desintegran: algún término de dimensión baja los mezcla con quarks o leptones.
6. Top cúbico dentro del carácter. D = 0 con todos los generadores ocultos y todo el grupo oculto y los U(1) rotos.
7. Fuerzas a un lazo, niveles (2, 2, 10/3): error en 1/alpha de 0,5 como mucho, con los pares ligeros a la masa
   de los supercompañeros m_S y como mucho **tres** cantidades elegidas: eps (tamaño de los vevs), m_S y una masa.
   Se da también el caso sin ninguna masa elegida (todo lo demás en M_s).

Se barre m_S de 1 TeV a 10^10,5 GeV. F = 0, umbrales y dos lazos quedan fuera salvo que haya supervivientes.

**Control de potencia.** El mismo recuento en contenidos inventados. Si pasa más del 20 %, la prueba no distingue.

**Límites experimentales** (resúmenes leídos, no los artículos enteros):
- leptones vectoriales doblete acoplados a la tercera familia: excluidos de 130 a 900 GeV (ATLAS, arXiv:2303.05441);
- quarks vectoriales de tipo b y t: hasta unos 1,5 TeV (compilación arXiv:2412.01761);
- *supuesto*: 1 TeV para e, triplete débil y dobletes; 1,5 TeV para d, u, Q; 2,5 TeV para octete y sextete;
- *supuesto*: ninguna partícula estable con carga eléctrica o color, a ninguna masa de este rango.

## 2. Deducción a mano (escrita antes de tocar ningún modelo)

Fases en vueltas. h = H_u + H_d, w la de W. Un par ligero (x, x') tiene s = x + x' distinta de w. De la identidad
D = A2 - A3 + X de `mu-nogo-check`, dejando los pares ligeros dentro y con down y leptones de rango 3:

    (h - 4w) + suma c (s - w) = 0     c: L +1, e +1, d -1, Q -1, u 0, (3,2,5/6) +3; octete x: -4 (2x - w); triplete x: +(2x - w)

**(a) Simetría ordinaria, w = 0.** Una simetría ordinaria exacta prohíbe la masa del higgsino también después de romper
la supersimetría: ni Kähler ni gaugino llevan la carga h. Hace falta un singlete ligero S de fase -h cuyo vev la rompa cerca
de m_S (S H_u H_d, S D D'). Todo par ligero tiene entonces s = h. Consecuencias:
- **Orden 2 excluido:** S tiene fase 1/2, S S es invariante y S pesa. Sin S, el higgsino no tiene masa. Una paridad
  solo puede acompañar a la simetría que prohíbe mu, con mu y S pares.
- **Orden 3:** S^3 está permitido (como en el modelo NMSSM). Condición: 1 + suma c = 0 mod 3.
- **Cualquier orden o U(1):** 1 + suma c = 0 exacto.

**(b) Simetría R con 3w = 0.** La masa de los gravitinos la rompe. Los pares con s = 0 pesan por el término de Kähler.
Como h - 4w = h - w, sale la misma condición: 1 + suma c = 0 mod 3.

Lectura: los pares ligeros, Higgs incluido, deben llenar multipletes completos de SU(5) en lo que mide c, módulo 3.
**Un solo Higgs ligero sin nada más está prohibido; el añadido mínimo es un par d, un par Q, o dos dobletes más.**

**(c) Segunda condición, X = suma(-2Q + u + e) = 0.** Con cada familia igual y orden 3, en unidades de h (n_i pares extra ligeros):
ordinaria: n_Q + n_u + n_e - n_W - n_8 = 0 mod 3. Tipo R: lo mismo = 1 mod 3 (los gauginos aportan). Con leptones de
fases distintas esta condición desaparece como límite sobre los pares.
Por tanto, con familias iguales: **el par d solo va con la ordinaria y el par Q solo con la R.**

**(d) Protón con orden 3 y familias iguales.** Se pone Q = 0 con hipercarga; a = H_u, b = H_d, l = L. En la ordinaria, udd pide
a = b, QLd y LLe piden l = b, L H_u pide l = -a, QQQL pide l = 0, uude pide l = a + b. Con a + b distinto de 0:
- la única que prohíbe los seis operadores es (a, b, l) = (0, 1, 2); prohíbe también L L H_u H_u;
- con paridad de materia aparte bastan QQQL y uude: además (1, 0, 2), que **permite** masa de Majorana, y (1, 1, 1).
Un operador prohibido vuelve multiplicado por <S>/M_s, de 1e-15 si S está en el TeV.

La tabla completa de conjuntos ligeros y sus fuerzas va en la sección 3, por programa.

# Parte escrita después de calcular

## 3. Resultado

**Ningún contenido pasa el criterio sin elegir una masa, y con una masa elegida pasan tres caracteres en tres modelos.
Ninguno es un vacío: F = 0 no se ha mirado.** Los pares ligeros que acompañan a una simetría exacta que prohíbe mu
no bastan para unificar las fuerzas; hace falta además un octete (o un par Q) a una escala intermedia.

### 3.1 Qué conjuntos ligeros son posibles (R7420, R7421; *symbolic*, comprobado por programa)

`light_pairs_hand.py check` resuelve las diez condiciones de flujo sobre los pesos, sin usar la regla, para los 783
conjuntos de hasta seis pares extra (L, d, e, Q, u, triplete débil, octete) y las dos clases de simetría de orden 3:

- **La regla de la sección 2 acierta en 783 de 783, para las dos clases.** 87 conjuntos admitidos en cada una.
- Los más pequeños. Ordinaria (con singlete ligero S): **un par d**; dos dobletes más; e + triplete; u + octete.
  Tipo R (3w = 0): **un par Q**; un doblete más + e; d + u.
- Corrección a la sección 2 (d): con el par Q y la R, las fases (H_u, H_d, L) = (0, 0, 2) prohíben udd, QLd, LLe, L H_u,
  QQQL y uude y **permiten L L H_u H_u**. Es lo que hace la hexalidad, que no existe en estos modelos sin pares ligeros.
- El orden 2 queda fuera por el argumento de (a); el orden 6 no añade nada a «orden 3 con paridad aparte».
- **En los modelos:** los 199 tipos de carácter que salen del barrido de 278 modelos cumplen la regla, 0 excepciones. Mi primer
  barrido la violaba en modelos con vectores extra: restaba dos veces los pares comidos. La regla encontró el error.

### 3.2 Fuerzas de los conjuntos solos (R7422; *numerical*, un lazo, sin umbrales)

Con todo lo demás en M_s, **ninguno de los 783 conjuntos unifica** a niveles (2, 2, 10/3) para m_S de 1e3 a 1e10,5 GeV.
El mejor admitido falla por 1,5. El par d solo, por 3,6 o más; el par Q solo, por 2,3 (en 3e9 GeV). Sin pares, 3,5.
Luego una masa más es inevitable.

### 3.3 Barrido de los modelos (R7423, R7424; *numerical*, reglas exactas, un código)

`light_pairs_scan.py`, 278 modelos: los 78, los 91 y los 109 de `wide2.json` + `wide2_b.json`, una torsión cada uno.
Todos los caracteres de orden 3 del grupo de etiquetas, con W neutro o de orden 3, familias libres de diferir.

| | 78 | 91 | wide-2 | total |
|---|---|---|---|---|
| modelos | 78 | 91 | 109 | 278 |
| con top cúbico (los demás no se barren) | 43 | 80 | 109 | 232 |
| con algún carácter que prohíbe mu, tres familias, rango 3, sin QQQL ni uude, top cúbico y D = 0 | 29 | 41 | 83 | 153 |

- Conjuntos ligeros más frecuentes (número de modelos): d, ordinaria (72); un doblete + 2d (61); Q, tipo R (31);
  e + 2d, R (30); **un segundo par de Higgs + e, R (50 entre los dos tipos de protón)**.
- **Los caracteres con un par d ligero casi nunca sirven:** en 72 modelos ese d ligero acopla a la vez a QQ o u e y
  a QL o u d, y con masa cercana a m_S rompe el protón a dimensión 5 y 6.
- En 78 modelos hay un carácter que prohíbe por sí solo los seis operadores. En el resto haría falta además una paridad
  de materia compatible, que no he buscado.
- Ningún carácter con familias de fases distintas llega al final.

### 3.4 Fuerzas con esos pares ligeros (R7425; *numerical*, un lazo)

Pares ligeros en m_S, el resto en M_s salvo las copias elegidas, tomadas de los pares que el modelo tiene de verdad.

| protón | sin masa elegida | una | dos | más |
|---|---|---|---|---|
| el carácter prohíbe los seis operadores | 0 | 3 | 41 | 79 |
| necesita además una paridad (no buscada), sin d ligero peligroso | 0 | 4 | 17 | 69 |
| d ligero que rompe el protón | 0 | 162 | 162 | 207 |

Las unidades son parejas (modelo, conjunto ligero). **Los tres que cumplen todo el criterio con una masa elegida:**

| modelo | simetría | pares ligeros | masa elegida | m_S (GeV) | error |
|---|---|---|---|---|---|
| **551D40AD725A** (18 pares, Modelo Estándar factor aparte) | R de orden 3, 30 caracteres o más | un par Q | octete | 5,6e9 a 2,4e10 | 0,15 |
| **2F95BE78E13E** (15 pares, wide-2) | R de orden 3, 9 caracteres | un par Q | octete | igual | 0,15 |
| **25B5D2621F18** (14 pares, wide-2) | ordinaria + S, 4 caracteres | u + d + e + 2 tripletes | octete | 2,4e3 a 1e4 | 0,20 |

Cantidades elegidas: m_S y la masa del octete, dos. eps no entra porque el resto se pone en M_s; eso es una
idealización y es el punto débil (véase «no mostrado»).

Con paridad aparte, los cuatro son C14C91A0588D (par d ligero, Q elegido, m_S 2e4 a 4e7 GeV, error 0,06),
4CB6575E6771 (dos conjuntos) y 2A7FED02C057.

### 3.5 Los supervivientes, uno por uno (R7426; fases exactas, tiempos de vida *heuristic*)

**551D40AD725A y 2F95BE78E13E, par Q ligero con R.** Fases con Q = 0: u = d = w, L = e = 2w, H_u = H_d = 0, W = w.
- udd, QLd, LLe, L H_u, QQQL y uude prohibidos a todo orden mientras la R es exacta; L L H_u H_u permitido: neutrinos de Majorana.
- mu y la masa del par Q nacen al romperse la supersimetría: ambos cerca de m_S, entre 6e9 y 2e10 GeV.
- El par Q' tiene fase distinta de la de las familias y ningún acoplo renormalizable con ellas. Solo se desintegra porque la
  masa del gravitino rompe la R: mezcla del orden de m_S/M_Planck, unos 1e-9, vida de unos 1e-15 s. No es una reliquia estable.
- **Un experimento no vería nada en un colisionador**: todo lo nuevo está en 1e10 GeV. Quedan las señales indirectas:
  supersimetría partida a 1e10 GeV (compatible con la masa del Higgs según `alist-hidden`, 1e8,8 a 1e10,6), y el protón
  solo por dimensión 6 con M_s.
- 551D40AD725A es el modelo cuyo mu natural era de 4e13 u 8e10 GeV en los vacíos andados (`wide-tests`, `a2cubed-filters-91`).
  Aquí mu es m_S por simetría. Pero las fuerzas piden el octete en una escala intermedia y **todos los demás pares en M_s**.

**25B5D2621F18, u + d + e + 2 tripletes con Z3 ordinaria.** Los seis operadores y también L L H_u H_u prohibidos; vuelven
multiplicados por potencias de <S>/M_s, unos 1e-14. Los u', d', e' ligeros tienen las fases de las familias y acoplos de Yukawa:
se desintegran enseguida. m_S entre 2,4 y 10 TeV.
- **Predicción:** quarks vectoriales de tipo u y d, un leptón cargado vectorial y dos tripletes débiles entre 2,4 y 10 TeV,
  con el singlete S y su fermión. Por encima del límite actual de 1,5 TeV; es terreno de un colisionador de 100 TeV.
- Debilidades: D = 0 solo «con todos los generadores» (mínimos cuadrados, y esa rutina no cuenta los vectores con hipercarga:
  aviso de `lean-fine`); el modelo tiene tres vectores de tipo e; neutrinos sin masa de Majorana apreciable; solo tiene el
  primer motor de `wide-2`.

**Segundo par de Higgs + e (R).** Es el conjunto con mejor protección (50 parejas, 29 con los seis operadores prohibidos), pero
ninguna encaja las fuerzas con menos de tres masas elegidas. No he estudiado sus corrientes neutras con cambio de sabor.

### 3.6 Potencia de la prueba (R7427; *numerical*)

600 contenidos inventados (dos semillas de 300): números de pares extra sacados de los modelos reales y entre uno y
cuatro pares ligeros **elegidos al azar**, sin simetría.

| | inventados | modelos reales |
|---|---|---|
| encajan las fuerzas con una masa elegida como mucho | 108 de 600 (18 %) | 169 de 744 parejas (23 %) |
| lo mismo, sin masa elegida | 0 | 0 |
| conjunto ligero admitido por la regla R7420 | 179 de 600 (30 %) | todos, por construcción |
| admitido y con fuerzas | 61 de 179 (34 %) | 7 de 213 con el protón protegido (3 %) |

- **La prueba de fuerzas no distingue.** Un conjunto ligero al azar la pasa tan a menudo como uno real, y los que
  cumplen la regla la pasan más (34 %), porque la regla se parece a «multipletes completos de SU(5)».
- Lo que selecciona es la simetría: de 213 parejas con protón protegido pasan 7, y con los seis operadores prohibidos, 3 de 123.
- Por tanto los tres supervivientes no son una coincidencia numérica notable. Su valor es otro: son los primeros caracteres
  **exactos** con mu prohibido, protón protegido, top cúbico y D = 0 a la vez, algo que sin pares ligeros es imposible (R7360).

## 4. Qué es cada cosa

- *Symbolic:* la regla de 3.1 y los argumentos (a) a (d). *Exact (enteros):* fases, recuentos netos, prohibición de operadores.
- *Numerical:* fuerzas (un lazo, sin umbrales de cuerda, M_st = 5,27e17 g_st GeV), D = 0 (programa lineal; «una componente» es prueba).
- *Heuristic:* tiempos de vida, tamaño de los operadores que vuelven, «mu cerca de m_S».
- **Un solo código** para el barrido. Controles: la regla (0 excepciones en 199 tipos) y B8CDD4279DA2 igual antes y después del arreglo.
- Reutilizado sin cambios: motor y `Case` de `local-other-torsions` @ cb8b516c, `flat_one`, `flat_all` y Yukawas cúbicos de
  `a2cubed-filters-91`. `ruff` limpio en los tres archivos; no se ejecutó pytest, Lean ni Actions.

## 5. No mostrado

- **F = 0**, y por tanto ningún vacío. Que los demás pares pesen cerca de M_s: el carácter lo permite por fases, pero no he
  mirado a cuántos vevs, ni el rango real de las matrices de masa y de Yukawa (solo fases; son cotas superiores).
- eps: si los demás pares pesan eps^n M_s, las fuerzas cambian. Es la prueba siguiente y puede tumbar a los tres.
- Dos lazos y umbrales de cuerda. Con 0,15 a 0,44 de margen a un lazo, pueden decidir.
- Paridad de materia compatible para la segunda fila de 3.4. Órdenes 2 y 6 como caracteres propios (el 2 se excluye a mano).
- Simetrías con W -> -W (`plane-exchange`), ceros holomorfos (`zero-scan`), un doblete ajustado (`tuned-higgs`): fuera del encargo.
- Las otras dos torsiones de cada modelo. Sextetes y (3,2,5/6) ligeros: descartados como corte, no estudiados.
- Corrientes neutras con cambio de sabor del segundo par de Higgs; cosmología de S y de los pares de vida larga.
- El encuentro con `lr-protected` (un par que pesa por una rotura intermedia **y** otro ligero por simetría) no se ha dado
  en los tres supervivientes; 2F95BE78E13E y 25B5D2621F18 tienen vectores de tipo e, por si allí interesa.

## 6. Títulos propuestos (solo propuestas)

- **R7420** (symbolic, checked on 783 sets): *An exact order-3 symmetry, ordinary or R with W of order 3, forbids mu at levels (2, 2, 10/3) only if the light extra pairs obey 1 + n_L + n_e + n_W - n_Q - n_d - n_8 = 0 mod 3*
- **R7421** (symbolic): *With equal families the light pairs also obey n_Q + n_u + n_e - n_W - n_8 = 0 (ordinary) or 1 (R) mod 3; an ordinary Z2 that forbids mu leaves a massless higgsino*
- **R7422** (numerical, one loop): *No set of up to six light pairs admitted by that rule unifies the couplings alone for superpartners between 1e3 and 1e10.5 GeV*
- **R7423** (numerical, exact rules): *In 153 of 278 a2cubed models an exact order-3 character forbids mu with three families, a cubic top, QQQL and uude forbidden and a D-flat point, always with light pairs that obey R7420*
- **R7424** (numerical): *A light d pair left by such a character couples to both diquark and leptoquark operators in 72 models and avoids it in two*
- **R7425** (numerical, one loop): *With the light pairs at the superpartner scale and at most one chosen mass, three characters pass: one light Q pair in 551D40AD725A and 2F95BE78E13E near 1e10 GeV, and u + d + e + two weak triplets in 25B5D2621F18 at 2.4 to 10 TeV*
- **R7426** (exact phases, heuristic lifetimes): *The R symmetry of 551D40AD725A with one light Q pair forbids all baryon and lepton violating operators up to dimension 5 except L L H_u H_u*
- **R7427** (numerical): *18 % of 600 invented contents with random light pairs fit the forces with one chosen mass, against 23 % of the real pairs of model and light set: the force test has no power here*

R7428 y R7429 quedan libres. No contradice ningún resultado registrado; precisa R7360-R7362 (qué pares ligeros abren la puerta).

## 7. Reproducir y siguiente paso

`light_pairs_hand.py check|forces` (sin modelos, minutos). `light_pairs_scan.py DEFS.json OUT.jsonl [NOMBRES]` con los scripts y
datos de `local-other-torsions` en PYTHONPATH y DEFS hecho con `other_torsions.py defs` (1 a 2 minutos y 120 MB por modelo; el
barrido entero, unas 4 horas). `light_pairs_forces.py table|power`. Datos: `data/light_pairs_scan.jsonl`, `data/light_pairs_forces.json`.

**Siguiente paso:** en 551D40AD725A con su R y el par Q ligero, la prueba del techo de `a2cubed-filters-91` restringida a los
39 campos invariantes: a cuántos vevs pesan los otros 17 pares y si las tres matrices de Yukawa tienen rango 3 de verdad.
Si pesan por debajo de eps^3 M_s, el encaje de fuerzas de 3.4 cae.
