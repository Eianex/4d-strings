# k-masses: ¿pueden pesar en K las parejas que W deja sin masa?

Tarea `k-masses`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8150 a R8159 (solo propuestas). Sin PR. Un autor, nadie lo ha revisado.
T1 y T3 = modelos con T = 0 de `t0-top.md`; P29 a P53, X y A = puntos de T3; M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M4 = C14C91A0588D, M10 = ADE85C047396:0:1.

Palabras: **W** = superpotencial, da masas de escala de cuerda. **K** = potencial de Kähler; al romperse la supersimetría da masas del orden de **m_S**, la masa de los compañeros. **Clase** = carga de un campo bajo la simetría discreta que
queda en el vacío. **w** = clase de W; en todos estos vacíos 3w = 0. Parejas: **f** = singletes ±½, **D** = dobletes (1,2)₀ (se cuentan por parejas), **t** = tripletes (3,1)₁/₆, **d**, **e**, **L** (Higgs).

## 0. Resultado

1. **Regla.** Sea s la suma de clases de una pareja XY. Si s = w, pesa en W. Si s = 0, K le da masa del orden de m_S. **Si s = 2w, ni W ni K:** como mucho m_S²/M, unos 0,02 eV con m_S = 3 TeV. Si s es otra, la prohíbe una simetría más.
2. **Los vacíos certificados de T3 no se salvan.** En los seis (X, P29, P34, P36, P44, P53) queda materia fraccionaria fuera de K. P53 no gana masa para ninguna; en P34 quedan fuera 4 f y los 4 tripletes. **El punto A tampoco:** su D y su t son las dos de clase 2w.
3. **Pero la regla de las cargas ½ no es un choque por sí sola.** De 11 334 conjuntos protegidos de T3 ya listados, en 281 *todas* las parejas pesan en K, Higgs incluido. El mejor tiene {1 f, 1 D, 1 t, 1 Higgs}, cuatro direcciones de margen y fallo de fuerzas **1,11** a un lazo (1,08 a dos).
   **No está resuelto: pasa la cuenta, no es un vacío.**
4. **La misma regla golpea al Higgs.** En M4 (32 vevs) y M1 (35 vevs) μ es de clase 2w: no lo da ni W ni K. Con μ = 0 un chargino pesa menos que el W, 80 GeV, y LEP pide más de 103,5. **Esos dos conjuntos quedan apartados**, salvo el escape del §1.
   M1 con 37 y con 31 vevs sí tiene μ en K, con 3 y 4 vevs. En las listas hay repuestos con μ en K: 33 en M4 y 44 en M1.
5. **Los Yukawas que son cero en W siguen siendo cero en la práctica:** K da 10⁻¹⁴; el electrón necesita 3·10⁻⁶. El leptón que falta en M4 y las familias que faltan en M1 (35) siguen faltando.
6. **Carga ½ estable:** hace falta masa por encima de unos 600 GeV (f, D) y 1,9 TeV (t), **y** un universo que nunca se calentara por encima de m/75: 40 GeV para 3 TeV. Es una hipótesis, no un resultado.

## 1. La regla y sus hipótesis (R8150)

Un término de K necesita clase total 0, con los conjugados restando; uno de W necesita w. Los campos encendidos tienen clase 0. Por eso X Y f(vevs, vevs conjugados) está en K si y solo si s = 0.

* **Por qué s = 0 da m_S.** Es el mecanismo de Giudice y Masiero, resumido en el *Supersymmetry Primer* de Martin, §11.4 (hep-ph/9709356, abierto; el artículo original no lo he abierto): μ = λ F*/M. Con supergravedad basta m₃/₂ × f. En cuerdas heteróticas lo calculan
  Antoniadis, Gava, Narain y Taylor (hep-th/9405024, abierto). La masa lleva un factor v por cada vev.
* **Por qué s = 2w no.** La masa del fermión XY haría falta que fuese el F conjugado de un campo de clase 2w, o el vev de uno de esa clase. A orden m_S no hay ninguno: los campos de clase w toman vevs ~ m_S, pero los de clase 2w se emparejan entre sí en W (2w + 2w = w) y solo reciben ~ m_S²/M.
* **Ceros que no son simetría.** Si W prohíbe la pareja solo porque los vevs entran con potencias positivas, K no la prohíbe: los vevs conjugados arreglan el signo. Es el caso de M2 con 42 vevs: μ sale en K con **2 vevs**.
* **Regla de cuenta (R8151).** En T3, módulo 3 y contando parejas de f y D juntas, n(2w) − n(K) = 1; lo mismo con f y t. Sale de τ(f) + τ(D) = W de `t3-vacuum`. Consecuencia: **una sola pareja fraccionaria de esas dos clases es siempre 2w**, y el contenido de A también.
  Los contenidos mínimos que K puede salvar son **{2 f}**, **{1 f, 1 D, 1 t}** y **{2 D, 2 t}**.

**Hipótesis (heuristic donde no es simetría):** m₃/₂ y los F que rompen la supersimetría vienen de W₀ y de módulos de clase 0; ningún campo neutro ligero fuera del conjunto se enciende; el resto es perturbativo. **Escapes:**

* un sector oculto con un campo de clase 2w y F distinta de cero salvaría las parejas 2w. No se ha construido ninguno;
* un neutro ligero de otra clase, encendido a ~ m_S, salva las de clase «otra» en T1, X y P29. En M4 (32) permitiría además emparejar H_u con uno de los otros dobletes L, cambiando qué doblete es H_d;
* los acoplos entre campos ligeros pueden dar masa a parejas 2w a uno o más lazos. Lo he mirado con aritmética entera (qué bilineales son combinación de acoplos cúbicos permitidos y masas de K).

## 2. Qué pesa en K, vacío por vacío (R8152, R8153, R8154)

«K: n (v)» = n parejas, con el menor número de vevs (cota inferior: los campos ligeros son mezclas). Clases: symbolic. «Permitido» no es «distinto de cero».

| | sin masa en W | en K | clase 2w | otra clase | ¿lo arregla algo más? |
|---|---|---|---|---|---|
| **T1**, 75 | 6 f, 1 D, 2 d, 3 e, 6 L | 2 f (0), 1 D (4), 1 d (0), 1 e (0), 6 L (0 a 2) | – | 4 f, 1 d, 2 e | neutros encendidos, todas |
| **X** | 24 f, 8 D, 8 t, 5 d, 3 L | 22 f (0 a 3), 6 D (0 a 2), 6 t (0 a 3), 5 d y 3 L (0) | – | 2 f, 2 D, 2 t | neutros encendidos, todas |
| **P34** | 8 f, 2 D, 4 t, 2 d, 2 L | 4 f (3), 2 D (1), 2 d y 2 L (0) | 4 f, **4 t** | – | f a 1 lazo, t a 2 lazos |
| **P36** | 8 f, 3 D, 4 t, 2 d, 2 L | 4 f (3), 2 D (1), 1 d y 2 L (0) | 1 f, 3 t, 1 d | 3 f, 1 D, 1 t | no todas: queda 1 f y 1 t |
| **P44** | 10 f, 4 D, 6 t, 2 d, 1 L | 4 f (3 y 4), 4 D (0 y 1), 2 t, 2 d y 1 L (0) | 6 f, 4 t | – | f a 1 y 2 lazos, t a 2 y 4 |
| **P29** | 10 f, 3 D, 3 t, 2 L | 2 f (3), 2 D (1), 2 L (0) | 7 f | 1 f, 1 D, 3 t | 7 f a 1 lazo; D y t con un neutro; 1 f sin salida |
| **P53** | 12 f, 4 D, 4 t, 5 d, 3 L | 5 d y 3 L (0) | **todas las fraccionarias** | – | no |
| **A** | 1 D, 1 t, 1 L | 1 L (0) | **1 D, 1 t** | – | no |
| **M1**, 37 | 1 L | μ (3) | – | – | – |
| **M1**, 31 | 1 L | μ (4) | – | – | – |
| **M1**, 35 | 1 L | – | **μ** | – | no |
| **M4**, 32 | 1 L | – | **μ** | – | solo el escape del §1 |
| **M4**, 49 | 1 e, 1 L | – | – | 1 e, μ | neutro encendido |
| **M2**, 25 | ninguna (Higgs ajustado) | – | – | – | – |
| **M2**, 42 | μ, por cero no simétrico | μ (2) | – | – | – |
| **M10**, 30 (a y b) | 1 d, 1 L | – | – | 1 d, μ | neutro encendido; y no hay Yukawas ligeros |
| **M10**, 37 | triplete débil | – | **triplete débil** | – | no |

* **Tamaño de los escapes (heuristic).** f a un lazo: λ²m_S/16π², unos 10 GeV con m_S = 3 TeV. Con los Higgs, los f de P34 llegan a decenas de GeV, por debajo de ~100. Los tripletes a dos lazos, 0,04 GeV. Los límites piden 600 GeV y 1,9 TeV: **P34, P36 y P44 no pasan con m_S de pocos TeV**.
  Haría falta m_S del orden de 200 TeV para los f y de 10⁵ TeV para los tripletes.
* **T1 y X** solo se libran si se encienden neutros que hoy valen cero. Sería otro punto, sin calcular; y sus fuerzas divergen igual (§5).
* **μ con 3 o 4 vevs** en M1: factor v³ a v⁴. Con vevs de 0,3 a 0,58 es de 0,2 a 0,01, así que μ ~ 1 TeV pide m_S de 5 a 100 TeV si los coeficientes son de orden 1.
* **Por qué μ = 0 es fatal (literature y cuenta de árbol):** el determinante de la matriz de charginos es entonces M_W² sen 2β, de modo que el más ligero pesa ≤ 80,4 GeV sea cual sea m_S. LEP: 103,5 GeV (hep-ph/0210356, abierto; pide compañeros del neutrino pesados y diferencia de masas de unos GeV).

**Control.** Las masas de K sin ningún vev unen siempre dos campos del sector θ³, el que deja un plano fijo; en ningún otro par ocurre. Los contenidos repiten los de `t3-vacuum`, `t3-point-a`, `m1-m4-lists` y `generic-count`. La regla de cuenta se cumple en los puntos sin «otra clase».

## 3. Yukawas que son cero en W (R8155)

Hay tres vías y ninguna sirve (heuristic en tamaño, symbolic en clases):

* K con un Higgs conjugado, o Q uᶜ H con clase 0: y ≲ m_S/M ≈ **10⁻¹⁴** con 3 TeV y M = 4·10¹⁷ GeV. Da masas de 10⁻³ eV.
* Lazos de compañeros: necesitan que otro campo de la misma clase sí se acople; entonces la clase ya lo permitía en W.
* Clase 2w: aún menor.

Con K incluido el rango «permitido» sube a 3 en muchos casos, pero no cuenta. Siguen siendo ceros: el tercer leptón de M4 (32), dos leptones de P34, dos quarks up y dos down de M1 (35), y los tres leptones de P44.
Un neutrino de Dirac sí podría pesar así: 10⁻³ eV es corto frente a 0,05 eV, pero solo por un factor de unas decenas.

## 4. Conjuntos de T3 donde todo pesa en K (R8156, numerical)

He clasificado los 5 460 conjuntos de orden 3 y los 5 874 con un Z₂ que `t3-point-a` dejó listados. **En ninguno falta la materia fraccionaria**: la regla de `t3-vacuum`, otra vez. Todas las fraccionarias en K: 384. Todas las parejas: **281**, de 56 contenidos.

| contenido | margen N | conjuntos | fallo de fuerzas, 3 TeV | rango up / down / leptones con μ en K |
|---|---:|---:|---:|---|
| **1 f, 1 D, 1 t, 1 Higgs** | 4 | 4 | **1,11** (dos lazos: 1,08) | 2 / 1 / 0 |
| 1 f, 1 D, 1 t, 1 d, 1 Higgs | 7 | 1 | 1,71 | 2 / 2 / 2 |
| 6 f, 2 D, 2 t, 1 Higgs | 8 | 1 | 2,81 | 2 / 1 / 2 |
| 2 D, 2 t, 1 Higgs | 2 | 1 | 2,84 | 2 / 1 / 2 |
| 2 f, 1 Higgs | 1 | 8 | 4,18 | 2 / 2 / 2 |

* En el primero las cuatro masas de K no necesitan ningún vev. 70 campos, 51 fuentes. **Existencia sin decidir**, y con H_d de clase K los leptones se quedan sin masa.
* **Ninguno de los puntos ya resueltos de `t3-point-a` los cumple:** he pasado los 58 guardados con rango completo (algunos repetidos) y en todos queda materia fraccionaria fuera de K.
* No es una lista completa: la de Z₂ tiene los huecos que declara `t3-point-a`.

**M1 y M4 (R8157, symbolic las clases).** Entre los conjuntos con F resoluble ya listados, una sola pareja de Higgs, μ en K y ninguna otra pareja ligera: 33 de 71 en M4 y 44 de 125 en M1. Los mejores: M4 con 43 vevs (F desde grado 7, rangos 2, 1, 2);
M1 con 35 vevs, *otro conjunto que el de la tabla* (grado 8, rangos 2, 2, 3) y con 40 vevs (grado 8, rangos 2, 3, 2). No he mirado su protón ni he buscado sus ceros.

## 5. Límites y cosmología (R8158)

* **Colisionador.** Carga ½: excluida hasta unos 600 GeV (CMS, arXiv:2402.09932, leído en su figura 4; el 640 del resumen es para carga ⅔). Triplete de hipercarga 1/6: sus hadrones tienen carga ½ y el límite reinterpretado es 1,9 TeV para un fermión (Koren y Martin, arXiv:2406.17850, abierto).
* **¿Tiene que ser estable la más ligera? Sí**, exactamente. Todo lo que no tiene color y es del Modelo Estándar tiene carga entera, y los hadrones de t tienen carga ±½. La conservación de la carga prohíbe la desintegración. Solo la evitaría un grupo oculto que las ligara, y `t3-point-a` lo descarta para T3.
* **Abundancia.** En la materia hay menos de 1,15·10⁻²² por nucleón (hep-ex/0209060, resumen). Langacker y Steigman (arXiv:1107.3131, abierto) encuentran que un origen térmico deja muchos órdenes de magnitud más: excluido si el universo estuvo caliente.
* **Salida: recalentamiento bajo.** Mi cuenta (factor de Boltzmann, sin aniquilación posterior), pidiendo ese límite por barión:

| masa | T máxima, si se produjeron en equilibrio (m/75) | T máxima, si solo se calentó el Modelo Estándar (m/47) |
|---|---:|---:|
| 1 TeV | 13 GeV | 21 GeV |
| 3 TeV | 40 GeV | 63 GeV |
| 10 TeV | 133 GeV | 213 GeV |

  Koren y Martin dan m/65 con otro límite (rayos cósmicos). Es compatible con la nucleosíntesis (MeV), pero **es una hipótesis elegida**, y obliga a hacer los bariones por debajo de esa temperatura. Supone además que la Tierra es una muestra fiel. La temperatura máxima antes de acabar el recalentamiento puede ser mayor: no incluida.

## 6. Fuerzas con todas las parejas a una masa común (R8159, numerical, un lazo, sin umbrales)

Un número elegido: m_S = masa de las parejas. «Diverge» = energía donde un acoplo se hace infinito.

| | 3 TeV | 100 TeV | masa común mínima para aguantar, compañeros a 3 TeV |
|---|---|---|---:|
| **P29** | **aguanta**, fallo 5,5 | aguanta, 5,5 | 3 TeV |
| **A** | **aguanta**, 0,86 | aguanta, 0,96 | 3 TeV |
| {1 f, 1 D, 1 t} | **aguanta**, 1,11 | aguanta, 1,66 | 3 TeV |
| {2 f} | **aguanta**, 4,2 | aguanta, 4,4 | 3 TeV |
| P34 | color, 5·10¹⁴ GeV | aguanta, 6,1 (α₃ ≈ 1/2) | 300 TeV |
| P36 | color, 5·10¹⁴ GeV | aguanta, 3,7 (α₃ ≈ 1/2) | 400 TeV |
| P44 | color, 2·10¹⁰ GeV | color, 8·10¹³ GeV | 4·10⁸ GeV |
| P53 | color, 1·10⁹ GeV | color, 3·10¹² GeV | 9·10⁹ GeV |
| X | color, 7·10⁶ GeV | color, 3·10⁹ GeV | 8·10¹² GeV |
| T1 | hipercarga, 2·10¹³ GeV | hipercarga, 3·10¹⁴ GeV | 2·10¹¹ GeV |

M1, M2 y M4 solo dejan a m_S la pareja de Higgs: no hay divergencia por esta causa. Sus fuerzas dependen de las masas pesadas, que no son de esta tarea.

**Juntando todo:** de los vacíos *certificados* con materia fraccionaria no queda ninguno a pocos TeV. P29 aguanta en fuerzas, pero falla en masas; los demás fallan en las dos cosas, y T1 en fuerzas aunque encienda neutros.

## 7. Qué está comprobado y qué no

* **symbolic:** clases, contenidos, regla de cuenta, «en ningún conjunto falta», bilineales alcanzables por lazos. Aritmética entera; ningún coeficiente.
* **heuristic:** los tamaños (m_S²/M, lazos, 10⁻¹⁴) y que nada de clase 2w aparezca a orden m_S. Es un argumento con espuriones, no un cálculo de cuerda.
* **numerical:** número de vevs, fuerzas, recalentamiento.
* **literature:** límites y el mecanismo de K.
* Ningún coeficiente de K está calculado: uno permitido puede ser cero. En T3, sin módulos geométricos en el sector sin girar, las masas de K sin vevs podrían depender del dilatón y del tamaño de los planos que abren sus campos girados (*corregido el 27 de diciembre, R8497; antes decía «solo del dilatón»*).
* Las clases usan componentes ocultas con el conjunto tal como está guardado. Ceros por invariancia no abeliana podrían quitar masas, nunca añadirlas.
* No se han mirado las masas suaves de los escalares ni si las parejas de K acaban con masa al cuadrado negativa.

**Elegido:** los conjuntos, m_S, el recalentamiento. **Reproducido:** nada nuevo medido.

## 8. Títulos propuestos para el registro

* R8150 (heuristic): In a vacuum protected by an order-3 R class w, a pair of class 0 gets a mass of order m_susy from K, while a pair of class 2w gets at most m_susy^2/M at tree level.
* R8151 (symbolic): In T3 the numbers of half-charged pairs of class 2w and of class 0 differ by one modulo three, so a single such pair, and the content of point A, are never lifted by K.
* R8152 (symbolic): In the vacua X, P29, P34, P36, P44 and P53 of T3 some fractionally charged pair is not lifted by K; in P53 none is.
* R8153 (symbolic): In the 32-vev set of M4 and the 35-vev set of M1 the mu term has class 2w, so neither W nor K gives it.
* R8154 (symbolic): In the 31 and 37-vev sets of M1 and the 42-vev set of M2 the mu term is allowed in K with four, three and two vevs.
* R8155 (heuristic): Light Yukawa couplings that vanish in W to every degree are at most of order m_susy/M, about 1e-14, from K.
* R8156 (numerical): Of 11334 listed protected sets of T3 with non-negative index, none lacks massless half-charged matter and 281 allow a K mass for every pair, among them one pair each of f, D and t with a one-loop miss of 1.11; existence of vacua open.
* R8157 (symbolic): Of the solvable listed sets, 33 of M4 and 44 of M1 have one light Higgs pair whose mu term is allowed in K and no other light pair.
* R8158 (numerical): A stable half-charged particle within the bulk-matter limit needs a reheating temperature below about m/75, or m/47 if only the Standard Model is reheated.
* R8159 (numerical): With all pairs at 3 TeV only P29 among the certified vacua of T1 and T3 stays perturbative to the string scale at one loop.

## 9. Siguiente paso exacto

1. **{1 f, 1 D, 1 t, 1 Higgs}** (cuatro conjuntos; el de N = 4, primero de `contents` en `data/k_masses_scan.json`): pasarlo por `t3_point_exact.py`. Es el único contenido visto que cumple masas, μ y casi fuerzas. Si no tiene vacío pequeño, probar el de N = 7 con una d más.
2. **M1**, 35 y 40 vevs con μ en K (los dos primeros de `data/k_masses_m_lists.json` por rango): cero en 70 cifras con `m1_m4_vacuum.py` y lista de operadores del protón.
3. En toda búsqueda nueva, **poner la clase de μ y de cada pareja como filtro desde el principio**: es gratis.

**Reproducir** (`PYTHONPATH=src:agents/opus-5.5-high/scripts`): `k_masses.py` (tabla; necesita los ficheros de etiquetas de `generic_count_labels.py`), `k_masses_scan.py` (listas de T3), `k_masses_m_lists.py` (M1 y M4), `k_masses_scales.py` (fuerzas y recalentamiento).
Datos: `data/k_masses*.json` y `data/k_masses_t1_table.json.gz` (tabla de campos de T1, de `t2_vacuum_dump.py`). Prueba dirigida: `scripts/k_masses_test.py`, un minuto; pasa.
