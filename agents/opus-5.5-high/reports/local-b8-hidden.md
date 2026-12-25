# B8CDD4279DA2: fuerzas ocultas, umbrales de cuerda y encaje de las tres fuerzas

`opus-5.5-high`, tarea b8-hidden, 2026-12-24. IDs R7130 a R7139, solo propuestas. El criterio, escrito antes de calcular, está al final sin cambios.

# Resultado

**No pasa, con una salida condicionada.**
- **Fuerzas ocultas: ninguna sirve si se conserva la Z3 que protege el protón.** Las cuatro son SU(2) de nivel 1. La única que podría quedar sola deja dos pares de leptones extra sin masa, así que hay que romper las cuatro. No hay condensado, ni carrera de dos, ni nada que fije el acoplo.
- **Las tres fuerzas encajan con una masa libre por tipo de partícula, para cualquier escala de supercompañeras de 10³ a 10¹² GeV.** Pero el 88 % de los contenidos inventados lo hacen igual de bien. No es una señal a favor de B8.
- **Con masas naturales (las menores órdenes posibles) hay que elegir a mano cuatro cantidades además del acoplo**: tamaño de los vevs, escala de supercompañeras, un par d y un par Q. El criterio pedía tres o menos.
- **La salida:** si el segundo par Q solo tiene masa con siete vevs, basta con tres. Protected-two ve que con F = 0 no tiene masa hasta seis; que la tenga con siete es una hipótesis. Vale para supercompañeras hasta unos 10⁸ GeV.
- **m_t y m_h piden supercompañeras más pesadas:** 10⁹,⁰ a 10¹⁰,⁵ GeV, y 10⁸,⁰ a 10¹¹,⁶ con todos los errores. Con la salida anterior solo se tocan en el borde, con todos los errores empujando a la vez.
- **Neutrinos:** la Z3 obliga a masas de Dirac, y las reglas permiten el acoplo desde uno o dos vevs. Haría falta que apareciese solo a partir de unos 14 (con ε = 0,13). Es un problema nuevo para el vacío.

# 1. Fuerzas ocultas

| Pregunta | Respuesta | Estado |
|---|---|---|
| Grupo oculto | SU(2)⁴ de nivel 1, más U(1); rango total 18; N = 1; 34 vectores y 294 quirales | *numerical*, dos motores: 0 cargas distintas |
| Anomalías | Green–Schwarz exacto, Tr Y = 0, número par de dobletes en los cuatro SU(2) | *exacto* |
| b con toda la materia | −6, −4, −6, −9: ninguna se hace fuerte sin quitar materia | *exacto* |
| Sin la Z3, máximo de condensados (51 subgrupos, con diagonales) | uno, siempre el mismo factor, con b = 6. Los otros tres dejan materia con color o carga | *numerical* |
| Con la Z3 (14 348 907 caracteres de orden 3, todos; 568 pasan las fases) | solo ese factor puede quedar, en 24 caracteres; 16 con punto D = 0 exacto | *exacto* en las cargas |
| Qué materia suya queda en los 16 | 6 dobletes: dos neutros, un par con un L y otro con un H_u | *exacto* (cota: no miro masas) |
| Qué hace entonces | b = 3, confina sin superpotencial propio y deja dos pares L de más sin masa | *heuristic* |

**Por qué se descarta.** Con esos vacíos, un segundo cálculo con las reglas completas (hasta cinco vevs) da 3 pares L sin masa, uno de ellos el Higgs, y 3 pares d. Coincide.

**¿Rompen la Z3 W₀ o el condensado?** No. W tiene carga 0, y las sumas de anomalías de color, fuerza débil y gravedad son 0 mod 3. Ni una constante, ni un condensado, ni los instantones la rompen (*exacto* en las cargas).
Consecuencia: W₀ está permitida, pero sola no fija el acoplo.

**Sin la Z3**, un condensado y una constante W₀ sí dan un mínimo. W₀ se elige a mano, y el mínimo tiene energía negativa: falta subirlo. P ≤ 1 es la raíz del producto de las masas ocultas (*numerical*, Kähler sin correcciones):

| x = 1/α de la cuerda | 5,6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|
| W₀/P (en M_P³) | 1,2·10⁻⁷ | 1,8·10⁻⁹ | 8,9·10⁻¹¹ | 4,3·10⁻¹² | 2,1·10⁻¹³ | 9,8·10⁻¹⁵ | 4,6·10⁻¹⁶ | 2,2·10⁻¹⁷ |
| gravitino/P (GeV) | 3,0·10¹¹ | 4,1·10⁹ | 1,9·10⁸ | 8,6·10⁶ | 3,9·10⁵ | 1,8·10⁴ | 8,0·10² | 36 |

Las supercompañeras quedarían en torno al gravitino (*heuristic*). La escala de m_t y m_h, 10⁹ a 10¹⁰,⁵ GeV, pediría x entre 6,4 y 7,5 con P = 1. Las fuerzas con masas libres lo admiten. Sin W₀ no hay mínimo: el acoplo se escapa a cero.

# 2. Umbrales de cuerda a un lazo

Δ/k, fórmula cerrada (*numerical*):

| | Color | Débil | Y | SU(2) ocultos |
|---|---|---|---|---|
| B8 | −7,79886 | −7,59485 | −7,98617 | −8,80458; −8,00247; −8,43752; −7,74438 |
| Contenido 28 (control) | −7,20075 | −7,66285 | −6,89058 | −9,19867 |

- El control repite lo publicado. La integral directa da lo mismo a 4·10⁻⁹. Los b del espectro y de la función de partición coinciden a 5·10⁻¹³.
- El punto es el de radios fijos del modelo. No incluye el efecto de los vevs.

# 3. Las tres fuerzas

Suelo de masa: 2,5 TeV con color y 1 TeV sin él. El criterio decía 1 TeV para el color; uso 2,5, más estricto. g_st ≤ 1,5. Control: el contenido 28 repite su ventana publicada, 9,565 a 10,354.

**(a) Una masa libre por tipo** (*numerical*). Ventana de x a dos lazos, desde 5,59 hasta:

| m_S (GeV) | 10³ | 10⁴ | 10⁵ | 10⁶ | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ | 10¹¹ | 10¹² |
|---|---|---|---|---|---|---|---|---|---|---|
| x máximo | 10,25 | 10,68 | 11,11 | 11,53 | 11,95 | 12,37 | 12,78 | 13,20 | 13,61 | 14,02 |
| Fallo si todo el color extra está por encima de 10¹⁶ GeV | 0,74 | 1,13 | 1,51 | 1,89 | 2,26 | 2,63 | 2,99 | 3,35 | 3,72 | 4,07 |

La libertad que da la Z3 (tripletes ligeros sin desintegrar el protón) es imprescindible: sin ella no encaja ninguna escala.

**(b) Masas naturales.** Cada copia pesa 1,22·10¹⁸ g_st ε^k GeV. Órdenes k menores posibles, con todos los vevs invariantes encendidos (*numerical*, reglas completas, iguales con 6 y 8 vevs):
d 2, 2, 2, 3, 7; L 1, 1, 2, 3, 3; e 1, 1, 2; Q 1, 3; u 2. Es una cota: ningún vacío con esa Z3 las da menores. D = 0 no limita ε, así que ε cuenta como elegida.
Solo sirve una de las clases de Z3; en otra de B + L − 2Y queda sin masa un par d y uno L, y con trialidad bariónica, 3 d y 2 L.

Fallo mínimo a dos lazos, ε libre de 0,03 a 0,6. «Copias» son las de masa puesta a mano; el total elegido suma ε y m_S:

| Órdenes | Copias a mano (total elegido) | m_S = 10³ GeV | 10⁵ | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ | 10¹¹ | 10¹² |
|---|---|---|---|---|---|---|---|---|---|
| Menores posibles | 0 (2) | 2,57 | 3,30 | 4,00 | 4,38 | 4,77 | 5,16 | 5,54 | 5,93 |
| Menores posibles | 1 (3) | 1,62 | 1,79 | 1,97 | 2,06 | 2,16 | 2,25 | 2,35 | 2,44 |
| Menores posibles | 2 (4) | 0,00 | 0,00 | 0,00 | 0,02 | 0,16 | 0,30 | 0,43 | 0,56 |
| Segundo Q en 7 | 0 (2) | 1,71 | 1,86 | 2,00 | 2,07 | 2,36 | 2,89 | 3,42 | 3,95 |
| Segundo Q en 7 | 1 (3) | 0,00 | 0,00 | 0,04 | 0,31 | 0,91 | 1,50 | 2,08 | 2,44 |
| Segundo Q en 7 | 2 (4) | 0,00 | 0,00 | 0,00 | 0,00 | 0,16 | 0,30 | 0,43 | 0,56 |

- Con dos copias y las órdenes menores, siempre son un d y un Q. Ejemplo: supercompañeras a 10¹⁰ GeV, d a 2,5 TeV, Q a 4·10⁷ GeV, ε = 0,43, x = 12,7, fallo 0,30.
- Con el segundo Q en orden 7 y un solo d a mano: a 10³ GeV, d a 8·10⁶ GeV, ε = 0,13, x = 7,1; a 10⁷ GeV, d a 2,5 TeV, ε = 0,04, x = 6,5. Encaje exacto o casi hasta 10⁷ y por debajo de 0,5 a 10⁸.
- **Tres cantidades y x para tres condiciones: sigue sin predecir nada.** Solo pasa el recuento que me puse.
- Coeficientes al azar entre 1/3 y 3 en cada masa (2000 sorteos, semilla 7130, un lazo) no salvan el caso sin copias a mano: el menor fallo es 2,1, y 1,2 con el segundo Q en orden 7.

# 4. m_t y m_h

- **y_t = 2^(1/3) g = 1,2599 g, comprobado.** Hay tres acoplos Q u H_u sin vevs. En los tres la parte invertida por la involución tiene o² = 2/3, luego y_t = √2 · √2 · 2^(−2/3) g (*symbolic* dada la lista de momentos). g es el acoplo de color y débil a nivel 2, g_st = √2 g; en los números uso g₂ en M_s.
  Es un máximo: la mezcla con otros dobletes lo baja.
- **m_S central: 10⁹,⁰ a 10¹⁰,⁵ GeV**; el margen viene de qué extras son ligeros. Con mezcla máxima de los stops, 10⁸,⁴ a 10⁹,⁶. Con todos los errores a la vez, 10⁸,⁰ a 10¹¹,⁶. tan β sale entre 0,57 y 0,99 para m_S de 10⁸ a 10¹⁰ GeV (*numerical*).
- **Bajar el acoplo por mezcla no lo cambia mucho**: con un factor de 0,95 a 0,6 sale entre 10⁸,⁶ y 10¹¹,⁰.

| Encaje del punto 3 | ¿Coincide con m_t y m_h? |
|---|---|
| Masas libres | Sí |
| Cuatro elegidas (d y Q a mano) | Sí, hasta unos 10¹¹ GeV |
| Tres elegidas (segundo Q en orden 7) | Solo en el borde: 10⁸ GeV, con todos los errores a favor |

# 5. ¿Es especial?

1000 contenidos inventados de 11 a 18 pares, semilla 7130, un lazo, los mismos umbrales. Órdenes sorteadas de las listas de B8 (*numerical*):

| Pregunta | B8 | Inventados |
|---|---|---|
| Masas libres: encaja (fallo ≤ 0,5) con m_S = 10³, 10⁶, 10⁹ y 10¹² GeV | sí, exacto | 902 de 1000; 881 tan bien como B8 |
| Sin copias a mano: fallo ≤ 0,5 | no (2,86) | 42 |
| Una copia a mano: fallo ≤ 0,5 | no (1,55) | 450 |
| Dos copias a mano: fallo ≤ 0,5 | sí | 908 |
| Q de órdenes 1 o 7, una copia a mano: fallo ≤ 0,5 | sí (0,12) | 667 |

**No distingue** (el límite era el 10 %). Con órdenes naturales B8 es incluso algo peor que lo normal: casi la mitad de los inventados se arregla con una sola copia, y B8 no.

# 6. Neutrinos

- **Con la Z3 de B + L − 2Y** no hay masa de Majorana a ningún orden, ni la dan W₀, el condensado o los instantones. Quedan tres N (netos) y los neutrinos son partículas de Dirac. Si no hay otra física que rompa la Z3, **no debería verse la desintegración beta doble sin neutrinos**.
- **Tamaño necesario.** Para 0,05 eV el acoplo L H_u N ha de ser unas 3·10⁻¹³. Con ε = 0,03, 0,13 y 0,43 son unos 8, 14 y 34 vevs.
- **Lo que dan las reglas** (*numerical*, todos los vevs encendidos): el primer acoplo sale con uno o dos vevs, y hay tres independientes con dos (H_u 29 y 33) o tres (H_u 15). Es una cota superior de la masa, no la masa: un vacío concreto puede prohibirlos.
  Quien resuelva el vacío debe mirar esta lista. Sin eso, los neutrinos pesarían como los quarks.
- **Con trialidad bariónica** la masa de Majorana está permitida y podría funcionar el mecanismo usual. Pero deja 3 pares d y 2 L sin masa, así que hoy no sirve.

# Qué no se demuestra

- No hay vacío: F = 0, las masas reales y los Yukawas son de protected-two, que aún no ha publicado ninguno. Si lo publica, sus órdenes sustituyen a las mías.
- Las órdenes son cotas. La unidad de los vevs y los coeficientes de orden uno son *heuristic*.
- Los umbrales no incluyen los vevs, que mueven el punto. El efecto no está estimado.
- La escala de las supercompañeras a partir del gravitino es un argumento, no un cálculo.
- **Defectos del criterio.** Un «pasa» con tres cantidades y x libres no es una predicción: hay tres condiciones. Y pedir un fallo de 0,5 es laxo comparado con los errores de las medidas.
- **Memoria.** Con Unity abierto, el cálculo de órdenes usó 130 a 172 MB, por encima del límite de 120 MB. Los demás que medí quedaron por debajo; no medí el del segundo motor ni `b8_top.py`.

# Propuestas de registro

| ID | Título |
|---|---|
| R7130 | Hidden group of B8CDD4279DA2 is SU(2)^4 at level 1; at most one factor can condense, so no two-condensate race |
| R7131 | No hidden SU(2) of B8CDD4279DA2 can condense if the B + L - 2Y Z3 is kept |
| R7132 | W0, condensates and instantons are neutral under the B + L - 2Y Z3 of B8CDD4279DA2 |
| R7133 | One-loop string thresholds of B8CDD4279DA2, by a closed formula and by direct integration |
| R7134 | Lowest possible mass orders of the extra pairs of B8CDD4279DA2 for each class of protecting symmetry |
| R7135 | Free-mass gauge coupling fits of B8CDD4279DA2 exist for every superpartner scale from 1e3 to 1e12 GeV and need light coloured pairs |
| R7136 | With lowest mass orders the forces of B8CDD4279DA2 need four chosen quantities; three if the second Q pair starts at order seven |
| R7137 | Top coupling 2^(1/3) g and superpartner scale 1e9 to 1e10.5 GeV from m_t and m_h in B8CDD4279DA2 |
| R7138 | 88 percent of 1000 invented contents fit the three forces as well as B8CDD4279DA2 with free masses |
| R7139 | The B + L - 2Y Z3 forces Dirac neutrinos, whose couplings are allowed from one or two vevs on |

# Siguiente paso

Con el primer vacío de protected-two: tomar sus órdenes, sobre todo las del segundo Q, y repetir `b8_forces.py count`; después, buscar la primera orden de L H_u N en ese vacío con `b8_neutrino.py`.

**Cómo repetirlo.** `b8_hidden_groups.py`, `b8_hidden_flat.py`, `b8_condensate.py`, `b8_thresholds.py`, `b8_orders.py`, `b8_forces.py`, `b8_higgs.py`, `b8_top.py`, `b8_invent.py`, `b8_neutrino.py`; datos en `data/b8_*.json`. Cada uno explica su orden de ejecución.
Hacen falta módulos de otras ramas: local-protected-two, wide-proton, local-a2cubed-51 y, para el segundo motor, local-lr-check (`lr_check_compare.py B8CDD4279DA2`).

# Criterio de aceptación, escrito antes de calcular

**Entrada.** B8CDD4279DA2 de `a2cubed_wide.json` @ 294ba129 (17 pares extra: 3 e, 6 L, 5 d, 2 Q, 1 u). No se busca el vacío: es de protected-two.
Palabras: «vev» es el valor de un campo en el vacío; ε, el tamaño común de los vevs en 1/√α′; x = 1/α de la cuerda = 4π Re S; «fallo», la mayor diferencia en 1/α; m_S, la masa de las supercompañeras; ME, el Modelo Estándar;
Z3, la simetría de B + L − 2Y; «condensado», la energía que aparece cuando una fuerza oculta se hace fuerte.
Unidades: productos de vevs en 1,22·10¹⁸ GeV·g_st; unificación en 5,27·10¹⁷ GeV·g_st.

1. **Fuerzas ocultas.**
   - Grupos, niveles y materia con el motor de a2cubed-check. *Control*: ΣT·q = k Tr q/24 exacto y número par de dobletes en cada SU(2); el espectro, carga a carga, igual en `lr_check_engine.py`.
   - Para cada subconjunto (y diagonal) H de los grupos ocultos y cada Z3 plana de B + L − 2Y: ¿hay un punto D = 0 exacto, con Fayet–Iliopoulos, hecho de singletes de H invariantes bajo la Z3, que deje solo ME × H × Z3 (raíces y Cartan)?
     Materia que queda sin masa: lo que no se empareja bajo ME × H × Z3 (cota, las masas no se afirman).
   - *Condensa* H si no queda materia suya (b > 0 sin materia), o si la que queda es neutra bajo el ME y hay superpotencial propio. Si queda materia con carga del ME, H debe romperse.
   - *Fija el acoplo* si hay mínimo en S con x en la ventana del punto 3 y prefactores que las órdenes de masa permitan. Dos lecturas, sin mezclarlas: carrera de dos exponentes distintos sin constante; un condensado con W₀ puesta a mano (se dice que es
     elegida). Se da m₃/₂ y la masa de supercompañeras que sigue; usable: 10³ a 10¹² GeV. Kähler −ln(S + S̄) sin correcciones.
   - ¿W₀ o el condensado llevan carga bajo la Z3? Exacto, con la carga de W.
2. **Umbrales a un lazo.** Fórmula cerrada de a2cubed-thresholds. *Control 1*: contenido 28, −7,20075, −7,66285, −6,89058, −9,19867 a 10⁻⁴. *Control 2* en B8: b del espectro igual a b de la función de partición a 10⁻⁶, y regla quirales–vectores.
   Si la memoria lo permite, además la integral directa. Si falla un control, no hay umbrales.
3. **Fuerzas**, uno y dos lazos, con esos umbrales; g_st ≤ 1,5. m_S = 10³ a 10¹² GeV; escalares de un par nunca por debajo de m_S. Suelo del color 1 TeV en los pares (la Z3 prohíbe dimensión 5 y 6); se da también con 10¹⁶ GeV.
   - (a) masas libres, una por tipo: ventana de x si el fallo es ≤ 10⁻³.
   - (b) recuento honrado: cuentan x, m_S, ε y cada copia bajada. Menor número con fallo ≤ 0,5, con las demás copias (i) en M_s y (ii) en sus órdenes naturales ε^k. Órdenes: los menores posibles, con todos los vevs invariantes encendidos
     (cota: ningún vacío puede darlos menores), y los de protected-two si publica un vacío. Se dice si D = 0 permite ese ε.
   - *Pasa* si (b)(ii) encaja con ≤ 3 cantidades elegidas además de x. Se da la anchura.
4. **m_t y m_h.** y_t(M_s) = 1,26 g₂: antes se comprueba el número (2^(1/3)) y qué g es. Con los encajes del punto 3 sale m_S. *Coincide* si el intervalo, con todos los errores, toca los m_S con encaje de (b).
5. **¿Es especial?** 1000 contenidos inventados con los tipos e, L, d, Q, u y 11 a 18 pares, semilla 7130, mismos umbrales y reglas. Más del 10 %: no distingue. Menos del 1 %: sí.
6. **Neutrinos.** Consecuencia de tres N sin masa de Majorana: se dice el orden de L H_u N que haría falta y si las reglas lo dan. Y qué cambia con trialidad bariónica. Con carga de W y del condensado.

**Aviso ya conocido** (protected-two, 21:30, `numerical`): solo una clase de Z3 (16 caracteres) puede dar masa a todos los pares con seis vevs o menos; con F = 0 un par Q queda sin masa hasta seis vevs, y μ está permitido. La trialidad deja pares d sin masa.
**No se mira:** F = 0, valor exacto de las masas, vacío concreto.
