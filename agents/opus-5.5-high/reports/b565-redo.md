# B565D9970A05 clase 18, rehecha con la regla de selección corregida

> **Nota de integración (26 de diciembre de 2026).** El sector neutro está sustituido por R8066 (`goldstone-review.md`): dos N sin masa, un tercero casi, y neutrino de Dirac de 2 a 5,5 keV, no 52 N con masa.

Tarea `b565-redo`, `opus-5.5-high` (Fable 5.2), 25 y 26 de diciembre de 2026. IDs propuestos R7660 a R7669 (solo propuestas). Sin PR.
Un código y un autor; el segundo código de la rama hermana (`local-b565-second` @ 0de119fb) se cita donde se compara. Los criterios se subieron antes de calcular (6049c61d) y están al final sin cambios; las desviaciones, todas, en §8.
Código: `scripts/b565_redo.py`, `scripts/b565_degree9_check.py` (arreglado). Datos: `data/b565_redo_*`.

## Resultado

**Abierto. El vacío de grado 10 es un cero de la W completa en los cinco sorteos y con las dos leyes (diez certificados, V entre 10⁻⁶⁵ y 10⁻⁵⁸ en 113 bits, SÍ de `check` en los diez), pero con las tablas de masas completas pasa menos de lo que se decía: entre 4 y 7 de las doce comprobaciones (con μ en la ventana) según el sorteo, y solo 3 en todos los sorteos a la vez. El descenso conjunto desde ahí no lo mejora: el punto al que llega pierde el Higgs del top en cuatro de seis sorteos de masas y se queda en 3 de 12; un segundo descenso, añadido después y con el top exigido en los seis sorteos, lo conserva, baja el coste en los seis (de 27-29 a 16-21) y empata en la cuenta: 4 de 12, con μ fuera de la ventana (§9).** Nada se aparta: no hay razón experimental ni matemática; «no encontrado» no es «imposible».

1. **Número de referencia (vacío B, tablas completas).** Comprobaciones que pasan, de doce (la lista de los criterios tiene trece entradas, dos de ellas sobre μ: «μ ≤ 10¹⁰» y la ventana 10² a 10⁴ GeV; la ventana implica la otra y se cuenta una sola; contando las dos, súmese uno a cada número), por sorteo de W: ley U (módulos 0,5 a 1,5) **4, 5, 6, 6, 6**; ley L (log-uniforme 1/3 a 3) **4, 5, 7, 7, 5**. Mediana 6 y 5. **En los cinco sorteos y las dos leyes pasan 3: el H_u ligero es el del top (y_t = 0,79), y los pares Q, d, octeto y e tienen masa.** μ cae en la ventana en 4 de 5 sorteos con la ley U (3,8 a 9,7·10³ GeV) y en 4 de 5 con la ley L (4,5·10³ a 1,6·10⁴).
2. **Cuenta pedida.** Elegidos: **40 números reales** (20 módulos complejos; 38 en los cuatro sorteos donde un campo se apaga) **contra 3 reproducidos en todos los sorteos, 4 a 7 según el sorteo.** En la forma del segundo código (doce, con μ ≤ 10¹⁰): 40 contra 4 a 7 por sorteo, 4 seguros. Con las masas del octeto y del triplete débil elegidas (42 números) las fuerzas siguen sin juntarse en el vacío: 0,63 a 1,11 contra el umbral 0,5.
3. **Lo que falla siempre:** fuerzas (2,6 a 3,4, con o sin umbrales de cuerda), protón de dimensión 6 (10²⁰ veces el límite), jerarquía up (up/top 10⁻¹⁴), bottom/top (2·10⁻⁵ en un sorteo, cerca de 1 en los otros cuatro: nunca en la ventana) y el neutrino.
4. **Neutrino: el segundo código tenía razón.** En 50 cifras los 52 fermiones neutros impares tienen masa (el más ligero, 30 a 2·10⁵ GeV); el «neutrino de Dirac de 10³ a 10⁵ eV» era el umbral de doble precisión 10⁻¹³. Los neutrinos son de Majorana. Con mis tablas (N N hasta grado 10) el más pesado sale entre 5·10⁻⁶ y 0,012 eV (medianas por sorteo 2·10⁻⁵ a 4·10⁻⁴; ocho puntos, 48 sorteos de masas, ninguno en la ventana 0,03 a 0,5 eV): **la comprobación 13 falla igual, por ligero**, no por pesado. El segundo código da 0,012 a 0,089 eV con N N cortado en grado 8: misma naturaleza, valor no reproducido (§3).
5. **El «par L sin masa» es el segundo par de Higgs,** con masa real 2·10⁵ a 4·10⁶ GeV, justo en el umbral de masa 10⁻¹² (1,4·10⁶ GeV). En 50 cifras vale lo mismo que en doble precisión: no es un cero, es un par ligero, y el umbral decide.
6. **Herramientas.** (a) `check` leía Q y ξ pasándolos por `float`; arreglado, y dice SÍ donde decía NO. (b) **`b565_descent_zeros.py apply` quita los ceros por número de fila de la tabla antigua: sobre una tabla rehecha quita filas equivocadas.** Aquí se quitan por monomio (`b565_redo.py zeros`).
7. **Otras clases, paseo corto:** clase 4, un cero certificado de grado 8 con tres pares sin masa (d, triplete débil, octeto); clase 7, el punto del paseo no llega a cero certificado; clase 3, dos barridos (68 y 65 ceros), ninguno con todos los pares con masa (mínimo 5 sin masa), y el paseo tampoco llega a cero certificado. Ninguna mejora a la 18.

## 1. Tablas completas y herramientas

`RULE_I=exact b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6` (260 s), `b565_top_rule_walk.py exact`, `b565_redo.py zeros`, `exact_higher_apply.py table`.

| cuenta | esperado | aquí | ¿igual? |
|---|---|---|---|
| filas de la tabla | 164 892 (clasificación guardada de `rule-i-audit`) | 164 892 | sí, tensor a tensor y grado a grado (0 diferencias) |
| W por grado 3 a 10, dentro de un invariante | 21, 62, 10, 242, 712, 2584, 5935, 18 409 (segundo código) | los mismos | sí |
| filas que no están en la tabla sin regla I | 0 | 0 | sí |
| filas de la tabla sin regla I que la regla exacta quita | 179 720 − 164 892 | 14 828 | sí |
| frente a la tabla de `exact-higher`: términos nuevos en los tensores (pata con carga oculta) | 3880 | 3880: MN 1022, R 624, Md 602, B 404, Me 364, Bp 274, yn 234, ML 200, ye 58, yd 34, Ap 34, yu 30 | sí |
| ídem: términos que salen (fuera de todo invariante) | 803 | 803 (477 con patas singlete, 326 con carga) | sí |
| ídem en W: monomios que salen | 1092 | 1092 | sí |
| W tras quitar los 830 ceros de `b565-descent` | 21, 62, 10, 152, 166, 2390, 5935, 18 409 | los mismos; con los 30 ceros de `exact-higher` en grado 6: 27 095 monomios | sí |
| valores calculados de grado 5 y 6 puestos | W: 8 exactos, 98 Monte Carlo, 30 ceros; tensores 10, 1066, 138 | W: 8, 98, 30 (26 al azar en grado 6); tensores: 10 exactos, 1066 Monte Carlo, 138 ceros, 856 al azar | sí |

* **La raíz oculta con hipercarga** entra en la proyección (la regla exacta usa todas las raíces de `c.hroots`, con las patas dentro): por eso entran 364 términos de masa de e y 58 de la Yukawa de leptones con pata cargada y salen 160 y 24. El segundo código dice que sin esa raíz se quedarían 285 términos de más (24 de masas de e, 261 de Yukawa de leptones). Las dos tablas usan la raíz; **no he comparado esos 285 término a término** (sus tensores se definen de otro modo).
* **Trampa encontrada:** `b565_descent_zeros.py apply` usa `"zero rows"`, números de fila de la tabla antigua. Sobre la tabla nueva quita 1735 filas que no son las de la lista (deja 150 y 2392 monomios de W en grado 6 y 8 en vez de 152 y 2390). `b565_redo.py zeros` usa `"zero monomials"`. Quien rehaga una tabla debe usar esta orden.
* **`check`** (`b565_degree9_check.py`): Q, ξ y las raíces se leen con `mp.mpf` del dato tal cual y la decisión se toma en multiprecisión. Pruebas: (i) los tres puntos de `data/b565_descent_cert_draw2000.json.gz` siguen dando SÍ con los mismos V (1,44·10⁻⁶³, 1,6·10⁻⁶⁴, 5,33·10⁻⁶⁰); (ii) `c14c_chosen_cert_degree10_descent_high1001.json.gz` (rama `c14c-chosen`), donde decía NO, da SÍ: V = 2,25·10⁻⁶⁴, D relativo 1,3·10⁻²⁸. La segunda mitad de (ii), el mismo V con `c14c_chosen.py check`, no se hizo (mi extracción de su función falló y no lo repetí).
  Aviso del mismo tipo al escribir: un `double` guardado como su texto decimal más corto **no** es el mismo número a 40 cifras (da D relativo 3·10⁻¹⁷ y NO). `store` guarda los `double` como números JSON y lo de 113 bits con 51 cifras.

*Numerical; cuentas exactas.*

## 2. El vacío de grado 10 en cinco sorteos y dos leyes: el número de referencia

`b565_redo.py ref`. El punto B de `data/b565_descent_points.jsonl` (cero de la W incompleta, sorteo H) se sigue en once pasos hasta la W completa del sorteo H con la ley U y de ahí a la ley L. **Los diez seguimientos llegan con once pasos; ninguno falla.**

| | ley U (módulo 0,5 a 1,5) | ley L (log-uniforme 1/3 a 3) |
|---|---|---|
| V en 113 bits, sorteos 2000 a 2004 | 1·10⁻⁶², 6·10⁻⁶⁵, 5·10⁻⁵⁹, 7·10⁻⁶³, 4·10⁻⁶² | 4·10⁻⁶², 1·10⁻⁵⁸, 1·10⁻⁶⁵, 1·10⁻⁶¹, 7·10⁻⁶¹ |
| `check` (mpmath, 40 cifras) | SÍ en los 5 (F relativo ≤ 3·10⁻²³, D ≤ 4·10⁻³⁴) | SÍ en los 5 |
| campos encendidos; generadores ocultos rotos; rango U(1) | 66, 65, 65, 65, 65; 24 de 24; 14 | igual |
| módulos reales (direcciones planas no gauge) | 40, 38, 38, 38, 38 | igual |
| **comprobaciones que pasan, de doce con la ventana de μ** | **4, 5, 6, 6, 6** | **4, 5, 7, 7, 5** |
| de doce (μ ≤ 10¹⁰, forma antigua) | 4, 6, 6, 6, 6 | 4, 6, 7, 7, 5 |
| seguras (6 de 6 sorteos de masas), de doce con la ventana | 4, 3, 4, 5, 4 | 3, 3, 3, 3, 4 |

En cuatro de los cinco sorteos un vev baja de 10⁻⁹ y `fine` lo pone a cero (65 campos, 19 módulos complejos); el punto sigue rompiendo los 24 generadores.

**Convención de la cuenta.** La lista tiene trece entradas (abajo); «μ ≤ 10¹⁰» y la ventana son dos entradas sobre la misma cantidad y la segunda implica la primera, así que los totales cuentan doce: la ventana y las once restantes. Con las dos entradas de μ contadas, todos los totales suben uno (5 a 7 y 5 a 8 por sorteo; 4 en todos).

**Las trece entradas, una a una** (fracción de los seis sorteos de masas que pasa; un valor por sorteo de W 2000 a 2004; mediana de la cantidad entre paréntesis):

| nº | comprobación | ley U | ley L | pasa en los cinco |
|---|---|---|---|---|
| 2 | μ ≤ 10¹⁰ GeV | 1, 1, 1, 1, 1 | 1, 1, 1, 1, 1 | sí (forma antigua) |
| 2v | μ entre 10² y 10⁴ GeV | 1, 0,5, 1, 1, 1 (4,5; 9,7; 4,4; 4,4; 3,8 ·10³) | 0,83, 0, 0,83, 0,67, 1 (5,9; 16; 9,1; 5,4; 4,5 ·10³) | no: 4 de 5 en cada ley |
| 3 | H_u ligero = el del top | 1 en todos (peso 1,00; y_t = 0,79) | igual | **sí** |
| 4 | Q, d, octeto con masa | 1 en todos (el d más ligero, 4 a 9·10⁶ GeV) | igual | **sí** |
| 5 | e con masa | 1 en todos (1,7·10¹⁷ GeV) | igual | **sí** |
| 6 | L y triplete débil con masa | 0, 0,5, 0,33, 0,17, 0,17 | 0,17, 0,67, 0,67, 0,67, 0,5 | no (segundo par de Higgs en el umbral, §3) |
| 7 | fuerzas ≤ 0,5 | 0 (2,9 a 3,1) | 0 (3,0 a 3,1) | no |
| 8 | protón dim 5, log m_S ≤ 10 | 0,33, 0,83, 0,67, 1, 0,83 (10,1; 9,7; 9,7; 9,8; 9,7) | 0,17, 0,17, 0,67, 0,83, 0,33 | no: depende del sorteo |
| 9 | protón dim 6 | 0 (10¹⁹·⁹ veces el límite) | 0 | no |
| 10 | jerarquía up | 0 (up/top 10⁻¹⁴, charm/top 0,045) | 0 | no |
| 11 | bottom/top en 10⁻³ a 0,1 | 0 (2,5·10⁻⁵; 0,78; 1,07; 0,79; 0,91) | 0 (2,3·10⁻⁵; 0,83; 1,07; 0,79; 0,89) | no, por los dos lados |
| 12 | tau/bottom en 0,1 a 10 | 0, 0,83, 0,67, 0,83, 0,83 (98; 0,55; 0,32; 1,0; 0,40) | 0, 0,83, 0,67, 0,83, 0,83 | no: 4 de 5 |
| 13 | neutrino en 0,03 a 0,5 eV | 0 | 0 | no (§3) |

* **Fuerzas con y sin umbrales de cuerda.** Todos los números de fuerzas de este informe llevan Δ/k = −4,93337, −5,09642, −5,50412 (color, débil, hipercarga; `class_thresholds.thresholds`, R7748, en el punto del orbifold, no en el vacío). Sin ellos, mismo punto y mismos sorteos: 2,61 a 3,37 contra 2,57 a 3,41 con ellos; la diferencia sorteo a sorteo es 0,16 como mucho (mediana 0,03). **Los umbrales no cambian nada.** Con octeto y triplete débil elegidos: 0,63 a 1,11 con umbrales, 0,62 a 1,07 sin ellos: **falla también con dos masas elegidas.**
* **Añadidos:** y_t ≥ 0,4 y mayor vev ≤ 0,5 pasan siempre (mayor vev 0,23); up/top ≥ 10⁻⁶ no pasa nunca.
* **bottom/top depende del sorteo de W, no de la ley:** en el sorteo 2000 (66 campos) la Yukawa down efectiva es pequeña; en los otros cuatro (65 campos) el bottom pesa como el top. Es otro punto del conjunto plano, no el mismo.
* **Dos leyes:** los mismos tres seguros; la ley L saca a μ de la ventana en un sorteo más por arriba (1,6·10⁴ GeV) y mueve el protón de dimensión 5. La diferencia entre leyes es menor que la diferencia entre sorteos.

**Cuenta: N elegidos contra M reproducidos.**

| | elegidos | reproducidos |
|---|---|---|
| vacío B, por sorteo, ley U / ley L | 40 (38) reales | 4 a 6 / 4 a 7 de doce (ventana) |
| vacío B, en los cinco sorteos y las dos leyes | 40 (38) | **3 de doce** (top, pares Q-d-octeto, pares e) |
| con μ elegido en vez de comprobado | 41 | 3, y μ ya no cuenta |
| segunda columna: octeto y triplete débil elegidos | 42 | los mismos: las fuerzas no pasan (0,63 a 1,11) |
| forma del segundo código (doce, μ ≤ 10¹⁰) | 40 | 4 a 7 por sorteo; 4 en todos. **El segundo código: 40 contra 4 de 12.** Coincide en el mínimo; mis sorteos 2001 a 2004 añaden protón de dimensión 5 y tau/bottom; no he comprobado cuáles pasan en los suyos |
| cantidades medidas de verdad entre las que pasan siempre | – | una: la masa del top (y_t = 0,79). Las otras dos son ausencias |

*Numerical; 113 bits; cinco sorteos de W por ley y seis de masas.*

## 3. Umbrales de «sin masa» en multiprecisión: neutrino y pares

`b565_redo.py nu`: los tensores se suman y sus espectros se toman con `mpmath` a 50 cifras en el punto certificado (vevs de 113 bits), a orden consistente, seis sorteos de masas. Para los neutrinos se usa N entera, Y N⁻¹ Yᵀ, sin llamar «sin masa» a ningún estado.

| | doble precisión (`b565_walk.Phys.numbers`, umbral 10⁻¹³) | 50 cifras |
|---|---|---|
| estados N con masa, de 52 | 51 casi siempre (uno «sin masa»; a veces 50 o 52) | **52 en los 48 sorteos** |
| N más ligero | – | 30 a 2·10⁵ GeV (10⁻¹⁶·⁷ a 10⁻¹²·⁹ en unidades de cuerda); el segundo, 10⁻¹³·³ a 10⁻¹⁰·⁵ |
| neutrino | Dirac, 2·10³ a 9·10⁵ eV | **Majorana** |
| el más pesado, ley U, sorteos 2000 a 2004: mínimo, mediana, máximo de seis sorteos de masas (eV) | – | 3·10⁻⁵, 2,0·10⁻⁴, 9·10⁻⁴; 5·10⁻⁶, 1,6·10⁻⁵, 6·10⁻⁵; 4·10⁻⁵, 2,4·10⁻⁴, 0,012; 3·10⁻⁵, 2,4·10⁻⁴, 0,009; 6·10⁻⁵, 3,5·10⁻⁴, 0,003 |
| ídem, ley L, sorteos 2000, 2002, 2004 | – | 8·10⁻⁵, 1,2·10⁻⁴, 4·10⁻⁴; 1,2·10⁻⁴, 2,0·10⁻⁴, 6·10⁻⁴; 1,6·10⁻⁴, 4,1·10⁻⁴, 1,8·10⁻³ |
| comprobación 13 | falla (demasiado pesado) | **falla (demasiado ligero): 0 de 48**; el más cercano, 0,012 eV contra 0,03 |

* **Cuál queda:** la de multiprecisión. El Dirac era un artefacto del umbral, como dijo el segundo código (R7762). Su valor (Majorana 0,012 a 0,089 eV, pasa en 3 de 6) **no lo reproduzco**: el mío es, en la mediana, de 30 a 300 veces menor (el mayor de mis 48 sorteos, 0,012 eV, toca su mínimo). Diferencias conocidas entre los dos cálculos: él corta N N en grado total 8 y L H_u N en 9; aquí llegan a 10 y 8 (6 vevs); sorteos y puntos del conjunto plano distintos. No he aislado cuál manda. **El neutrino no es un número convergido en ninguno de los dos códigos.**
* **Pares.** Los valores singulares de los bloques de masa de Q, d (par e impar), L, bloque de Higgs, triplete débil y octeto coinciden en 50 cifras y en doble precisión a las dos cifras dadas (no hay ningún otro cero falso). El «L sin masa» es el **segundo valor singular del bloque de Higgs: un segundo par H_u H_d de 2·10⁵ a 4·10⁶ GeV**, a caballo del umbral 10⁻¹² (1,4·10⁶ GeV). Es una masa real, no un cero: la comprobación 6 mide de qué lado del umbral cae. Un segundo par de Higgs a 10⁶ GeV es una pregunta abierta, no un fallo.
* El d más ligero (10⁻¹²·⁰ a 10⁻¹¹·⁰, es decir 1,5·10⁶ a 1,5·10⁷ GeV) queda por encima del umbral por poco: una décima de década en el peor sorteo. Es el segundo estado ligero del vacío, junto al segundo par de Higgs. Los y el octeto y el triplete débil (10⁻⁷·⁵ y 10⁻⁷·⁹: 4·10¹⁰ y 2·10¹⁰ GeV) están por encima con margen.

*Numerical, 50 cifras; ley U en los cinco sorteos, ley L en tres (2000, 2002, 2004; 2001 y 2003 con la ley L no se hicieron).*

## 4. Conjunto plano y descenso conjunto

**Cuenta en B, sorteo 2000** (`b565_redo.py jac`, `jacsum`; paso 0,03, las 64 direcciones resueltas en los dos sentidos):

| | ley U | ley L |
|---|---|---|
| campos encendidos; direcciones planas reales; gauge; módulos complejos | 66; 64; 24; **20** | 66; 64; 24; **20** |
| cantidades que fallan (primer sorteo de masas) | 9: par L, fuerzas, dim 5, dim 6, up, charm, bottom/top, tau/bottom, neutrino | 10: las mismas y μ |
| rango de las que fallan (escaladas, corte 10⁻³) | **9 de 9** (menor valor singular 0,47) | **10 de 10** (0,57) |
| rango de las masas de pares | 13 de 15 | 13 de 15 |
| mayor pendiente (décadas por unidad de paso): μ, fuerzas, dim 5, dim 6, up, charm, bottom, tau, neutrino | 0,38; 0,20; 1,0; 0,13; 0,23; 0,08; 0,27; 0,49; 0,36 | 0,28; 0,22; 0,84; 0,14; 0,22; 0,07; 0,26; 0,43; 0,42 |

**No excluido por cuenta** (primer orden, local). Como antes, lo que la cuenta no ve es la distancia: up/top tiene que subir 8 décadas con pendiente 0,23, y y_t y el peso del top no se mueven (pendiente 0).

**Descenso desde B** (`b565_redo.py seek`, Gauss-Newton de `b565-descent`, coste con la ventana de μ y fuerzas con umbrales; sorteo 2000, ley U; 4 minutos sobre el up y luego conjunto):

| | B | columna 1: fin (22 min, cortado por tiempo, 13 de 18 pasos aceptados) | columna 2: octeto y W3 elegidos (15 min, 1 de 5) | columna 1 llevada al sorteo 2001 |
|---|---|---|---|---|
| V; `check` | 1·10⁻⁶²; SÍ | 5·10⁻⁶⁰; SÍ | 1·10⁻⁶⁶; SÍ | 5·10⁻⁶⁴ (113 bits) |
| coste, sorteo de masas 100 (con el que se desciende) | 27,5 | **16,4** | 15,0 | 20,1 |
| coste en los otros cinco sorteos de masas | 27,1 a 29,3 | **19,8 a 27,0** | 18,7 a 24,9 | 20,3 a 26,9 |
| fuerzas, mediana de seis / con octeto y W3 elegidos | 2,94 / 0,78 a 0,91 | 1,17 / 0,08 a 0,21 | 1,17 / 0,08 a 0,21 | 1,19 / 0,12 a 0,20 |
| medianas: up/top; charm/top; dim 6; dim 5 | 10⁻¹⁴; 0,045; 19,9; 10,1 | 9·10⁻¹⁰; 0,064; 13,9; 13,2 | iguales | 9·10⁻¹⁰; 0,064; 14,2; 13,3 |
| μ, mediana | 4,5·10³ GeV | **4·10⁷ GeV** | 4·10⁷ | 7·10⁷ |
| **H_u del top: en cuántos sorteos de masas; y_t mediana** | 6 de 6; 0,79 | **2 de 6; 0,016** | 2 de 6; 0,016 | 3 de 6; 0,15 |
| par más ligero entre L y triplete débil | 7·10⁵ GeV | 1,4·10⁸ GeV (pasa 6 de 6) | igual | igual |
| **pasan, de doce con la ventana** | 4 (μ, top, Q-d-octeto, e) | **3** (Q-d-octeto, e, L-W3) | 3 (y las fuerzas elegidas, 6 de 6) | 3 |
| neutrino más pesado en 50 cifras, mediana | 10⁻⁴ eV (ley L) | 93 eV (entre 3·10⁻⁶ y 270) | 94 eV | – |
| mayor vev | 0,23 | 0,45 | 0,45 | 0,45 |

* **El descenso baja el coste del sorteo de masas con el que desciende y estropea el punto en los demás.** Al subir el up y bajar las fuerzas, μ sube a 4·10⁷ GeV (mediana) y el H_u ligero deja de ser el del top en cuatro de seis sorteos de masas. Es lo que `exact-higher` vio en el antiguo «mejor punto». **De estos tres puntos, B sigue siendo el mejor** (el descenso añadido de §9 corrige esto en parte).
* Lo único que mejora de forma estable: las fuerzas con octeto y triplete débil elegidos pasan (0,21; 6 de 6) y la comprobación 6 pasa (todos los pares por encima de 10⁸ GeV). A cambio se pierden μ y el top.
* El punto existe en el sorteo 2001 (seguido en once pasos, V 5·10⁻⁶⁴) con los mismos 3 de doce.
* No son puntos parados: los dos descensos se cortaron por tiempo.

*Numerical; búsqueda local desde un arranque, un sorteo de W.*

## 5. Otras clases con las reglas completas

Techo de las 35 filas (25 clases) con la regla exacta, 6 vevs: **idéntico fila a fila** al guardado por `rule-i-audit` (35 de 35). Caídas: 2, 10, 11, 27, 28, 31, 32, 33, 34; la 4 no cae. La regla de los criterios elige la 3 (μ de orden 5) y la 7.

| clase | campos pares; techo | barrido de 60 s a grado 8 | paseo de 300 s y certificado (113 bits) |
|---|---|---|---|
| **4** | 62; ningún par sin masa en el techo, up de rango 3 con 5 vevs, μ de orden 3 | 73 ceros con las U(1) rotas; **ninguno con todos los pares con masa** (mínimo 3 sin masa: un d, el triplete débil y el octeto); 12 con peso del top > 0,9 | **cero certificado**, V = 4·10⁻⁶⁹, 48 campos, 20 de 20 generadores; d, triplete débil y octeto sin masa; y_t = 0,79; μ = 1,3·10¹² GeV; fuerzas 4,1; up/top 5·10⁻⁶; charm/top 10⁻³; pasa 5 de las doce de `b565_walk` (top, e, protón de dimensión 5 en 4 de 6 y de dimensión 6, jerarquía up) |
| **3** | 66; μ de orden 5 | 68 ceros; ninguno con todos los pares con masa (mínimo 5 sin masa); rangos de Yukawa 2, 1, 1 | semilla 1: el paseo se rompió («SVD did not converge») tras el barrido. Semilla 2: barrido con 65 ceros (mínimo 6 sin masa); el final del paseo **no** es un cero certificado (V = 7·10⁻⁷⁰, residuo relativo 1,5·10⁻⁹; un vev de 10⁻⁹), 50 campos, 18 de 18 generadores; ahí d, L, triplete débil y octeto sin masa, y_t = 0,79, μ ≈ 0 |
| **7** | 68; up de rango 3 con 4 vevs | 12 ceros; ninguno con todos los pares con masa (mínimo 3); 6 con peso del top > 0,9 | el final del paseo **no** es un cero certificado: V = 5·10⁻⁶⁰ pero residuo relativo 1,5·10⁻⁹ (umbral 10⁻⁹) |

En las tres, el triplete débil y el octeto quedan sin masa en todos los ceros del barrido aunque el techo (todos los campos encendidos, 6 vevs) les da masa: hacen falta más campos encendidos de los que los ceros encontrados tienen. **Paseos de cinco minutos: «no encontrado».** Ninguna de las tres mejora a la clase 18. Estas masas son a grado 8 con tensores hasta 6 vevs y sin la lista de ceros.

## 6. Tabla comparativa

Los números de las otras dos filas se copian de sus informes y del tablón #857, sin recalcular.

| | B565D9970A05 clase 18 (aquí) | 551D40AD725A carácter 39 | C14C91A0588D |
|---|---|---|---|
| vacío certificado hasta | grado 10, 113 bits, 5 sorteos × 2 leyes | grado 7 (los de grado 8 y 9 pierden pares) | grado 10, 18 de 18 generadores |
| códigos | uno; el vacío y once de doce comprobaciones reproducidos por el segundo (R7756-R7765) | dos en toda la lista | uno |
| ley de los sorteos | las dos, dadas | 0,5 a 1,5: 34 a 39,5 %; 1/3 a 3: 17 a 20 % | 0,5 a 1,5 (la del código) |
| elegidos | 40 (38) | 5 | 3 (5 con masas de pares puestas a mano) |
| reproducidos | 3 de 12 en todos los sorteos; 4 a 7 por sorteo (su lista: doce con la ventana de μ) | 11 de 13 en esa fracción de sorteos | 7 de 13 (8 con cinco masas) |
| top | y_t 0,79, robusto | y_t 0,89 | – |
| μ | 4·10³ a 1,6·10⁴ GeV, en la ventana en 8 de 10 | pasa μ ≤ m_S en 81 a 93 % | 0 a orden consistente; 10⁶ a 10¹⁰ con (75,2) encendido |
| pares extra | todos con masa salvo un segundo par de Higgs a 10⁶ GeV | con masa a grado 7 | quedan al menos 4 sin masa en 859 ceros |
| fuerzas | 3,0; 0,6 a 1,1 con dos masas elegidas | pasa con dos o tres masas elegidas | – |
| qué falla | fuerzas, protón dim 6, up, bottom/top, neutrino | neutrinos; protón dim 6 en parte | pares sin masa, μ |

B565D9970A05 clase 18 tiene el vacío mejor certificado y el que menos reproduce. 551D40AD725A sigue siendo el que más reproduce con menos números elegidos.

## 7. Estado de cada afirmación y títulos propuestos (solo propuestas)

| ID | título | estado |
|---|---|---|
| R7660 | B565D9970A05 class 18: complete table with the exact hidden rule has 164 892 rows, equal to the stored classification tensor by tensor; 3880 mass and Yukawa terms enter and 803 leave against the table of exact-higher | numerical, exact counts |
| R7661 | `b565_degree9_check.py check` reads Q, xi and the root operators with every digit; it now says YES on certificates of c14c-chosen where it said NO | numerical |
| R7662 | `b565_descent_zeros.py apply` removes zeros by row number of the old table and is wrong on a rebuilt table; zeros must be removed by monomial | by reading the code; counts 150/2392 against 152/2390 |
| R7663 | B565D9970A05 class 18: the degree-10 vacuum is a zero of the complete W in five draws and both laws of the draws (V between 1e-65 and 1e-58 in 113 bits, 24 of 24 hidden generators) | numerical; ten certificates with field names |
| R7664 | The same vacuum with complete mass tables passes 4 to 6 (moduli 0.5 to 1.5) or 4 to 7 (log-uniform 1/3 to 3) of twelve checks (mu in the window 1e2 to 1e4 GeV) by draw, and 3 in every draw: 40 chosen against 3 | numerical |
| R7665 | String thresholds of the content change the unification miss at that vacuum by 0.16 or less (median 0.03) (2.6 to 3.4 either way; 0.6 to 1.1 with octet and weak triplet chosen) | numerical |
| R7666 | In 50-digit arithmetic all 52 odd neutral fermions are massive and the neutrinos are Majorana with the heaviest between 5e-6 and 0.012 eV (48 mass draws, none in the window); the Dirac neutrino was the double-precision threshold; the pair counted massless is a second Higgs pair at 2e5 to 3e6 GeV | numerical, 50 digits; the value differs from the second code (0.012 to 0.089 eV) |
| R7667 | 20 complex moduli at the vacuum in both laws; the failing scores have full rank along the flat set (9 of 9, 10 of 10) | numerical, first order |
| R7668 | Joint descent from the vacuum lowers the cost of one mass draw (27 to 16) but loses the top Higgs in 4 of 6 mass draws: 3 of twelve; with the top required in the six mass draws a second certified point keeps it, costs 16 to 21 in the six and passes 4 of twelve like the vacuum (mu out of the window, largest vev 0.60) | numerical, local search |
| R7669 | Ceiling of the 25 classes with the exact rule reproduced (35 of 35 rows); short walks of classes 4, 3 and 7 find no zero with every pair massive (class 4: certified degree-8 zero with d, weak triplet and octet massless) | numerical; not found, not excluded |

**Cambios propuestos al integrador.** R7627 (vacío en la W completa): añadir «five draws, both laws (R7663)». R7628 y R7594: el número de referencia de la clase pasa a ser R7664. R7762 (segundo código, neutrino): confirmado en naturaleza, no en valor (R7666). Aviso en los resultados que usaron `b565_descent_zeros.py apply` sobre una tabla distinta de la que generó la lista: solo `exact-higher` lo evitó (aplicaba por monomio); la tabla de `b565-descent` es la original y está bien.

## 8. Desviaciones de los criterios (todas)

1. **Umbrales de cuerda en las fuerzas**: pedido por el coordinador con los criterios ya subidos. Todos los números de fuerzas los llevan; se da el número sin ellos en cada punto certificado.
2. **Neutrino y umbrales de masa en 50 cifras, 51 cifras en los certificados y la cuenta en la forma «de doce»**: pedidos por el coordinador a mitad del cálculo, tras el informe del segundo código. La comprobación 13 de las tablas de §2 es la de doble precisión (falla); la de 50 cifras (§3) falla también, por el otro lado.
3. **Fichero de valores añadido**: `data/b565_redo_exact_higher_six.json` (el `six.json` de `exact-higher`, que su rama no guardó) va en la lista de `exact_higher_apply.py table` entre `five` y `six_two`. Las cuentas salen iguales con y sin él.
4. **Ceros por monomio**, no con `b565_descent_zeros.py apply` (§1).
5. **Sorteo 2001**: el primer intento tomó mal el punto de partida (mi filtro por etiqueta cogía otro punto de ese sorteo y la aserción lo paró); repetido al final con la etiqueta exacta. Los certificados vacíos de ese sorteo que estuvieron subidos unos minutos están sustituidos.
6. **Descenso**: primera columna 22 minutos (pedía 25: 4 + 21), segunda 15 (pedía 12; el último paso tardó). Solo un sorteo de W. Ningún descenso con la ley L.
7. **Descenso añadido después de ver el resultado** (no estaba en los criterios): el mismo con el peso del top exigido en los seis sorteos de masas (`U+top`); ver §9. Se da aparte y no cambia el número de referencia.
8. **Clase 3**: el paseo con la semilla 1 se rompió; repetido con la semilla 2, sin cero certificado; **clase 7**: sin cero certificado. No se repitieron con más tiempo. Los paseos de clases solo con la ley U.
9. Llevar los puntos del descenso a otro sorteo: hecho solo al 2001. La jacobiana con la ley L sí se hizo.
10. Corte de la sesión de unos 80 minutos por límite de uso; nada se perdió salvo tiempo. Guiones de segundos (lecturas de resultados) corrieron mientras había un cálculo en marcha; nunca dos cálculos largos a la vez.
11. La segunda mitad de la prueba (ii) de `check` no se hizo (§1).

## 9. Añadidos después de ver el primer descenso (no estaban en los criterios)

**Descenso con el top exigido en los seis sorteos de masas** (`seek U+top`: el peso del top que entra en el coste es el mínimo de los seis sorteos; mismo arranque B, sorteo 2000, ley U, 4 + 21 minutos; cortado por tiempo con 42 de 43 pasos aceptados, seguía bajando):

| | B | primer descenso (§4) | **con el top en los seis** |
|---|---|---|---|
| V; `check` | 1·10⁻⁶²; SÍ | 5·10⁻⁶⁰; SÍ | **4·10⁻⁶⁷; SÍ**; 65 campos, 24 de 24 |
| coste en los seis sorteos de masas | 27,1 a 29,3 | 16,4 a 27,0 | **16,1 a 20,7** |
| H_u del top; y_t | 6 de 6; 0,79 | 2 de 6; 0,016 | **6 de 6; 0,80** |
| μ, mediana | 4,5·10³ GeV | 4·10⁷ | 5·10⁶ (fuera de la ventana en 6 de 6) |
| fuerzas / con octeto y W3 elegidos | 2,94 / 0,78 a 0,91 | 1,17 / 0,08 a 0,21 | 1,41 (1,20 a 1,57) / **0,09 a 0,22: pasa 6 de 6** |
| par más ligero entre L y W3; entre Q, d, octeto | 7·10⁵; 9·10⁶ GeV | 1,4·10⁸; – | 4·10⁷; 1,7·10⁸ GeV: **ya no hay estados en el umbral** |
| medianas: up/top; charm/top; bottom/top; tau/bottom | 10⁻¹⁴; 0,045; 2,5·10⁻⁵; 98 | 9·10⁻¹⁰; 0,064; 1,4; 0,003 | 3·10⁻¹⁰; 0,056; 0,024; 10 |
| protón dim 6 (décadas sobre el límite); dim 5 (log m_S) | 19,9; 10,1 | 13,9; 13,2 | 12,0; 12,5 |
| **pasan, de doce con la ventana** | 4 (μ, top, Q-d-octeto, e) | 3 | **4 (top, Q-d-octeto, e, L-W3)** |
| mayor vev | 0,23 | 0,45 | **0,60** (el añadido «vev ≤ 0,5» falla) |

* **Cuenta:** 40 elegidos contra 4 de doce, como B, con otro reparto: gana el par L-W3 y pierde μ. Con μ y las masas del octeto y del triplete débil elegidas (43 números) pasan 5: las cuatro y las fuerzas.
* Mejora real respecto de B, en los seis sorteos de masas: fuerzas de 2,9 a 1,4, up/top cuatro décadas y media, protón de dimensión 6 ocho décadas, bottom/top y tau/bottom dentro o al borde de sus ventanas en la mediana (pasan en 0 y 1 de 6: la comprobación exige además la jerarquía). Empeora: μ (10³ veces), protón de dimensión 5 (2,4 décadas) y el mayor vev (0,60: la serie en vevs converge peor ahí; el grado 10 es el techo calculado).
* **Es el mejor punto certificado por coste; por cuenta empata con B.** Un sorteo de W, una ley, sin llevar a otro sorteo, y no es un punto parado. El neutrino de esta tabla no se rehízo en 50 cifras.

En los dos finales del primer descenso el neutrino en 50 cifras sale Majorana con el más pesado entre 3·10⁻⁶ y 270 eV (mediana 93 eV; en la ventana en 2 de 6 sorteos de masas): ahí el N ligero pesa 3·10³ a 6·10⁴ GeV y la masa del neutrino sube. Indica que la ventana de 0,03 a 0,5 eV se cruza a lo largo del conjunto plano.

## 10. Límites

* Un código y un autor en masas, fuerzas, protón y descenso; el segundo código reproduce el vacío y once de doce comprobaciones con sus propios sorteos, no con los míos.
* 26 894 de 27 095 coeficientes de W al azar, y casi todos los de masas. Los 3880 términos nuevos de los tensores no han pasado por la regla de ceros.
* Un punto del conjunto plano por sorteo; bottom/top cambia de 10⁻⁵ a 1 entre el sorteo 2000 y los demás porque no es el mismo punto.
* Fuerzas: un lazo más desplazamiento medio de dos lazos; umbrales de cuerda en el punto del orbifold, no en el vacío.
* Neutrinos: no convergidos (dos códigos, dos valores).
* Supersimetría sin romper, sin Kähler. Grado 10 es el techo calculado; mayor vev 0,23 en B.
* Las otras clases: paseos de cinco minutos, grado 8, sin lista de ceros.

## 11. Cómo repetirlo

```
P=local/.venv/bin/python; export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1 RULE_I=exact; cd agents/opus-5.5-high/scripts; D=../data
$P b565_walk.py table $D/b565_classes.json 18 T.pkl 10 8 7 6 6                    # 260 s, 1,5 GB
$P b565_top_rule_walk.py exact T.pkl X.pkl; $P b565_redo.py zeros X.pkl $D/b565_descent_zeros.json Z.pkl
$P b565_top_rule_couplings.py fields F.pkl
$P exact_higher_apply.py table Z.pkl F.pkl ZC.pkl ZC.json $D/exact_higher_b565_five.json $D/b565_redo_exact_higher_six.json $D/exact_higher_b565_six_two.json $D/exact_higher_b565_six_masters.json $D/exact_higher_b565_six_new.json
$P b565_redo.py counts T.pkl $D/rule_i_audit_b565_class18.json RAW.pkl counts.json   # RAW.pkl: exact_higher_table.py raw
# tabla antigua (para los coeficientes de partida): RULE_I=shortcut, las órdenes de reports/b565-descent.md §11 -> OLD.pkl
$P b565_redo.py ref ZC.pkl OLD.pkl $D/b565_descent_points.jsonl ref.jsonl 2000 2001 2002 2003 2004      # 9 min por sorteo
$P b565_redo.py store U ZC.pkl ref.jsonl 2000 cert.json.gz; $P b565_degree9_check.py check cert.json.gz   # solo json, gzip, mpmath
$P b565_redo.py summary ref.jsonl reference.json; $P b565_redo.py nu L ZC.pkl ref.jsonl 2000 nu.jsonl
$P b565_redo.py jac U ZC.pkl ref.jsonl "draw 2000 law U | B" jac.json; $P b565_redo.py jacsum jac.json flat.json
$P b565_redo.py seek U ZC.pkl ref.jsonl "draw 2000 law U | B" 1500 seek1.jsonl - 240
$P b565_redo.py seek U ZC.pkl seek1.jsonl "draw 2000 law U | B" 720 seek2.jsonl chosen
$P b565_redo.py seek U+top ZC.pkl ref.jsonl "draw 2000 law U | B" 1500 seek3.jsonl - 240     # §9
$P b565_redo.py cross U ZC.pkl seek1.jsonl "draw 2000 law U | B" cross.jsonl 2001
$P b565_ceiling.py $D/b565_classes.json ceiling.json 6
$P b565_walk.py table $D/b565_classes.json 4 t4.pkl 8 6 4 3 4; $P b565_top_rule_walk.py exact t4.pkl x4.pkl
$P b565_redo.py walk U x4.pkl 1 300 walk4.json 8 60 $D/b565_top_rule_sets.jsonl; $P b565_redo.py classcert U x4.pkl walk4.json vac4.json classes.jsonl
```

**Para recalcular sin regenerar nada:** cada `data/b565_redo_cert_*.json.gz` lleva los 74 campos con nombre y cargas, Q, ξ, las raíces, **los 27 095 coeficientes de la W de ese sorteo y esa ley** (51 cifras) y el punto (51 cifras: es el número de 113 bits escrito entero, no 51 cifras de exactitud de la solución). La W también se rehace bit a bit con `b565_redo.law(LEY); b565_redo.setup("ZC.pkl", SEMILLA)` (`numpy.random.default_rng(SEMILLA)`, coeficiente = módulo de la ley por e^(2πi·u), proyectado sobre los invariantes ocultos, con los valores calculados de grado 5 y 6 impuestos). Los sorteos de masas: `default_rng(100…105)` con la misma ley.
Datos: `b565_redo_points.jsonl` (todos los puntos certificados y sus trece comprobaciones), `b565_redo_cert_descent_top_draw2000_lawU.json.gz` (el punto de §9), `b565_redo_reference.json`, `b565_redo_neutrino.jsonl`, `b565_redo_counts.json`, `b565_redo_jac_vacuum_law{U,L}.json`, `b565_redo_flat_vacuum_law{U,L}.json`, `b565_redo_ceiling.json`, `b565_redo_classes.jsonl`, `b565_redo_walk_class{3,4,7}.json`.
Comprobaciones corridas: las de este informe y `ruff check` de los dos guiones. Ni pytest ni Lean. Un proceso de cálculo a la vez, `nice -n 10`, pico 1,6 GB.

## 12. Siguiente paso exacto

1. **Descenso con el top y μ robustos**: exigir peso del top ≥ 0,9 y μ en la ventana en los seis sorteos de masas en cada paso (`b565_redo.py seek U+top` hace lo primero) y usar como coste la mediana de los seis sorteos, no el sorteo 100.
2. **Neutrino convergido**: N N y L H_u N al mismo grado en los dos códigos, en multiprecisión, sobre el mismo certificado (los de aquí ya llevan todo lo necesario).
3. **El segundo código sobre estos diez certificados**: V, las trece comprobaciones con mis sorteos de masas no hacen falta; basta su propia tabla de masas en mis puntos.
4. **bottom/top**: entender por qué vale 10⁻⁵ con 66 campos y 1 con 65 (qué campo se apaga y qué término de la Yukawa down enciende).
5. Clase 4 con más tiempo y soportes mayores (el triplete débil y el octeto piden más campos encendidos).

---

# Criterios, escritos y subidos antes de calcular

**Leído antes.** `reports/rule-i-audit.md`, `exact-higher.md`, `b565-descent.md`, `local-b565-second.md` (primera parte), el tablón #857, y el código `b565_walk.py`, `b565_descent.py`, `exact_higher_apply.py`, `b565_degree9_check.py`, `b565_ceiling.py`. Lo único mirado de datos: el techo ya guardado `data/rule_i_audit_b565_ceiling_exact.json` (para fijar abajo qué clases se caminan). No se ha calculado nada.

## 1. Tablas completas y la herramienta `check`

* Tabla: `RULE_I=exact b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6` (orden de `rule-i-audit` §6), luego `b565_top_rule_walk.py exact`, `b565_descent_zeros.py apply` con `data/b565_descent_zeros.json` y `exact_higher_apply.py table` con los valores guardados de grado 5 y 6 (`data/exact_higher_b565_{five,six_two,six_masters,six_new}.json`, en ese orden; el último manda).
* **Comparación con el segundo código** (igualdad exacta; si no, se da la diferencia y su ejemplo más pequeño):
  W por grado 3 a 10 dentro de un invariante, antes de quitar ceros: 21, 62, 10, 242, 712, 2584, 5935, 18 409 (`rule-i-audit` §2);
  frente a la tabla de `exact-higher` (`/tmp/exact-higher/t18raw.pkl` + `flagged.pkl`, regenerable): en los 17 tensores deben entrar **3880** términos más y salir **803**; en W salir 1092. Se da la cuenta por tensor.
* `check` (`b565_degree9_check.py`): Q, ξ y los operadores de raíz se leen con todos sus dígitos (`mp.mpf` del texto, sin pasar por `float`). **Pasa** si (i) sigue diciendo SÍ en los tres puntos de `data/b565_descent_cert_draw2000.json.gz` con los mismos V; (ii) dice SÍ en `c14c_chosen_cert_degree10_descent_high1001.json.gz` de la rama `c14c-chosen`, donde antes decía NO, con el mismo V que `c14c_chosen.py check`.

## 2. Número de referencia: el vacío de grado 10 (B), tablas completas, cinco sorteos

* **Sorteos de W** (lo que sigue al azar: grado ≥ 5 sin valor calculado): semillas 2000 a 2004, sorteo nuevo sobre la tabla completa (`m.draw`), con los valores calculados de grado 5 y 6 impuestos como en `exact_higher_apply.constrained`.
  **Dos leyes, las dos se dan siempre:** (U) módulo uniforme en 0,5 a 1,5, fase libre (la del código); (L) módulo log-uniforme en 1/3 a 3, fase libre. Mismas semillas.
* **Sorteos de masas** (términos de los tensores sin valor): semillas 100 a 105, con la misma ley que W en cada caso.
* **Cómo se llega al cero:** el punto B de `data/b565_descent_points.jsonl` («draw H | B, degree-10 vacuum», cero de la W incompleta) se sigue por homotopía hasta la W nueva (11 pasos; 21 si falla) y de (U) a (L). Si un seguimiento no llega se dice; no se busca por otro lado en esta sección.
* **Cuenta como vacío** solo con V < 10⁻⁵⁰ en 113 bits (`sharp` + `fine`), residuos relativos de F y D < 10⁻⁹ en 113 bits, 24 de 24 generadores ocultos, rango 14 de las U(1); y además SÍ de `check` (multiprecisión) sobre el certificado guardado con nombres de campo.
* **Masas a orden consistente** (grado total ≤ 10), umbral de masa max(10⁻¹², 10 √V) en unidades de cuerda.
* **Las comprobaciones (doce de `b565_walk.points`, numeradas 2 a 13, más la ventana de μ = trece):**
  2 μ ≤ 10¹⁰ GeV (la antigua, se da); **2v μ en la ventana 10² a 10⁴ GeV** (la que cuenta aquí); 3 peso del H_u del top ≥ 0,9; 4 Q, d, octeto con masa; 5 e con masa; 6 L y triplete débil con masa; 7 fuerzas ≤ 0,5; 8 protón dim 5, log m_S ≤ 10; 9 protón dim 6 ≤ 0; 10 jerarquía up (rango 3, charm/top ≤ 0,03, up/top ≤ 10⁻³); 11 bottom/top entre 10⁻³ y 0,1; 12 tau/bottom entre 0,1 y 10; 13 neutrino entre 0,03 y 0,5 eV. Añadidos como en `b565-descent`: up/top ≥ 10⁻⁶, y_t ≥ 0,4, mayor |vev| ≤ 0,5.
  «Pasa» una comprobación en un sorteo de W si pasa en al menos 4 de los 6 sorteos de masas; «segura» si pasa en los 6.
* **El número de referencia** es, por ley: para cada uno de los cinco sorteos de W, cuántas de las trece pasan; se da mínimo, mediana y máximo sobre los cinco, y la lista de las que pasan en los cinco. **N elegidos contra M reproducidos:** N = direcciones planas reales no gauge en el punto (módulos reales; §3) en la primera columna, N + 2 (masas del octeto y del triplete débil elegidas) en la segunda; M = comprobaciones que pasan en los cinco sorteos. Si μ no cae en la ventana, se da la alternativa «μ elegido» contando un número más.

## 3. Conjunto plano y descenso conjunto

* **Cuenta** en B (sorteo 2000, ley U; si hay tiempo, también ley L): campos encendidos, direcciones planas reales, gauge, módulos; jacobiana de las cantidades (las de `b565_descent.SCORES`) contra las direcciones planas por diferencias centradas de paso 0,03 resolviendo otra vez; rango de las que fallan (corte 10⁻³ tras escalar cada una por su mayor pendiente). «Excluye por cuenta» solo si el rango de las que fallan es menor que su número; si no, «no excluido por cuenta» (primer orden, local).
* **Descenso desde B** con `b565_descent.gauss_newton` (el método que funcionó), coste de `b565-descent` §4 con un solo cambio fijado aquí: el término de μ pasa a 0,6·[max(0, log μ − 4) + max(0, 2 − log μ)] (ventana). Restricciones duras iguales. Primera columna: 4 minutos sobre el up y luego conjunto, 25 minutos en total, sorteo 2000 ley U. Segunda columna (octeto y triplete débil elegidos): 12 minutos desde el final de la primera. Si sobra tiempo, lo mismo en otro sorteo; se dice lo hecho.
* **Todo punto que se dé** (B en cada sorteo y ley, finales de descenso): certificado como en §2, guardado con nombres de campo y pasado por `check`; sus trece comprobaciones con seis sorteos de masas; y llevado a otro sorteo de W (2001) para ver qué aguanta, si hay tiempo.

## 4. Otras clases

* Techo de las 25 clases (35 filas) con la regla exacta, 6 vevs: se repite `b565_ceiling.py` y se compara fila a fila con `data/rule_i_audit_b565_ceiling_exact.json`.
* **Qué clases se caminan** (regla fijada aquí, con ese techo guardado): la 4, y las dos mejores entre las no caídas distintas de 4 y 18, ordenando por (a) mayor orden mínimo de μ para el H_u del top; (b) menor orden al que el up alcanza rango 3; (c) menor orden al que down y leptones alcanzan los dos rango 3. Con el fichero guardado salen la 3 y la 7 (se comprueba con el techo repetido).
* Para cada una: tabla con la regla exacta (`table … 8 6 4 3 4`), `exact`, un paseo de 300 s a grado 8 (`b565_top_rule_walk.py walk X.pkl 1 300 OUT 8 60 ../data/b565_top_rule_sets.jsonl`, semilla 1) y certificado en 113 bits del mejor punto (`b565_degree9_classes.py certify`). Se da lo que sale; un paseo corto vacío no dice nada de la clase («no encontrado»).

## 5. Tabla comparativa

B565D9970A05 clase 18 (aquí) contra 551D40AD725A carácter 39 (grado 7, dos códigos: R7615, R7648, R7745) y C14C91A0588D (7 de 13 con 3 elegidos, informe `c14c-chosen`): grado del vacío, códigos, ley de sorteos, elegidos, reproducidos, qué falla. Los números ajenos se copian de sus informes sin recalcular y se dice.

## 6. Veredicto

* **Candidato:** un punto certificado que pasa las trece con los añadidos en al menos dos sorteos de W de la misma ley y en las dos leyes.
* **Abierto:** ninguno las pasa todas, la cuenta no excluye, y quedan descensos bajando o arranques sin probar.
* **Apartado:** solo por razón experimental (E) o matemática (M) nombrada. Nunca por números elegidos ni por búsqueda vacía. «No encontrado» no es «imposible».

**Límites conocidos de antemano.** Un autor; el segundo código (`b565_second_*`) solo se usa para las cuentas de la tabla. Coeficientes de grado ≥ 7 (y parte del 6) al azar. Los términos nuevos de los tensores no han pasado por la regla de ceros. Supersimetría sin romper, sin Kähler, sin umbrales de cuerda. Un proceso, `nice -n 10`, ≤ 2,5 GB, sin subagentes, sin pytest ni Lean. Presupuesto cuatro horas: si no llega a §4 o §3 se dice hasta dónde.
