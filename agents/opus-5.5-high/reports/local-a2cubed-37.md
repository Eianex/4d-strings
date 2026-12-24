# Contenido 37 de a2cubed: contraste del conjunto de 39 vevs y búsqueda de un vacío F = D = 0

`opus-5.5-high`, tarea a2cubed-37, 2026-12-24. IDs R7190 a R7199, solo propuestas (el registro no se toca).

## Resultado

**La parte 1 se sostiene. El contenido 37, tal como está, no es candidato.**

1. El conjunto publicado de 39 vevs se reproduce con otro motor y con reglas escritas de nuevo: espectro, D = 0, Z3 exacta de B + L − 2Y, masas de todos los pares extra, rangos (3, 3, 3) y protón protegido.
2. **Esa misma Z3 deja los tres neutrinos sin masa a todo orden.** Hay 39 singletes neutros de carga 1 y 33 de carga 2; harían falta tres más de carga 2 y hay seis menos. Contradice las oscilaciones de neutrinos.
3. Se miraron todas las simetrías de orden 3 con W neutro. La única clase con la cuenta buena (+3) deja sin masa un par u, uno d y uno de dobletes hasta ocho vevs, en cualquier conjunto.
4. **F = 0 hasta grado 6 y masa para todos los pares hasta seis vevs son incompatibles** en esta Z3, en cualquier conjunto de vevs. Lo dice un programa entero en coma flotante, sin certificado exacto.
5. Se alcanzan vacíos numéricos F = D = 0 donde solo queda el Modelo Estándar, con el H_u del top ligero y μ pequeño. En los seis caminados queda sin masa al menos un par d y uno de dobletes. Con el grado siguiente de W los puntos se mueven un 22 % o más y empeoran. Las fuerzas no salen. Otros cuatro caminos, desde el propio conjunto de 39 vevs, acaban peor.

El fallo que se pedía buscar (H_u del top pesado y tripletes ligeros) aparece a medias: los tripletes ligeros sí; el H_u del top es el ligero con W cortado, y deja de serlo en nueve de diez sorteos al pasar de grado 7 a 8.

## Las palabras

- **Vev:** valor de un campo en el vacío. **k:** número de vevs de un término. **W:** superpotencial, la función que da masas y Yukawas.
- **F = 0 y D = 0:** condiciones para que el vacío no rompa supersimetría a la escala de la cuerda.
- **Par extra:** partícula y pareja de carga opuesta que el Modelo Estándar no tiene. Debe pesar mucho.
- **N:** neutrino derecho. **N neto:** singletes de carga 2 menos singletes de carga 1.
- **Unidad de los vevs:** 1/√α′ = 1,22·10¹⁸ g_st GeV.

## Parte 1: el conjunto de 39 vevs

**Control.** El contenido 51 sale como estaba publicado: 284 estados sin diferencias, D = 0 exacto, rangos (2, 0, 2), sin μ hasta seis vevs.

| Punto | Resultado | Tipo |
|---|---|---|
| Espectro | 0 diferencias en 276 estados; 3 familias; k = (2, 2, 10/3); Green–Schwarz sin fallos | numérico, segundo motor |
| D = 0 | exacto en los Cartan, con el signo del U(1) anómalo; ningún par de vevs unido por una raíz oculta | exacto, fracciones |
| Grupo que queda | SU(3) × SU(2) × U(1)_Y | exacto |
| Simetría que queda | Z3 = B + L − 2Y, con W neutro | exacto, enteros |
| Masas de los pares extra | todas con k ≤ 6, con los mismos órdenes publicados | rango numérico, 2 sorteos |
| Rangos de Yukawa (up, down, leptón) | (3, 3, 3); entran a 0, 1, 3; a 0, 1, 4; y a 1, 4, 4 vevs | rango numérico |
| H_u ligero | es el del top cúbico, al 100 % | numérico |
| μ | ningún término hasta seis vevs; cinco términos a siete. Integrados los pesados, orden 8 | búsqueda completa hasta 9 |
| udd, QdL, LLe, LH, QQQL, uude, LLHH | prohibidos a todo orden, también por intercambio de tripletes | exacto, por la Z3 |

**Tripletes.** El db acopla a QQ y a u e; el d, a Q L y a u d. Una masa une cargas opuestas. El intercambio completo tiene entonces la carga de QQQL (1) o de uude (2). Ninguna es 0: la Z3 lo prohíbe también por esa vía.

**Órdenes naturales** (M ≈ U ε^k): Q 2; u 1 y 4; d 1, 2, 5, 5 y 6; dobletes 1, 1, 1, 3, 6 y 6; e 1 (siete), 2, 3, 4, 4 y 4. El par e número 13 se lo comen los bosones del SU(2) oculto roto que contiene parte de Y.

El conjunto de 30 vevs para F también se reproduce: rangos (3, 0, 1) y rango 12 en los pares e.

## Los neutrinos: por qué falla

Con la Z3 exacta un neutrino ν (carga 2) solo se casa con un singlete de carga 1. Un N (carga 2) también. Compiten por las mismas parejas:

- singletes de carga 1: 39; con los tres ν hacen el lado grande, 42 estados que solo pueden casarse con los 33 de carga 2;
- 42 − 33 = 9 fermiones neutros quedan sin masa a todo orden, y entre ellos los tres ν.

Es una cuenta de carga, no de coeficientes. Vale también para masas del potencial de Kähler o de la rotura de supersimetría, mientras la Z3 sea exacta.

**L H_u N.** Hay entradas desde cero vevs (dos cúbicas). No sirven: los 33 N reciben masa grande con sus parejas (órdenes hasta 8) y no queda ninguno ligero. Mi criterio (h) solo pedía un Yukawa pequeño. **Estaba mal planteado:** no preveía que no hubiera N ligero. Se dice aquí y no se cambia abajo.

**Todas las Z3 de este contenido.** De los 14 348 907 caracteres de orden 3 con W neutro, 15 dan B + L − 2Y y permiten masa a todos los pares. Forman 10 clases; 8 admiten D = 0. Las que dejan solo el Modelo Estándar (número de clase del fichero de datos, desde 0):

| Clase | N neto | Qué pasa |
|---|---|---|
| 1 (la de los 39 vevs) | −6 | neutrinos sin masa a todo orden |
| 2 | +12 | un par d y uno e prohibidos a todo orden (certificado entero) |
| 6 | +3 | faltan un par u, uno d y uno de dobletes hasta ocho vevs, con todos los vevs posibles; no están prohibidos más arriba |
| 7 | +21 | faltan pares Q, u, d y L hasta seis vevs |

Coincide con la cuenta de a2cubed-filters.

## Parte 2: F = D = 0 con la Z3 de los 39 vevs

**Término a término.** El conjunto de 39 vevs tiene 22 ecuaciones F con un solo término encendido hasta grado 6: no puede cumplirlas. El de 30 tiene 14.

**Todos los conjuntos a la vez.** Programa entero (HiGHS): D = 0, ninguna F con un solo término y masa para todos los pares hasta seis vevs.

| F hasta grado | Se pide | Respuesta |
|---|---|---|
| 6 | masas de todos los pares (con o sin μ permitido) | **imposible** |
| 7 | masas de todos los pares | existe |
| 7 | además rango 3 en up; o up y down con masas de Q, u, d y L; o down con Q, d, e y L | existe |
| 7 | todo a la vez, leptones incluidos | sin respuesta (límite de memoria) |
| 8 | masas | sin respuesta (límite de memoria) |

«Existe» solo quita un obstáculo. No es un vacío.

**Camino numérico.** 120 arranques dieron cero puntos con todos los pares masivos. Desde los mejores, seis caminos de 260 s. Ninguno llega. «Sin masa» es menos de 10⁻⁹ U, unos 10⁹ GeV.

| W hasta | Sorteo | Mayor vev | Pares sin masa | Peso del H_u del top en el ligero | μ / U | Yukawa del top |
|---|---|---|---|---|---|---|
| 6 | 1 | 0,56 | 1 d, 1 doblete | 0,999 | 4·10⁻⁷ | 0,4 |
| 6 | 2 | 0,50 | 1 d, 1 doblete | 0,98 | 6·10⁻⁷ | 0,4 |
| 6 | 3 | 0,55 | 1 d, 2 e, 1 doblete | 0,99 | 1·10⁻⁶ | 0,4 |
| 7 | 1 | 0,91 | 1 Q, 1 d, 1 doblete | 0,71 | 1·10⁻⁵ | 1,0 |
| 7 | 2 | 0,25 | 1 d, 2 e, 2 dobletes | 1,00 | 6·10⁻⁷ | 0,2 |
| 7 | 3 | 0,60 | 1 d, 1 doblete | 0,998 | 1·10⁻⁵ | 0,3 |

- μ de 4·10⁻⁷ U son unos 5·10¹¹ g_st GeV, por debajo de mi tope de 10¹² GeV. Con otros coeficientes de las masas sube hasta 8·10⁻⁶ U y lo pasa.
- En el primer punto los Yukawas son (0,4; 10⁻⁴; 2·10⁻⁶) en up, (0,3; 8·10⁻⁵; 4·10⁻⁵) en down y (0,07; 9·10⁻⁴; 7·10⁻⁵) en leptones: rango 3.
- El par d sin masa sale en 10⁻¹⁶ a 10⁻²⁸ U: es un cero numérico. Varios vevs se van a cero para cumplir F, y sus masas con ellos.

**Desde el propio conjunto de 39 vevs** (añadido después, a petición del coordinador). Los seis caminos de arriba salían de arranques al azar y de los conjuntos del programa entero, no de ese punto. Aquí se parte de sus |v|² exactos, con 13 sorteos de fases, y W a grado 6 y 7 con dos sorteos de coeficientes cada uno.

- El punto de partida cumple D = 0 (10⁻¹⁶) pero no F (hasta 0,1).
- Con solo esos campos: F = 0 apaga 13 o 14 de los 39 vevs. Quedan sin masa 2 pares d, 4 e y 3 de dobletes, y el H_u del top pesa. Igual en los 13 sorteos.
- Con todos los campos libres: siguen encendidos 23 o 24 de los 39 y los módulos se mueven un 61 % o más. Quedan sin masa 1 par d, 1 o 2 de dobletes y hasta 4 e.
- Cuatro caminos de unos 100 s desde ahí: en los cuatro quedan sin masa 1 par d, 2 e y 1 de dobletes; H_u del top ligero (peso 0,92 o más). Es peor que los seis de arriba.

O sea, el conjunto de 39 vevs no tiene un vacío F = 0 cerca. Encaja con sus 22 ecuaciones F de un solo término.

**Frente a a2cubed-filters** (R7098 a R7107). Allí se minimizó V hasta grado 6 en la clase de N neto +3: 16, 13 y 2 pares sin masa en tres sorteos, con el H_u del top pesado. Aquí la Z3 es otra (N neto −6), así que no es una repetición. El choque es el mismo: F = 0 contra masas de los pares extra. La diferencia es que en estos caminos el H_u del top sí queda ligero.

**Grado siguiente de W.** El punto se vuelve a corregir, pero lejos de donde estaba:

| De → a | Sorteo de W | Sorteos nuevos | Movimiento de los vevs | Qué pasa |
|---|---|---|---|---|
| 6 → 7 | 1 | 6 | 26 % | se pierden además 2 pares e y 1 de dobletes |
| 6 → 7 | 2 | 6 | 32 % | lo mismo; peso del H_u del top 0,48 |
| 7 → 8 | 1 | 5 | 23 a 46 % | 2 o 3 pares e menos; H_u del top pesado en 4 de 5 |
| 7 → 8 | 3 | 5 | 22 a 28 % | faltan más pares en los 5; en los 5 el H_u ligero no es el del top |

El criterio pedía menos de un 10 %. **Falla en los 22 sorteos.** Los vacíos con W cortado no son de fiar.

**Fuerzas, a un lazo.** Umbrales de cuerda Δ/k = (−7,833; −7,697; −6,821) para color, débil e hipercarga, por la fórmula cerrada; su β coincide con el espectro. No se hizo la integral directa de control para este contenido.

| Masas | Cantidades elegidas | Fallo en 1/α (se pedía ≤ 0,5) |
|---|---|---|
| órdenes de los 39 vevs | solo ε | 5,0 |
| órdenes de los 39 vevs | ε y el par Q | 2,1 |
| órdenes de los 39 vevs | ε, el par Q y un par d | 0,16 |
| vacíos caminados (6 sorteo 1, 6 sorteo 2, 7 sorteo 3) | los dos pares sin masa | 8,9 a 9,1 |
| los mismos | además el par Q | 2,6 a 3,7 |

El 0,16 cumple el número del criterio con tres cantidades, pero no es una predicción. Pide el par Q a 3·10⁹ GeV y un par d a 6·10⁵ GeV cuando lo natural son órdenes 2 y 1, con m_S en 10³ GeV. Además, ese conjunto no cumple F = 0.

## Contra los criterios de la parte 2

| Criterio | ¿Pasa? |
|---|---|
| (a) solo el Modelo Estándar | sí, en los seis |
| (b) todos los pares con masa | **no, en ninguno** |
| (c) H_u del top ligero, y_t ≥ 0,3 | sí en cinco de seis (en el sorteo 2 con W a grado 7, y_t = 0,2) |
| (d) μ < 10¹² GeV | justo en tres; depende del sorteo |
| (e) rango 3 | sí en los mejores; no en todos |
| (f) aguanta el grado siguiente | **no** (mirado en cuatro) |
| (g) fuerzas | **no** (mirado en tres) |
| (h) neutrinos | **no**: sin masa a todo orden |

## Qué se supone y qué no se ha mirado

- **Coeficientes:** módulo 0,5 a 1,5 y fase libre, no calculados. Un cero especial cambiaría rangos y F.
- **Reglas de selección:** las usuales (grupo puntual, espacio, momento H, cargas, oscilador). No se calcularon funciones de correlación.
- **No cubierto:** la trialidad bariónica (Z3 que a2cubed-filters también lista para el 37), simetrías R con W cargado, cargas distintas por familia, otros órdenes de la simetría, vacíos que rompan la Z3 (perderían la protección exacta del protón).
- **Lo no hallado a grado 7 no es imposible:** son cinco caminos (diez con los de grado 6) y tres sorteos de W. El argumento de los neutrinos sí cierra la Z3 de los 39 vevs, haya o no vacío.
- **Memoria:** el programa entero llegó a 145 MB en algún intento, por encima de 120. Se le puso después un corte en 120.

## IDs propuestos

| ID | Título propuesto | Estado propuesto |
|---|---|---|
| R7190 | Content 37: the published 39-vev set is reproduced by a second engine and independent selection rules | `numerical` |
| R7191 | Content 37: the 39-vev set leaves exactly B + L − 2Y mod 3, which forbids QQQL and uude at every order, triplet exchange included | `symbolic` |
| R7192 | Content 37: net N = −6 leaves the three neutrinos massless at every order while that Z3 is exact | `symbolic` |
| R7193 | Content 37: all order-3 characters with W neutral; the only class with net N = +3 leaves a u, a d and a doublet pair massless up to eight vevs | `numerical` |
| R7194 | Content 37: F = 0 to degree 6 and masses for all pairs within six vevs exclude each other in every vev set | `numerical` (floating-point solver) |
| R7195 | Content 37: six walked F = D = 0 points keep a massless d pair and doublet pair and do not survive the next degree of W | `numerical` |
| R7196 | Content 37: one-loop gauge couplings need three chosen quantities with the 39-vev orders | `numerical` |

R7197 a R7199, sin usar.

## Siguiente paso exacto

No seguir con vacíos de la Z3 de los 39 vevs. En cualquier contenido con B + L − 2Y, **contar primero el N neto**: si no es +3, no buscar vacío. En el 37 solo queda la clase 6: ver con `a2cubed_37_terms.py` a qué orden (nueve o más) aparecen los pares u, d y de dobletes que faltan. Con vevs de 0,3 serían masas de unos 10¹³ GeV o menos, así que hay que mirar las fuerzas antes que F = 0.

## Cómo repetirlo

Código: `scripts/a2cubed_37_model.py` (campos y reglas), `_check.py` (parte 1), `_classes.py`, `_neutral.py` y `_cone.py` (simetrías y neutrinos), `_terms.py`, `_program.py`, `_walk.py`, `_from39.py` y `_next.py` (parte 2). Cada uno dice arriba cómo se llama.
Hacen falta `lr_check_engine.py` @ 546701dc y `b8_thresholds.py` de sus ramas en el PYTHONPATH.
Datos: `data/a2cubed_37_sets.json`, `data/a2cubed_37_classes.json` y `data/a2cubed_37_vacua.json` (los seis puntos con todas sus cifras, los sorteos del grado siguiente, el programa entero y los umbrales).

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Conjuntos del contenido 37 en `wide_proton_sets.json` @ c8b07746 (semilla −2: 39 vevs; el de F: 30 vevs). De esa rama se toman solo las cargas de los vevs y los |v|². Las definiciones del modelo, de `a2cubed_definitions.json`.
Palabras: «vev» es el valor de un campo en el vacío; k, el número de vevs de un término; m_S, la masa de las supercompañeras; M_s ε^k, tamaño natural con vevs de tamaño ε.

**Código.** Espectro con `lr_check_engine.py` @ 546701dc (segundo motor: no lo usan a2cubed-check, wide-proton ni a2cubed-filters). Reglas, órdenes, rangos y vacíos: código nuevo, sin importar `wide_proton_*`.
La única pieza ajena es la lectura de los índices [multiplete, componente] del fichero, que necesita `a2cubed_rank_fields.py`; lo leído se comprueba contra mi espectro.

**Control.** Contenido 51, visto ya por dos códigos (a2cubed-proton y a2cubed-51-check): su conjunto de 39 vevs debe dar todos los pares extra con masa hasta seis vevs, rangos (2, 0, 2), sin μ hasta seis vevs, Z3 exacta y D = 0. Si no sale, no se sigue.

## Parte 1

1. **Espectro.** Cero diferencias, estado a estado, con la lista publicada (`a2cubed_37_fields.json`, otro motor); tres familias, k = (2, 2, 10/3), cargas enteras, Green–Schwarz exacto.
2. **Simetría.** Grupo que dejan los 39 vevs en el retículo completo de etiquetas (cargas, sectores, momento H, momento derecho), en enteros. *Pasa* si, quitada la hipercarga y los centros de color y débil, es Z3 = B + L − 2Y en Q, u, d, L, e y W es neutro.
3. **D = 0.** Suma exacta en fracciones contra −Tr q (signo del U(1) anómalo de RULES), en todos los Cartan. En las raíces ocultas: ningún par de vevs unido por una raíz dentro de un multiplete. Queda exactamente SU(3) × SU(2) × U(1)_Y.
4. **Masas y Yukawas**, coeficientes genéricos, términos con todas las reglas. *Pasa* si todos los pares extra tienen masa con k ≤ 6, el H_u sin masa a ese orden es el del top cúbico y las tres matrices tienen rango 3 con k ≤ 6, sin afinar.
   Si los órdenes difieren de los publicados pero lo anterior se cumple: «se sostiene con corrección».
5. **μ.** Orden más bajo de H_u L_j con las reglas completas; se busca hasta k = 8 (más si cabe en memoria). Se da también si sube el rango (μ de verdad) y no solo si hay un término.
6. **Protón.** udd, QQQL y uude prohibidos a todo orden por la simetría exacta de 2, directos y por intercambio de tripletes; aparte, tabla de qué tripletes acoplan a qué.

*La parte 1 se sostiene* si pasan 1, 2, 3, 4 y 6. El punto 5 es una medida, no un requisito.

## Parte 2 (solo si la 1 se sostiene y SWARM.md la deja aquí)

1. **Término a término**, W hasta grado 6: cuántas F_X tienen exactamente un término encendido, en los conjuntos de 39 y de 30 vevs. Cero es necesario, no suficiente.
2. **Vacío.** Punto con F_X = 0 para TODAS las componentes neutras bajo el Modelo Estándar invariantes bajo la Z3 (las demás F se anulan por simetría), D = 0 (Cartan y raíces ocultas, término de Fayet–Iliopoulos con signo) y residuo < 10⁻¹⁰, |v| ≤ 0,7 en 1/√α′. W: todos los términos permitidos hasta grado 6, coeficientes al azar de módulo 0,5 a 1,5 y fase libre.
   Antes de caminar compruebo que la lista tiene los ocho estados del octeto si lo hay, y Tr q con todos.
3. **Un vacío es bueno** si en ese mismo punto:
   - (a) solo queda el Modelo Estándar;
   - (b) todos los pares extra tienen masa;
   - (c) el H_u ligero tiene solape ≥ 0,1 con el del top cúbico y y_t(M_s) ≥ 0,3;
   - (d) μ < 10¹² GeV (el mayor m_S que se considera); si no, el par de Higgs no es ligero y cuenta como cantidad afinada;
   - (e) las tres matrices de Yukawa tienen rango 3;
   - (f) con el grado siguiente de W y al menos cinco sorteos, el punto se corrige moviendo los vevs menos de un 10 % y (b), (c) y (e) siguen valiendo en la mayoría;
   - (g) fuerzas a dos lazos o a uno (se dirá): fallo ≤ 0,5 en 1/α para algún m_S entre 10³ y 10¹² GeV con tres cantidades elegidas o menos, contando ε, con las unidades de units-rerun (1,22·10¹⁸ g_st GeV);
   - (h) Yukawa de neutrinos L H_u N ≤ 3·10⁻¹² (masa 0,05 eV, Dirac): la simetría prohíbe Majorana.
4. **Fallo que hay que buscar expresamente** (pasó en 551D40AD725A): H_u del top pesado y tripletes ligeros. Se dará el peso del H_u cúbico en el ligero, μ y la masa del triplete más ligero en cada vacío.
5. **Alcance de un «no».** Se dirá cuántos arranques, sorteos y grados se miraron. Solo es «imposible» lo que tenga argumento o programa entero.
