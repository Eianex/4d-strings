# El signo de dos dobletes débiles en un mismo multiplete, y el vacío de M12

Tarea `sign-fix`, `opus-5.5-high` (Opus 5.6), 26 y 27 de diciembre de 2026. IDs propuestos R8100 a R8109 (solo propuestas). Sin PR.
Un autor. Datos: `data/sign_fix.json.gz`. Nombres: M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M4 = C14C91A0588D, M5 = E62FC0CF2572, M7 = 0EF54B38C4FD, M11 = 5FFD60EB0115, M12 = 681DC3917E31.

## Resultado

**1. El signo está corregido en su origen**, en dos programas de los que cuelgan casi todos los demás. El comportamiento viejo se recupera con `SM_EXCHANGE=old`. Los programas viejos fallaban en los dos sentidos: quitaban términos permitidos y **también admitían términos prohibidos** (por ejemplo L L e con dos veces la misma componente de L). Así que las afirmaciones de «permitido» tampoco estaban del todo a salvo.

**2. Casi nada cambia.** De las 383 clases de paridad comparadas cambia una. Ningún título del registro repetido cambia de sentido. Quedan **13 entradas en riesgo sin repetir** (sección 2).

**3. M12 sigue pasando, y ahora hay ceros certificados, no solo existencia.** Con las cúbicas y cuárticas exactas, los ceros exactos conocidos y W cortado a grado 8, F = D = 0 tiene solución con los 73 campos pares encendidos. Ocho arranques, dos sorteos: **ocho ceros con V < 10⁻¹²⁰, todos aislados** (ninguna dirección plana que no sea gauge) y con el grupo oculto roto del todo.

**4. En esos ceros la materia sale completa.** Todos los pares extra tienen masa con cinco vevs o menos. Queda ligera exactamente la materia del Modelo Estándar más un par de Higgs, con matrices de Yukawa de rango 3, 3 y 3. μ es cero hasta seis vevs, para cualquier coeficiente, y aparece a siete.

**5. Lo que esto no es.** Los coeficientes de grado 5 a 8 (228 números) no se conocen: están sorteados. Y el cero necesita los términos de grado 8 para compensar a los de grado 3: la serie en vevs no está bajo control. Es un vacío certificado **de una W cortada y con coeficientes sorteados**, no del modelo.

## 1. El defecto y el arreglo

W es un polinomio de supercampos que conmutan. Si dos dobletes débiles son componentes de un mismo multiplete gauge, intercambiarlos mueve a la vez el índice oculto y el débil. La contracción débil ε_ab es impar, luego la parte oculta también tiene que ser impar. Los programas sumaban solo la parte oculta, como si los campos fueran neutros. Pasa lo mismo en u d d (ε del color) y en Q Q Q L, donde en vez de un signo hay una matriz 2 × 2.

| fichero | qué hace ahora |
|---|---|
| `scripts/sm_exchange.py` (nuevo) | Qué hace el intercambio en la parte de color y débil, para cualquier término |
| `scripts/e62f_set_rules.py` (`Content.vector`, `exists`) | La usa: primera fuente |
| `scripts/a2cubed_rank_tests.py` (`Tensors`) | La usa: segunda fuente |
| `scripts/sm_exchange_test.py` (nuevo) | Prueba dirigida |

Prueba dirigida (PASA). X es un doblete oculto que lleva un doblete débil; A y B, dobletes ocultos neutros.

| término | cuenta a mano | ahora | antes |
|---|---|---|---|
| X X | 1 | 1 | 0 |
| X X A A | 0 | 0 | 1 |
| u d d, con d d en un doblete oculto | 1 | 1 | 0 |
| X X A B | 1 | 1 | otro invariante |

Otros 17 términos coinciden con un recuento independiente por caracteres, y las dos fuentes corregidas coinciden entre sí. *Comprobado por código; la cuenta a mano es exacta.*

No están afectados: las masas de pares con color y de pares e, las Yukawas up y down, F y D de los campos neutros, y las prohibiciones por cargas. Sí pueden estarlo: H L (μ y pares L), L L e, L H N, u d d, Q Q Q L y u u d e.

## 2. Quién lo usaba

Importan una de las dos fuentes, directa o indirectamente, 51 programas (`Content`) y 261 (`a2cubed_rank_tests`), y 463 entradas del registro los citan. La lista completa, programa a programa y entrada a entrada, está en los datos. *La clasificación de lo no repetido es por título, por programas y por contenido; no es una repetición.*

| clase | entradas |
|---|---|
| Sus programas no llaman a los tensores ocultos | 248 |
| Los llaman, pero la afirmación no puede cambiar (campos neutros, cargas, fuerzas, pares con color, o modelos sin multipletes así) | 185 |
| Repetidas o comprobadas aquí: siguen | 17 |
| **En riesgo, sin repetir** | **13** |

En riesgo:

| entradas | por qué |
|---|---|
| R6973, R6975, R6977, R6979 | «Un par sin masa» o «sin μ» en 68A6F7787814, 7F5B675CA9CA y 2AD64AE1B09D, que tienen H y L en un mismo multiplete |
| R6978, R7313 | Cuentan contenidos que fallan; alguno podría pasar |
| R6903, R6904, R6906 | Leptones en 0:2:1 y 847A0ABC2637 |
| R6994, R6995 | Rango de leptones en B8CDD4279DA2 |
| R7260 | Órdenes mínimos de los pares L en 104 contenidos |
| R7486 | «Sin L L e cúbico» en E7640B694C90 |

## 3. Antes y después

| qué | antes | ahora |
|---|---|---|
| **R7870**, M12: prueba de rango | pasa a grado 8, 0 planas | igual; falla a 7 por una ecuación |
| R7870: órdenes de masas, rangos y μ | μ desde 7 vevs | igual, también con el H_u 65.1 mezclado |
| **R7871**: contenido 66 y M2 | pasan a grado 6 y a 9 | igual |
| **R7868**: 112 de 115 contenidos | 112 | **112** |
| R7868, clase a clase | — | cambia 1 de 383: en 2AD64AE1B09D (clase 18) μ aparece a 5 vevs; antes, a ninguno hasta 8 |
| R7869, M2 | — | sin términos afectados en sus dos clases |
| **M7**, ceros guardados y certificados | 56 | en 2 (caracteres 3 y 36) el par H-L ligero gana masa; los mejores puntos (carácter 16) no cambian; los leptones tampoco |
| F73D172E8E3C, ceros certificados | 20 | en 3 (caracteres 33, 45 y 57) el par H-L gana masa; el mejor punto (carácter 76) no |
| M5, ceros guardados | 9 | sin cambios |
| M4, trialidad (R7162, R7300) | falta un par L | igual; las cargas prohíben la pareja afectada |
| M4, B + L − 2Y con 48 campos | falta un par L | **deja de faltar: tiene masa a seis vevs** |

La última línea aclara una diferencia que `local-alist-hidden.md` dejó abierta con otro programa: era este signo.

La tabla se repitió en los 76 contenidos con multipletes afectados. En cinco (24, 36, 39, 40 y M1) solo comparo 8 clases de cada uno, con los dos signos y los mismos ajustes. *Numérico.*

## 4. M12: los ceros

**Qué hay en W.** 2368 monomios hasta grado 8.

| grado | de dónde salen los coeficientes |
|---|---|
| 3 y 4 | exactos: 64 monomios no nulos |
| 5 a 8 | 256 monomios son cero exacto; el resto, 228 invariantes ocultos con un número cada uno (6, 21, 44 y 157 por grado) |

Los ceros exactos no matan ningún coeficiente conocido: 337 de 337 valores no nulos sobreviven.

**Prueba de rango con todo eso puesto.** A grado 8, rango 53 de 53. A grado 7 no hay solución. *Existencia para coeficientes genéricos; numérico.*

La ley del sorteo: módulo entre 1/8 y 1 por 2,50 elevado al grado menos 3, signo al azar.

**Los ceros.** Para no caer en ceros con campos apagados, parto de un punto con todo encendido, que resuelve F = 0 para otros coeficientes, y sigo la solución hasta los sorteados. Después, Newton con 90 cifras sobre invariantes exactos.

| coeficientes | cero | V | vev mediano; mayor (unidades de cuerda) |
|---|---|---|---|
| sorteados, sorteo 0 | 5 de 5 arranques | 10⁻¹²¹ a 10⁻¹²⁴ | 0,48 a 3,3; 1,4 a 35 |
| sorteados, sorteo 1 | 3 de 3 | 10⁻¹²¹ a 10⁻¹²⁸ | 0,42 a 3,5; 1,5 a 17 |
| **elegidos**, por debajo del máximo de la ley | 2 certificados | 10⁻¹²⁹ y 10⁻¹²¹ | 0,11 y 0,13; 0,45 y 0,58 |

En los diez: 73 de 73 campos encendidos, rango de W'' 53, órbita gauge 20, los 30 generadores ocultos rotos.

**Hasta dónde fiarse.** En los ceros sorteados los términos de grado 8 dominan F (entre 76 y 2·10⁷ veces los de grado 3). En los elegidos el reparto es comparable: 1,4 de grado 3 contra 2,3 de grado 8. No puede ser mucho mejor, porque a grado 7 no hay solución. Al estar aislados, términos nuevos **pequeños** los mueven sin borrarlos; no he comprobado que los de grado 9 lo sean.

## 5. M12: la materia en esos ceros

Un número por invariante, direcciones comidas T v sin conjugar. «Girar los vevs ocultos» se comprueba así: aplico una rotación oculta al azar y todas las masas salen iguales (cambio 4·10⁻¹⁵ o menos). No queda ningún subgrupo oculto que pueda anular una masa, que fue el problema de M3.

| bloque | pares | con masa desde |
|---|---|---|
| d (dos paridades) | 3 y 1 | 5 y 3 vevs |
| e | 2 y 3, tras quitar el que se come un vector | 4 y 2 |
| Q | 1 | 5 |
| triplete débil | 1 | 5 |
| leptón-H | 4 | 4 |
| Higgs | 3 | dos a 4 vevs; **el tercero a 7** |

| matriz con el Higgs ligero | rango 3 desde |
|---|---|
| up | 4 vevs |
| down | 6 vevs |
| leptones | 4 vevs |

Los rangos salen iguales en cuatro ceros (dos sorteados, dos elegidos). Los 63 singletes impares que quedan tienen masa de Majorana desde tres vevs.

**μ.** Dentro del corte vale lo que un término de siete vevs: en los ceros elegidos, 6·10⁻⁴ y 2·10⁻³ en unidades de cuerda. Es enorme frente a la escala débil. Un Higgs ligero pediría **ajustar un número**.

**Vale para cualquier coeficiente superior:** la paridad de materia exacta; μ = 0 hasta seis vevs; ningún par Q, triplete débil ni tercera d por debajo de cinco; que tres familias quirales queden ligeras.
**Vale para coeficientes genéricos:** los rangos.
**Depende del sorteo:** todos los valores de masas y Yukawas, y qué cero se alcanza.

**Elegidos contra reproducidos.** Reproducido sin elegir nada: contenido de tres familias con todos los extra pesados y rangos 3, 3, 3. En los ceros sorteados, los 228 números son desconocidos, no ajustados a datos. En los dos elegidos, los 228 están elegidos para tener vevs pequeños; la mayoría (197 en uno de ellos) queda por debajo del mínimo de la ley, 1/8. No he comparado masas ni fuerzas con el experimento: con esta W no significaría nada.

## 6. Límites

* Un autor y un código. El signo tiene prueba independiente; los ceros de M12, no.
* Los ceros exactos por encima de grado 4 se aplican a W, no a las matrices de materia. Alguna entrada que cuento puede ser cero.
* Un vector con carga eléctrica también se rompe (se come un par e). Su simetría relaciona coeficientes neutros con otros cargados, y no la he impuesto. En ese bloque quito la dirección comida a mano.
* No he buscado ceros con campos apagados ni he seguido ninguno a grado 9.
* El estudio de ceros guardados de 34D17760649D no se hizo: sus etiquetas no se generan con el programa de aquí.

## 7. Títulos propuestos para el registro

* **R8100** (symbolic): When charged fields of one gauge multiplet are exchanged, the colour and weak part of the term moves too; for two weak doublets the hidden part must be odd. sm_exchange.py gives the sign or matrix for any term and agrees with hand counts
* **R8101** (numerical): The two sources of the wide-search programs now use it; the old rule both dropped allowed terms and admitted forbidden ones, and is kept as SM_EXCHANGE=old
* **R8102** (numerical): Of 463 registry entries that cite programs built on them, 17 were repeated or checked and keep their statement; 13 are at risk and not repeated (R6903, R6904, R6906, R6973, R6975, R6977, R6978, R6979, R6994, R6995, R7260, R7313, R7486)
* **R8103** (numerical): With the right sign 112 of the 115 contents of R7868 still allow all masses and ranks 3, 3, 3; one of 383 classes compared changes, 2AD64AE1B09D class 18, where mu starts at five vevs
* **R8104** (numerical): Of the stored certified zeros, 2 of 56 of 0EF54B38C4FD and 3 of 20 of F73D172E8E3C had an H L pair without mass only by the wrong sign; the best points do not change
* **R8105** (numerical): C14C91A0588D with B + L - 2Y and 48 fields allows every L pair a mass from six vevs on; the missing pair of the older program was the wrong sign
* **R8106** (numerical): 681DC3917E31 (M12), character 3: with exact cubic and quartic coefficients and 256 exact zeros of degree 5 to 8, F = D = 0 with all 73 even fields on passes the rank test at degree 8 with no flat direction and fails at degree 7
* **R8107** (numerical): For W of M12 cut at degree 8 and two draws of the 228 unknown coefficients, eight of eight starts reach isolated zeros with all 73 fields on and V below 1e-120; the terms of degree 8 dominate there
* **R8108** (numerical): With the 228 coefficients chosen below the largest size of the assumed law (most below its smallest), M12 has certified zeros with largest vev 0.45 and 0.58; terms of degree 8 still balance those of degree 3
* **R8109** (numerical): At those zeros of M12 every extra pair is massive within five vevs, one Higgs pair is massless to six vevs and gets mu at seven, and the up, down and lepton matrices have rank 3; a random hidden rotation changes nothing

Las entradas R7868, R7869, R7870 y R7871 pueden llevar la nota «repetida con el signo correcto, igual».

## 8. Paso siguiente

1. **M12:** calcular los coeficientes que faltan de grado 5 y 6 (27 invariantes) con los métodos usados en M2, y repetir `m12_vacuum.py track` con ellos fijos. Después, llevar un cero elegido a grado 9: decide si la serie aguanta.
2. Repetir las 13 entradas en riesgo; las más baratas son R6975 y R6977.

Órdenes: `python scripts/m12_vacuum.py zeros|rank|track|near ...` y `python scripts/m12_matter.py certify|matter ...`; los argumentos están en la cabecera de cada fichero.
