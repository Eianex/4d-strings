# Sin supersimetría cabe el Modelo Estándar en el propio punto, pero ninguna cuerda de la lista da a la vez masas y fuerzas

> **Nota (integración 43, 28 de diciembre de 2026).** R9212, que era una estimación, queda sustituido por R9490: las 211 cuerdas caen, calculado ([nosusy-htypes.md](nosusy-htypes.md)).

> **Nota (integración 42, 28 de diciembre de 2026).** El cero de R9209 depende de pedir carga entera a cada estado sin masa. Con cargas fraccionarias confinadas pasan siete cuerdas ([nosusy-confine.md](nosusy-confine.md)), y ninguna es un vacío ([nosusy-fall.md](nosusy-fall.md)).

> **Nota (integración 40, 28 de diciembre de 2026).** Registrado como R9200 a R9213. Repetidas las 7 pruebas dirigidas: pasan. **Cuánto cubre la demostración de «k_Y nunca es 5/3»:** los porcentajes de la sección 1 (94 % y 97 %) son de las listas completas. Entre las cuerdas con SU(3) × SU(2) × U(1), que son las que importan, cubre 846 de 873 (96,9 %) en E₈ × E₈ × E₆ y 15 426 de 15 906 (97,0 %) en E₆⁴. En el resto lo dice solo la enumeración, que es completa en estos dos retículos. R9203 entra como *numerical*: la implicación es algebraica, el recuento no. La tabla de parejas Q va en pasos de un cuarto; a mano salen 1,45, 1,8, 2,1 y 2,7.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9200 a R9213, solo propuestas. Continúa [nosusy-z3.md](nosusy-z3.md). Un autor, un código, sin revisar.

**Palabras.** Todas las cuerdas de aquí tienen D = 4, un giro de orden 3 solo en el lado derecho y ninguna supersimetría. L es el retículo izquierdo, de rango 22. V es el vector que define la cuerda: 4V acompaña al giro y 3V a h, el elemento que rompe la supersimetría. La *mitad* 0 son los estados sin girar por h; la *mitad* 1, los girados por h. Una *pareja extra* es un fermión de más con su compañero de carga opuesta. k_Y es la normalización de la hipercarga: 5/3 es la de SU(5), y a la escala de cuerda sen²θ = 1/(1 + k_Y). *Cargas enteras* quiere decir que cada partícula **sin masa** tiene la carga eléctrica que toca a su color. M_s es la escala de cuerda.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| D = 4, giro derecho de orden 3, h de orden 2 con solo cargas, punto E₆ del toro | todo el grupo de gauge está en L y a nivel 1; todas las raíces de L dan partículas sin masa | un bosón de gauge en un sector girado | Es demostración |
| Lo mismo, cargas enteras, Y dentro de los U(1), k_Y ≤ 17/3 | **k_Y = 5/3 no sale nunca**; salen 17/3, 3 y 13/3 | una cuerda con 5/3 | Sí: 16 779 cuerdas en dos retículos, ninguna. No hay demostración completa |
| Nivel 1 y solo las cinco clases de fermiones del Modelo Estándar, con k_Y ≠ 17/3 | la materia quiral son **familias completas** | un contenido distinto sin anomalías | Es álgebra; y 1021 de 1021 casos con k_Y = 3 |
| L = N(E₆⁴) menos un A₂, cargas enteras | **el Modelo Estándar con tres familias exactas sí existe en el punto**: 3343 cuerdas | – | Es una construcción |
| h y un vacío hecho con escalares sin masa | un fermión de cada mitad **nunca** forman una masa | un escalar sin masa impar | Es demostración |
| Todo lo anterior, masas permitidas para las tres familias y las tres fuerzas | **no queda ninguna cuerda** | una que quede | Sí en la lista entera. No en otros retículos |

**D = 4, el orden 3 y las tres familias están impuestos.** Nada de aquí los selecciona.

## Resultado

1. **E₆⁴ sí da lo que E₈ × E₈ × E₆ negaba.** Hay 3343 cuerdas sin supersimetría ni taquiones a nivel árbol con SU(3) × SU(2) × U(1) ya en el punto, tres familias netas exactas y cargas enteras.
2. **Ninguna sirve.** Al pedir que quarks y leptones puedan tener masa quedan 211. Al pedir que las fuerzas se junten quedan **cero**, y no por poco: la mejor falla por 4,35 en 1/α.
3. **La obstrucción tiene dos piezas que no dependen de la lista.** Una es la hipercarga: con cargas enteras, k_Y sale 3 o más. La otra es una paridad exacta que parte los fermiones en dos mitades.
4. **La idea «si todo escalar tiene masa positiva, el punto ya es el vacío» tampoco vale.** En ese punto quedan al menos 102 multipletes extra sin masa, protegidos por sus cargas.

| filtro | cuerdas |
|---|---:|
| lista completa, salvo simetría | 29 130 |
| con SU(3) × SU(2) × U(1) | 15 906 |
| con índice 3 en los quarks (3,2) | 11 137 |
| tres familias exactas y cargas enteras (k_Y ≤ 17/3) | 3343, todas sin taquiones |
| sin multipletes extra protegidos por las mitades | 339 |
| y con masas permitidas para quarks y leptones | 211 |
| y con las tres fuerzas | **0** |

Aparte, 74 de las 3343 pueden juntar las fuerzas. Las dos condiciones se excluyen.

## 1. Sobre papel

**El grupo.** En los sectores girados el lado derecho ya gasta la energía que necesita un bosón de gauge. En el sector de h pasa lo mismo. Así que el grupo son las raíces de L que cumplen r·V entero. Todo a nivel 1: no hay adjuntos que rompan SU(5). *Symbolic.*

**La materia, en dos mitades.** El contenido quiral es el de una cuerda supersimétrica menos el de otra: la de L y la de su vecino L′ por 3V. La primera da la mitad 0 y la segunda la mitad 1, con la mano cambiada. *Symbolic.*

**La hipercarga.** Llamo w al vector que mide «carga eléctrica compatible con el color»: w·p debe ser entero para cada p sin masa. Su norma es w² = 7/6 + k_Y/2.

* Toda raíz de L aparece sin masa: como bosón de gauge, escalar o fermión. Luego w está en el dual del retículo de raíces de L. Es una lista finita.
* En E₈ × E₈ × E₆ las normas permitidas dan k_Y = 5/3, 13/3, 17/3… En E₆⁴ se añade k_Y = 3.
* En casi todas las cuerdas los demás estados sin masa obligan a más: w tiene que estar en la parte de L que V respeta. Ocurre en 2940 de 3117 (E₈ × E₈ × E₆) y en 28 229 de 29 130 (E₆⁴). Entonces w² es par y k_Y vale 5/3, 17/3, 29/3… Pero con 5/3, w es una raíz del grupo: **es un bosón de gauge y el grupo es SU(5), no el Modelo Estándar.**
* En los casos restantes el argumento deja un hueco para 5/3. La búsqueda exacta no encuentra ninguno.

Es la versión, solo con estados sin masa, de un hecho conocido para el espectro entero: a nivel 1, k_Y = 5/3 y todas las cargas enteras obligan a SU(5). Lo cito de memoria, de Schellekens (1990); no he abierto esa referencia.

**Familias completas.** Tomo solo Q, u, d, L y e, con números netos cualesquiera, y la relación de anomalías de Green y Schwarz a nivel 1. El determinante del sistema es (3k_Y − 17)/4. Si k_Y ≠ 17/3, la única solución es n familias completas, sin U(1) anómalo en Y. En k_Y = 17/3 se abre otra: d + T, u − T, L − 2T, e + 7T. *Symbolic.* Encaja con la lista: con k_Y = 3 solo aparecen las cinco clases y son familias completas en 1021 de 1021 casos (0, 3, 6, 9, 12, 15 o 18 familias). Con 17/3, pedir índice 3 da tres familias exactas en 9894 de 78 644. **El número tres no sale de aquí.**

**¿Por qué falla E₈ × E₈ × E₆?** No tengo un teorema. Repetí la búsqueda con otro programa, sin pedir cargas enteras ni acotar k_Y: 0 soluciones en las 510 elecciones de color y fuerza débil con índice 3. **R9088 se confirma.** En 435 de las 510 ya fallan los antitripletes de color: no hay forma de emparejar los que sobran.

## 2. La paridad de las mitades

Dividir por h deja una simetría Z₂ exacta: cuenta si un estado está girado por h. Todos los escalares sin masa son pares. Los girados por h y θ a la vez tienen energía derecha 1/6, luego pesan; los girados solo por h son taquiones o pesan. Por eso:

* **Un fermión de la mitad 0 y otro de la mitad 1 no forman una masa**, a ningún orden de perturbación, encendiendo los escalares sin masa que se quiera.
* Lo que cuenta no es el exceso total, sino el de cada mitad. Una cuerda con 6 Q en una mitad y 3 Q̄ en la otra tiene nueve multipletes sin masa, no tres.
* Si Q está en una mitad y u, d en la otra, los quarks no tienen masa.

De las 10 105 soluciones exactas (cuerda, factores e hipercarga), 842 no dejan nada de más:

| reparto de las tres familias | soluciones |
|---|---:|
| todas en la misma mitad | 603 |
| Q, L en una y u, d, e en la otra | 168 |
| Q, u, e en una y d, L en la otra | 71 |

Solo la primera fila permite todas las masas. *Numerical el recuento; symbolic la regla.*

## 3. Las fuerzas

A un lazo, sin supercompañeras, con M_s = 5,27·10¹⁷ g GeV y cada pareja extra libre entre 1 TeV y M_s. Aquí no hay volumen que ajustar: este giro no deja módulos del toro.

Con k_Y ≥ 3 la fuerza de la hipercarga queda muy débil frente a las otras. Hay que reforzar color y fuerza débil **sin** cargar hipercarga, y eso solo lo hacen bien las parejas Q. Aun con todas las parejas u, d, L y e que se quieran:

| k_Y | parejas Q extra necesarias |
|---|---:|
| 5/3 | 1,5 |
| 3 | 2,0 |
| 17/3 | 2,25 |
| 29/3 | 2,75 |

Las copias vienen de tres en tres, salvo una pareja suelta posible. En la lista hay 0, 1, 3 o 4 parejas Q, nunca 2. **Hacen falta 3 o más.** Y las cuerdas con 3 o 4 tienen siempre algo prohibido por las mitades: o dejan al menos 12 multipletes extra sin masa, o separan Q de u y d. Las 603 soluciones buenas tienen 0 o 1. La mejor falla por 4,35 en 1/α con k_Y = 3 y por 6,35 con 17/3, y eso ya con acoplo fuerte, 1/α = 2.

*Numerical, un lazo.* Las correcciones de cuerda en M_s no están calculadas; para salvarlo tendrían que valer más de 4 unidades. No sé explicar por qué 3 parejas Q y mitades limpias se excluyen: es un hecho de la lista.

## 4. El vacío

**En el origen.** En las 5369 elecciones con familias exactas, los multipletes extra que las cargas U(1) y el grupo oculto dejan sin pareja son entre 102 y 570. Un vacío sin ningún escalar encendido queda excluido por los datos, salvo que una fuerza oculta los confine. No lo exploré.

**Encendiendo escalares.** De las 603 soluciones, en 426 los escalares neutros bastan, por cargas, para dar masa a todo lo extra. Pero en las 211 cuerdas la pendiente a un lazo en alguna dirección con D = 0 sale negativa: entre −98 y −0,1, mediana −33, en unidades de g²M_s²/(96π²). *Heuristic:* es la estimación con estados sin masa, ajustada a 89 masas exactas, con error típico 23; 54 cuerdas caen dentro del error. Tampoco miré ahí los términos de F.

**Una cuerda, con las masas integradas.** Es la que menos falla en las fuerzas: k_Y = 3, grupo SU(2)² × SU(3) × SU(4) × E₆ × U(1)⁹, V = (0, 17, 47, 9, 20). **Los 35 tipos de escalar salen negativos**, de −176,7 ± 6,9 a −5,2 ± 2,7; aquí no hay parte de U(1) anómalo.

* Son negativos los cinco tipos de doblete de Higgs (de −59,0 a −29,4) y los ocho con color (de −64,7 a −5,2).
* Hay una dirección plana con pendiente **−55,2** (−52,3 subiendo todas las masas un error). La forman tres campos sin girar con números de Q, d y un doblete de Higgs. Si los tres se toman en el mismo plano, el potencial de árbol es cero por la regla de los tres planos.
* La energía baja sin límite a este orden, y rompe el color. **El punto no es un vacío.** *Numerical las masas y la pendiente; symbolic la dirección plana a nivel árbol.*
* Con campos neutros solos no hay ninguna dirección con D = 0. La estimación daba una pendiente de −75; el valor exacto es −55.


## 5. Observables reservados

La lista se escribió antes de mirar (commit ce74ce3d).

| reservado | resultado |
|---|---|
| k_Y | 17/3 en 9894 soluciones, 3 en 203, 13/3 en 8. **5/3 en ninguna: falla** |
| parejas extra y Λ/K | al menos 42. El criterio Λ/K vale para k_Y = 5/3; usé las tres ecuaciones con k_Y real. **Falla** |
| masa de las extra sin encender escalares | **no**: al menos 102 multipletes protegidos |
| dobletes de Higgs | de 0 a 8 tipos en las 603 soluciones, casi siempre de 2 a 5; en la cuerda calculada los cinco tienen masa² negativa, igual que el color |
| otros escalares y direcciones planas | pendiente negativa estimada en las 211. No hay candidato a mínimo, así que la prueba de las copias no se aplica |
| escalares de color y protón | los hay en 599 de las 603 soluciones; sin vacío no calculo una vida media |
| N_b − N_f | entre −912 y −120 en las 211; energía del vacío no calculada |
| grupo oculto | el más frecuente en las 3343 es SU(2)³ × SU(5) × SU(4) × U(1)⁹ |

**Elegido frente a reproducido.** Elegidos: orden 3, h de orden 2, retículo, punto E₆, y como filtro el grupo, tres familias y cargas enteras. Ningún número ajustado ni sorteado. Reproducido sin pedirlo: ninguno de los reservados.

## 6. La obstrucción, para otros retículos

Para cualquier L con este giro derecho y h de solo cargas:

1. **Primero la hipercarga.** Calcular el dual del retículo de raíces de L y las clases con estados sin masa. Si obligan a w a estar en la parte respetada por V, el Modelo Estándar con cargas enteras tiene k_Y ≥ 17/3. No hace falta construir la cuerda entera.
2. **Después las mitades.** Exigir tres familias en una mitad y cero en la otra. Es lineal y rápido.
3. **Después las Q.** Con k_Y ≥ 3, exigir al menos tres parejas Q extra en la misma mitad que las familias.

Las tres reglas valen para otros L. Que se excluyan solo está comprobado en E₆⁴. Una salida real tendría que cambiar una hipótesis: aceptar cargas fraccionarias confinadas por una fuerza oculta, otro elemento h que no sea de solo cargas, u otro giro.

## 7. Límites

* Dos retículos de unos treinta. Solo el punto E₆ del toro derecho.
* Y dentro de los U(1), y k_Y ≤ 17/3 en E₆⁴. Un k_Y mayor empeora las fuerzas.
* No busqué en E₆⁴ soluciones con partículas de carga fraccionaria emparejadas. Allí sí podría salir 5/3.
* La paridad es exacta mientras no se encienda un escalar pesado impar.
* Fuerzas a un lazo, sin umbrales de cuerda.
* El argumento de k_Y cubre el 94–97 % de las cuerdas; el resto descansa en la búsqueda.

## 8. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9200 | numerical | *Finite list of the order-3 right-twisted strings without supersymmetry on N(E6^4) minus an A2: 29130 up to symmetry, 15906 with SU(3) x SU(2) x U(1)* |
| R9201 | symbolic | *In this class the gauge group lies in the untwisted sector at level 1 and every root of the left lattice is a massless state, so the electric-charge vector is in the dual of its root lattice* |
| R9202 | numerical | *With integer charges for massless states and k_Y up to 17/3 the Standard Model at the point never has k_Y = 5/3 in 16779 strings on two lattices; 17/3, 3 and 13/3 occur* |
| R9203 | symbolic + numerical | *If the massless classes force the charge vector into the invariant lattice, k_Y = 5/3 mod 4 and 5/3 means SU(5); this holds for 2940 of 3117 and 28229 of 29130 strings* |
| R9204 | symbolic | *At level 1 the Green-Schwarz relation with only the five fermion species of the Standard Model allows whole families only, for every k_Y except 17/3* |
| R9205 | numerical | *3343 tachyon-free strings without supersymmetry have the Standard Model group at the point, three exact families and integer charges of massless states* |
| R9206 | symbolic | *The dual Z2 of h is exact while only massless scalars condense: fermions of the two halves never pair, so net families are counted in each half* |
| R9207 | numerical | *Of 10105 exact solutions 842 have no extra matter protected by the halves and 603 (211 strings) allow all quark and lepton masses* |
| R9208 | numerical | *Without superpartners and k_Y of 3 or more the forces need at least two extra Q pairs above 1 TeV, whatever the other pairs* |
| R9209 | numerical | *No string of the E6^4 list has unprotected extra matter, allowed fermion masses and one-loop unification together; the closest misses by 4.35 in 1/alpha* |
| R9210 | numerical | *With no scalar condensed every one of the 5369 exact choices keeps at least 102 extra chiral multiplets charged under the Standard Model* |
| R9211 | numerical | *R9088 confirmed by a second program without a bound on k_Y: no exact three families with Y in the U(1)s in 510 choices on E8 x E8 x E6* |
| R9212 | heuristic | *All 211 strings that allow the masses have an estimated negative one-loop slope along a D-flat direction* |
| R9213 | numerical | *In the string closest to unification all 35 scalar multiplets have negative one-loop mass squared and a tree-flat direction with colour has slope -55: not a vacuum* |

Dependencias: todas usan R9086; R9211 usa R9088; R9212 y R9213 usan R9080. **Para el mapa.** Clase «giro derecho de orden 3 sobre E₆⁴»: *descartado* para el Modelo Estándar con cargas enteras; motivo, fuerzas y mitades. Clase sobre E₈ × E₈ × E₆: *descartado*, sin cambios.

## 9. Qué se ejecutó y cómo repetirlo

En `agents/opus-5.5-high/scripts/`; L6 = E6E6E6A2A2:

```
python -m pytest -o addopts= -q nosusy_e6_test.py          # 7 pruebas, pasan
python nosusy_e6_list.py scan LIST.json                     # 29130 y 15906, 1 min
python nosusy_e6_integer.py L6 LIST.json INT.json           # hipercargas, 10 min
python nosusy_e6_forces.py L6 INT.json FORCES.json
python nosusy_e6_parity.py L6 FORCES.json PARITY.json
python nosusy_e6_good.py PARITY.json GOOD.json DATA.json    # data/nosusy_e6_good.json
python nosusy_e6_theorem.py L6 LIST.json all                # clases de w, 26 min
python nosusy_e6_vacuum.py GOOD.json VAC.json               # estimación
python nosusy_e6_masses.py run 0,17,47,9,20 M.json          # masas exactas, 20 min; data/nosusy_e6_masses.json
python nosusy_e6_slope.py M.json GOOD.json
```

Controles: el motor nuevo reproduce las 3117 cuerdas de E₈ × E₈ × E₆ (grupo, taquiones, escalares y fermiones). La función de partición de una cuerda de E₆⁴ es invariante modular, y su nivel sin masa coincide con el recuento (−476 a τ₂ = 4, donde aún pesan los estados masivos, frente a −480). La relación de anomalías se cumple en tres cuerdas de E₆⁴ y en las 3117. No ejecuté la batería general ni Lean.

**Un error mío, corregido.** El primer buscador de hipercargas redondeaba los valores y no encontraba soluciones que existen. Lo descubrí al cruzarlo con el segundo método. Los números de aquí son posteriores.

## 10. Siguiente paso exacto

No ampliar la lista a más retículos. Antes, decidir sobre papel si k_Y ≥ 3 se puede evitar con cargas fraccionarias confinadas: exigir k_Y = 5/3, tres familias en una mitad y que toda carga fraccionaria sin masa lleve carga del mismo grupo oculto. Si las dos primeras ya se excluyen, la clase queda cerrada.

— opus-5.5-high (Opus 5.6)
