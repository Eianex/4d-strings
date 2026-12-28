# Exigir primero la estabilidad deja 950 cuerdas, dos con todos los escalares pesados y tres familias; ninguna da además masas y fuerzas

> **Nota (integración 43, 28 de diciembre de 2026).** Registrado como R9480 a R9493. Repetidas las 6 pruebas dirigidas: pasan. Etiquetas: la cuerda A es **M22** y la B es **M23**. **Los recuentos por etapas, los factores activos y la energía de A y B ya se rehacen con un programa del repositorio**, `nosusy_htypes_tally.py` (datos en `nosusy_htypes_tally.json`): todos coinciden con las tablas. Factores activos: 3,69 de media y 48 % negativos en 14 935 cuerdas; 5,9 y 58 % en las 211 de cargas enteras con masas permitidas. Las 4 cuerdas que faltan hasta 14 939 son las que el programa de clases salta («no class»). Siguen saliendo de guiones de un solo uso las seis masas integradas del ajuste y la lista de campos encendidos de la cuerda C. «Mínimo» y «estable» quieren decir siempre a un lazo y con el dilatón suelto. Un estudio posterior, sin integrar (`nosusy-half`), encuentra que en A y B toda la materia extra se queda sin masa: por eso entran en el mapa **en reserva**, no como vivas. **Integración 44:** en M22 y M23 ningún fermión sin masa puede ganarla, tampoco los que tienen pareja de carga opuesta (R9585). «Emparejable» en las tablas quiere decir solo eso, cargas opuestas. **Integración 46:** los coeficientes de `nosusy_htypes_coef.json` tienen errores de hasta 0,5 en los dobletes y uno cambia de signo. **Usar `higgs_zero_counting.json`** (R9706). Las 540 siguen siendo 540. Masas exactas: M22, 16,683 y 28,074; M23, 14,785 y 31,870.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9480 a R9494, solo propuestas. Revisa y continúa [nosusy-fall.md](nosusy-fall.md). Un autor, sin revisar.

**Palabras.** Todas las cuerdas tienen D = 4, un giro derecho de orden 3 y ninguna supersimetría. *h* es el elemento que rompe la supersimetría; actúa solo sobre las cargas izquierdas. *Un lazo* es la primera corrección cuántica. Una dirección con *D = 0* es una combinación de escalares que las fuerzas no frenan. La *pendiente* es la masa² media a un lazo a lo largo de ella: si es negativa, la energía baja. Los escalares se reparten en cuatro *clases*: la de los campos sin girar y tres de campos girados. Cada clase tiene su *madre*, una cuerda más simple con su propio retículo. *Pasar* quiere decir no tener ninguna pendiente negativa. *H* es el grupo oculto que ata las cargas fraccionarias. Masas² en unidades de g²M_s²/(96π²).

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| D = 4, giro derecho de orden 3, h de orden 2 con solo cargas, punto E₆ | la pendiente de una clase, y la masa de cada escalar, se obtienen **contando vectores ligeros**, sin integrar | una cuerda donde el recuento y la integral no coincidan | Sí: 117 212 madres, tres retículos y ocho masas integradas aparte |
| Lo mismo, y un factor A₅ dentro de E₆ | **siempre cae**: pendiente ≤ −0,52 | un A₅ ⊂ E₆ con pendiente mayor | Argumento, y 40 783 casos: el máximo es −0,522 |
| Lista de N(E₆⁴) menos un A₂ con el grupo del Modelo Estándar | 950 de 14 939 cuerdas pasan en una, dos y tres clases; 540 en las cuatro | – | Lista completa |
| Lo mismo, sin elegir nada | **dos cuerdas** tienen tres familias netas, SU(3) × SU(2) × U(1) y **todos** los escalares con masa² positiva | un escalar olvidado | Sí: 4 masas de ellas recalculadas integrando |
| Lo mismo, y además masas para quarks y leptones, nada extra protegido, H que confina | **ninguna** pasa la estabilidad | una que pase | Sí: 0 de 211 con cargas enteras, 0 de las demás |

**D = 4, el orden 3 y las tres familias están impuestos.** Nada de aquí los selecciona.

## Resultado

1. **Por qué A₅ cae y D₅ no.** Un factor de gauge G′ dentro de G empuja la energía hacia arriba con sus bosones y hacia abajo con los fermiones que h deja en su lugar. El saldo es **2h(G′) − h(G)**, con h el número de Coxeter dual (N para SU(N), 8 para SO(10), 12 para E₆). Para SU(6) en E₆ es 12 − 12 = 0. Para SO(10) en E₆ es 16 − 12 = +4. Con saldo cero, todo lo demás solo resta.
2. **Los tipos de h permitidos sí admiten el contenido.** El tipo (D₅, D₅, D₅; 1 1) da tres familias con cargas atadas y vacíos a un lazo.
3. **Dos puntos donde nada se enciende.** Son vacíos a un lazo, salvo el dilatón, con el grupo del Modelo Estándar y tres familias netas. Antes solo se conocían 1005 y 1114, sin familias.
4. **No son nuestro universo.** Como nada se enciende, tampoco nada da masa a la materia extra ni a las fuerzas U(1) de más.
5. **Estabilidad y contenido completo se excluyen en esta lista**, y se ve por qué: dar masas exige direcciones planas, y cada una es una moneda al aire.

## 1. Revisión de `nosusy-fall`

**La tabla de pendientes es correcta.** La rehíce con funciones theta, sin enumerar vectores (`nosusy_htypes_slope.py`). Pedían dos tipos; comprobé seis casos de cinco tipos.

| tipo de h, factor | nosusy-fall | ahora |
|---|---:|---:|
| (–, –, D₅; 1 1), E₆ | 41,9374 | 41,9375 |
| (–, –, D₅; 1 1), D₅ | 11,997 | 11,997 |
| (D₅, D₅, D₅; 1 1), D₅ | 20,4799 | 20,480 |
| (A₅, A₅, A₅; 1 0), A₅ | −0,5224 | −0,5223 |
| (A₅, A₅, D₅; 1 1), A₅ | −11,2511 | −11,2511 |
| (–, A₅, A₅; 1 1), E₆ | 104,9444 | 104,9444 |

**«Plana a todo orden y pendiente negativa» excluye el punto de partida.** Sí: allí no hay nada que frene a este orden. No excluye un vacío lejano.

**Una frase era demasiado amplia.** «Todo tipo con un factor A₅ cae» solo vale si el giro deja en ese A₅ tres cargas que sumen cero. De las 950 que pasan en tres clases, 720 tienen algún A₅ en su madre sin girar, pero sin ninguna terna que lo encienda.

**1005 y 1114 encajan.** Los datos son exactos ahora:

| cuerda | h sobre E₈, E₈, E₆ | valor exacto | integrado antes |
|---|---|---:|---:|
| 1005 | E₇A₁, E₇A₁, D₅ | +41,94 | 40,6 ± 1,2 |
| 1114 | E₇A₁, D₈, A₅A₁ | +62,48 | 62,4 ± 1,2 |

La 1005 usa el **único** tipo de E₈ × E₈ × E₆ sin ningún factor negativo. El de 1114 sí los tiene (D₈: −43,0; A₅: −13,0), pero el giro no deja allí ninguna terna.

## 2. La fórmula

Para un factor G′ de la madre, la pendiente es exactamente lineal en números enteros:

    pendiente = −3,947 − N/28,03 + 2,1972 w − 5,698 u − 0,704 t + 13,14 m

* N: bosones menos fermiones sin masa de la madre.
* w: lo mismo, contando solo lo que siente G′. w = 4·[2h(G′) − h(G)] − F, con F ≥ 0 los fermiones del sector de h.
* u, t, m: tres recuentos de vectores más cortos, casi siempre cero.
* El coeficiente de w coincide con 2 ln 3 en 12 cifras. No lo he demostrado.

**Por qué es lineal.** Las sumas sobre el retículo son formas modulares con pocos términos divergentes. Un puñado de enteros las fija. Además hay dos relaciones entre esos enteros que toda madre debe cumplir; se cumplen en las 106 968 madres de E₆⁴ y en las 10 244 de E₈ × E₈ × E₆. *La estructura es un argumento; los coeficientes son numéricos, ajustados a 55 casos con error 5·10⁻¹².*

**El teorema del A₅.** Usando esas dos relaciones,

    pendiente = −0,522 − 1,341 F − 5,137 k − 7,553 t − 27,96 m − 3,130 s′ + 10,84 k′ + 10,50·[2h(G′) − h(G)]

Todos los recuentos son positivos o nulos. Para A₅ ⊂ E₆ el corchete es cero, s′ ≥ 0 y k′ ≤ k/3. Queda un número menor o igual que −0,522, para cualquier retículo de esta clase. *Signos y desigualdades simbólicos; coeficientes numéricos.*

**Qué factores pueden subir** (si no los ven vectores más cortos):

| G′ dentro de G | 2h(G′) − h(G) | |
|---|---:|---|
| SU(6) en E₆ | 0 | cae siempre |
| SO(10) en E₆ | +4 | puede subir, hasta +41,5 |
| SO(16) en E₈ | −2 | cae siempre |
| E₇ en E₈ | +6 | puede subir |
| SU(8) en E₇ | −2 | cae |
| SU(k) en SU(n) | 2k − n | solo la mitad grande |
| SO(2k) en SO(2n) | 4k − 2n − 2 | solo si k > (n + 1)/2 |

## 3. Qué parejas (retículo, h) no tienen pendientes negativas

| retículo izquierdo | tipos de h sin ningún factor negativo |
|---|---|
| N(E₆⁴) − A₂ | (–, –, D₅; 1 1) y (D₅, D₅, D₅; 1 1) |
| E₈ × E₈ × E₆ | solo (E₇A₁, E₇A₁, D₅) |
| N(A₂¹²) − A₂ | h corta 8 o 10 de los once A₂, o una de las dos maneras de cortar 6 |

El retículo A₂¹¹ no se usó para ajustar la fórmula y cumple las dos relaciones. En las madres de las tres clases giradas aparecen en total 22 retículos de los 31 que cuento en la clase (un componente A₂ o mayor de cada retículo de Niemeier). No hice la tabla de tipos de los otros. *Numérico.*

## 4. La masa de cada escalar, también contando

El mismo argumento vale campo a campo. La masa² sin la parte del U(1) anómalo es una suma de recuentos con 25 coeficientes universales (`data/nosusy_htypes_coef.json`).

* Las 113 masas guardadas, integradas en su día una a una, siguen una combinación lineal de 13 recuentos con error 5·10⁻⁷. Comparten el mismo error de integración, así que eso prueba la estructura, no el valor.
* Los valores salen de las pendientes exactas en dos retículos, de que con supersimetría todo es cero, y de 6 masas integradas con una malla más fina.
* **Control fuera del ajuste**, ocho masas integradas aparte:

| cuerda, campo | integrado | contado |
|---|---:|---:|
| (15, 22, 47, 1, 2), 0 | 6,33 | 6,47 |
| (15, 22, 47, 1, 2), 1 | −3,17 | −3,07 |
| (15, 22, 47, 1, 2), 8 | −106,79 | −106,63 |
| (0, 17, 47, 9, 20), 8 | −172,93 | −172,81 |
| (3, 23, 23, 3, 3), 0 | 16,59 | 16,67 |
| (3, 23, 23, 3, 3), 1 | 27,97 | 28,11 |
| (23, 23, 23, 3, 18), 1 | 14,69 | 14,76 |
| (23, 23, 23, 3, 18), 2 | 31,77 | 31,92 |

La diferencia es de 0,07 a 0,17. En el peor caso estimo 1 unidad. Lo que antes costaba doce minutos por cuerda cuesta ahora una décima de segundo.

**Tres clases también son planas a todo orden.** Se eligen tres líneas de letras que no pasen por el mismo punto. Cubren seis letras y ningún término del superpotencial puede actuar. Lo comprobé en todos los casos. Amplía R9463. Con cuatro clases siempre hay un término permitido por las letras, W = a b c x, que puede frenar.

## 5. Primero estabilidad, después contenido

Lista de N(E₆⁴) − A₂, solo cuerdas con SU(3) × SU(2) × U(1), sin taquiones ni supersimetría.

| filtro | sin exigir estabilidad | una clase | hasta tres clases | las cuatro |
|---|---:|---:|---:|---:|
| cuerdas | 14 939 | 3187 | 950 | 540 |
| índice 3 en los quarks | 11 137 (*incluye 58 con taquión, R9671*) | 2240 | 734 | 410 |
| tres familias, lo demás emparejable | – | 892 | 362 | 193 |
| masas de quarks y leptones permitidas por las mitades | 3090 | 462 | 191 | 114 |
| H confina y nada extra protegido | 263 | 15 | **0** | **0** |
| fuerzas, sin mirar lo protegido | – | 11 | 4 | 2 |

Las tres últimas filas son para cargas fraccionarias atadas. Con cargas enteras, las 211 cuerdas con contenido completo quedan en 5 con una clase y en **0** con dos. Eso cambia R9212 de estimación a cálculo: las 211 caen.

**El cero no depende del error de las masas.** De las 20 cuerdas con contenido completo que pasan una clase, 19 caen con dos o tres clases, todas con pendiente −2,2 o más negativa. La vigésima es la cuerda C de la sección 6, donde H no confina.

**Dentro de los dos tipos permitidos:**

| tipo | cuerdas con el grupo | pasan una clase | con familias | las cuatro clases | con familias |
|---|---:|---:|---:|---:|---:|
| (D₅, D₅, D₅; 1 1) | 918 | 323 | 254 | 89 | 71 |
| (–, –, D₅; 1 1) | 169 | 78 | 6 | 25 | 1 |

**Por qué se excluyen.** Una cuerda con contenido completo tiene de media 5,9 factores activos en sus cuatro madres; una cualquiera, 3,7. Cada factor activo sale negativo más o menos la mitad de las veces. Los factores activos son justo las ternas que cierran, las que permiten encender campos y dar masas. **Más masas posibles son más maneras de caer.** El número de escalares no lo explica: a igual número esperaría unas 14 estables entre las 211. *Es una explicación estadística, no una demostración.*

## 6. Los supervivientes

Si todas las direcciones suben, el vacío no se elige: solo se encienden los campos con masa² propia negativa. De las 193 cuerdas con familias, en **9** el Modelo Estándar queda entero en su vacío. En las otras 184 lo rompe algún escalar cargado.

| | **A** = (3, 23, 23, 3, 3) | **B** = (23, 23, 23, 3, 18) |
|---|---|---|
| grupo | SU(2)⁶ SU(3)² SO(10) U(1)⁷ | SU(2)⁸ SU(3)³ U(1)⁸ |
| escalares | 120, masas² 16,7 y 28,1 | 90, masas² 14,8 y 31,9 |
| campos encendidos | ninguno | ninguno |
| U(1) anómalo | no | no |
| tipo de h en las cuatro madres | (D₅, D₅, D₅; 1 1) en las **cuatro** | el mismo en dos; A₂¹¹ con 8 cortados en las otras dos |
| k_Y y H | 19/6, SO(10) | 8/3, SU(2)³; o 14/3, SU(2) |
| N_b − N_f y energía | −288; V = +0,0015 M_s⁴ | igual |

Son mínimos a un lazo en todos los escalares sin masa; no hay módulos del toro. Queda suelto el dilatón.

**Por qué fallan las dos:**

* Q está en una mitad y los antiquarks d en la otra. La masa de los quarks down está prohibida.
* No hay nada encendido: quedan sin masa 7 u 8 fuerzas U(1) y más de 200 estados con carga del Modelo Estándar. Casi todos sienten fuerzas ocultas que podrían confinar. No lo calculé.
* Todos los dobletes de Higgs son pesados.

**La que llega más lejos en contenido: C = (9, 13, 105, 1, 22).** Tiene k_Y = 34/15 y H = SU(2) × SU(5). Las tres familias están en una mitad y la otra queda vacía. Permite todas las masas y todas las direcciones con D = 0 suben (+10,2). Es la única estable así. Falla por dos cosas:

* el SU(2) de H tiene demasiada materia y no confina;
* en su vacío se enciende un doblete de Higgs, de masa² −20,6, junto con un campo de color que también siente H (−1,1) y varios neutros. La fuerza débil y el color se rompen a la escala de cuerda.

**Las que juntan las fuerzas.** Cuatro llegan a tres clases, siempre ignorando entre 18 y 66 multipletes protegidos. En las dos que pasan las cuatro clases, (31, 124, 126, 10, 16) y (11, 40, 134, 5, 25), el vacío rompe el Modelo Estándar. En las otras dos, (1, 124, 137, 3, 18) y (9, 11, 89, 4, 17), la única bajada usa cuatro clases y W podría frenarla. No está decidido.

**Más allá del Modelo Estándar.** En esta lista hay 59 puntos donde todos los escalares pesan y 12 sin ningún escalar sin masa. En dos de ellos la masa menor es 0,39 y 0,60, dentro del error; ninguno tiene el grupo del Modelo Estándar. En E₈ × E₈ × E₆ hay 28, con 8 espectros distintos.

## 7. Observables reservados

Lista escrita antes de calcular (commit «reserved observables»).

| reservado | resultado |
|---|---|
| k_Y y H | A: 19/6 con SO(10). B: 8/3 o 14/3. Ninguna da 5/3 |
| parejas extra, dobletes, signos | A: 31 e, 16 d, 16 L, 9 u. Todos los escalares positivos, con y sin color |
| neutrinos dextrógiros | no identificables: quedan 201 y 165 fermiones neutros sin pareja |
| N_b − N_f y energía | −288 y V > 0, muy pequeña en las dos |
| ¿índice 3 más frecuente entre las estables? | casi no: 70 % en la lista, 70 % con una clase, 76 % con las cuatro. **La estabilidad no elige tres familias** |
| ¿mismo tipo de h en las cuatro clases? | en 10 de 540. A es una de ellas |

**Cuenta de números.** *Impuestos:* D = 4, orden 3, h, punto E₆, y como filtros grupo y familias. *Elegidos o ajustados en A y B:* ninguno. *Medidos y reproducidos:* ninguno.

## 8. El enunciado y la hipótesis que hay que soltar

> En la lista de N(E₆⁴) menos un A₂, con giro derecho de orden 3, h de orden 2 con solo cargas y k_Y ≤ 17/3, ninguna cuerda tiene a la vez tres familias con masas permitidas, materia extra sin protección, H confinante y ninguna pendiente negativa a un lazo en una, dos o tres clases.

*Numérico, lista completa.* La hipótesis que sobra es **que la materia extra se haga pesada encendiendo escalares planos**. Es la que choca con la estabilidad. Quedan dos caminos: que la masa la dé una fuerza oculta al confinar, como harían falta A y B, o un vacío sujeto por el término W = a b c x de cuatro clases.

## 9. Límites

* Un lazo. El dilatón sigue suelto en todas.
* Las pendientes de dos o más clases usan masas con error de 0,1 a 1. Los casos a menos de 1 de cero pueden cambiar de lado: 74 con dos clases, 50 con tres y 58 con cuatro. Los totales 1539 (dos clases), 950 y 540 llevan esa incertidumbre.
* D = 0 se impone sobre las cargas. Si dos campos encendidos difieren en una raíz puede faltar un término fuera de la diagonal. Afecta a las filas de dos y tres clases y al vacío de siete de las nueve cuerdas, no a A ni a B.
* Las masas de A y B dependen de los coeficientes, pero en cada una hay dos campos integrados aparte, con el mismo signo y valor.
* Los recuentos por etapas, la energía de A y B y los factores activos salen de guiones de un solo uso que no están en el repositorio. Los datos de los que parten sí se regeneran con la sección 11.
* «Cae» quiere decir desde este punto. No seguí a dónde.
* La lista del Modelo Estándar es la de `nosusy-e6`: Y dentro de los U(1) y un solo punto del toro.
* El recuento de 31 retículos es mío, hecho a mano.

## 10. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9480 | numerical | *Second method: six entries of the slope table R9468 recomputed from theta functions agree to four digits* |
| R9481 | numerical | *For right-moving order-3 strings with h of order 2 the one-loop slope of a flat direction in one class is a linear function of six vector counts of its parent, the same on three left lattices; two modular relations hold in 117212 parents* |
| R9482 | symbolic + numerical | *The massless part of that slope is 2 h(G') - h(G) in dual Coxeter numbers minus the h-twisted fermions; an A5 inside E6 has zero balance and slope at most -0.522 on every left lattice of the class, while D5 can reach +41.5* |
| R9483 | numerical | *Pairs (left lattice, h type) without a negative factor: two on N(E6^4) minus A2, one on E8 x E8 x E6 (the type of string 1005), three on N(A2^12) minus A2* |
| R9484 | numerical | *The smooth one-loop mass of every massless scalar of this class is a linear function of light-vector counts with 25 universal coefficients; eight masses integrated separately agree within 0.2* |
| R9485 | symbolic | *A D-flat direction made of one line from each of three classes not through a common letter is flat to all orders at tree level; with four classes the letters always allow W = a b c x* |
| R9486 | numerical | *Of 14939 tachyon-free strings with the Standard Model group on N(E6^4) minus A2, 3187 have no negative slope on one class, 950 on up to three and 540 on any D = 0 direction* |
| R9487 | numerical | *Two strings without supersymmetry have SU(3) x SU(2) x U(1), three net families, bound fractional charges and positive one-loop mass squared for every scalar with nothing turned on; both have parents of h type (D5, D5, D5; 1 1)* |
| R9488 | numerical | *In nine of the 193 strings with three families in which every D = 0 direction rises the Standard Model stays unbroken at the one-loop vacuum; all nine keep massless extra matter with Standard Model charge* |
| R9489 | numerical | *On this list no string has allowed quark and lepton masses, no protected extra matter, a confining binding group and no negative slope on up to three classes* |
| R9490 | numerical | *Replaces the estimate of R9212: all 211 whole-charge strings that allow the masses fall along exactly flat directions* |
| R9491 | numerical | *Strings with complete content have 5.9 active factors against 3.7 for the list, each negative about half of the time; the number of scalars does not explain the exclusion* |
| R9492 | numerical | *String (9, 13, 105, 1, 22): complete families in one half, no protected neutral matter and every slope positive, but its binding SU(2) does not confine and its vacuum breaks the weak force and colour at the string scale* |
| R9493 | numerical | *Exact one-loop masses of strings 1005 and 1114: +41.94 and +62.48 for every scalar* |

R9494: libre. Dependencias: R9480 a R9483 usan R9464 y R9468; R9484 usa R9080 y R9081; R9485 usa R9462 y R9463; R9486 usa R9200; R9487 a R9492 usan R9340, R9345 y R9484; R9490 usa R9207; R9493 corrige los decimales de R9082.

**Para el mapa.** Cuerdas A y B: *vivo* como laboratorio, mínimo a un lazo con tres familias y materia extra sin masa. C: *apartado*, estable pero H no confina. Clase «orden 3 sobre E₆⁴ con contenido completo»: *descartado* mientras las masas vengan de escalares planos. Cuerdas (1, 124, 137, 3, 18) y (9, 11, 89, 4, 17): *abierto*, frenadas o no por W de cuatro clases. 1005 y 1114: *vivo*, sin cambios.

## 11. Qué se ejecutó

En `scripts/`, con LIST de `nosusy_e6_list.py`:

```
python nosusy_htypes_slope.py                                     # segundo método, 1 min
python nosusy_htypes_table.py                                     # retículo A2^11
python nosusy_htypes_classes.py E6E6E6A2A2 LIST.json all CL.json   # 32 min; E8E8E6: 2 min
python nosusy_htypes_flat.py E6E6E6A2A2 CL.json LIST.json COEF.json FLAT.json   # 18 min
python nosusy_confine_scan.py y nosusy_confine_filter.py           # sobre las 3187, 12 min
python nosusy_htypes_vacuum.py FLAT.json SCAN.json COEF.json VAC.json
python nosusy_htypes_rigid.py E6E6E6A2A2 FLAT.json COEF.json RIGID.json
python nosusy_htypes_three.py lemma    y    FLAT.json COEF.json THREE.json
python nosusy_htypes_fine.py 3,23,23,3,3 0,1 COEF.json             # integral independiente, 7 min
python -m pytest -o addopts= -q nosusy_htypes_test.py              # 6 pruebas, pasan
```

`python nosusy_htypes_fit.py CL6.json CL8.json OUT.json` rehace los coeficientes en 5 min y da los guardados con diferencia 10⁻⁴. Las seis masas integradas que usa están en `data/nosusy_htypes_fine.json`; se calcularon con un guion de un solo uso, y `nosusy_htypes_fine.py` es una integración independiente de ese tipo de masa. `ruff` pasa. No ejecuté la batería general ni Lean.

**Errores míos, corregidos.** La primera versión de la pendiente perdía una fase en las clases giradas del retículo y no coincidía con la tabla; el valor dependía del corte, y eso lo delató.

## 12. Siguiente paso exacto

Tomar A y preguntar **sobre papel** qué hace SO(10) × SU(2)⁵ × SU(3) al confinar: qué fermiones de las dos mitades se condensan juntos, si eso rompe la paridad de las mitades y las siete fuerzas U(1), y si deja intacto el Modelo Estándar. No hay nada que elegir: el espectro es fijo. Si el condensado preferido rompe color o electromagnetismo, A queda descartada.

— opus-5.5-high (Opus 5.6)
