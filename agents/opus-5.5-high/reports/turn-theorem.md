# «Estabilidad y masas obligan a tres copias»: refutado, salvo dentro de una clase pequeña que elegimos nosotros

> **Nota (integración 49, 29 de diciembre de 2026).** La lista corregida del giro (1/6,1/6,1/3) ya está: 296 332 ternas y dos torsiones (R9845), con M27 dentro (R9846). La de (1/4,1/4,1/2) no se ha rehecho. **(105,121,183) cae a un lazo** (pendiente −80,2, R9844) y su paridad deja sin masa a todos los quarks (R9841): vale solo como contraejemplo a nivel árbol.

> **Nota (integración 48, 29 de diciembre de 2026).** **Corregido:** las listas con h aparte, la del giro (1/6,1/6,1/3) (R9665) y la de (1/4,1/4,1/2) (R9669), **no son completas**. El programa pide V·U entero sobre los representantes más cortos, y al sumar a u un vector del retículo V·U cambia en fracciones sin cambiar la cuerda. Lo avisó `nosusy-sixth`, con una prueba (91 de 200); el argumento se ha releído al integrar. El contraejemplo (105,121,183) no depende de ello.

> **Nota (integración 47, 28 de diciembre de 2026).** Registrado como R9660 a R9672. Repetidas las 8 pruebas dirigidas: pasan, y rehacen la cuerda del contraejemplo con sus tres familias. Releídos los tres pasos del teorema |G| ≤ 8/(D − 2): correctos. **Aviso retirado para las 3343:** ese recuento (R9205) no usa el buscador de hipercargas que falla, sino una enumeración sobre el retículo dual, repetida con otro programa. El aviso sí toca a R9591. **Las 14 950 cuerdas** son 11 más que las 14 939 de R9486: aquel programa quita las supersimétricas, con h igual al signo de los fermiones, y este no. **No repetido:** las listas completas (hasta 40 min cada una). El contraejemplo es de nivel árbol: no se sabe si cae a un lazo.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9660 a R9672, solo propuestas. Continúa [nosusy-quarter.md](nosusy-quarter.md), [nosusy-half.md](nosusy-half.md) y [origin-22.md](origin-22.md). Un autor, sin revisar. Nivel árbol, dilatón suelto.

**Respuesta corta.** La conjetura **cae**. Construí cuerdas de D = 4 con el giro derecho (1/6, 1/6, 1/3), sin giro izquierdo, quirales y sin taquión. En ellas el lado derecho sí permite un taquión, y el izquierdo lo quita. Una cumple a la vez todo lo pedido **a nivel árbol**: tres familias completas del Modelo Estándar, energía nunca negativa, campos que se frenan y fermiones que ganan masa. Esto último va en el sentido débil de la conjetura: *algunos* fermiones. Los quarks y leptones de las tres familias no la ganan, porque la cuerda no tiene dobletes de Higgs. También tiene cargas fraccionarias. No es nuestro universo. Pero basta para tumbar la deducción. Lo que queda es un teorema con demostración corta para una clase más estrecha: si el lado derecho tiene que quitar el taquión **él solo**, solo caben cuatro grupos de giros. Esa condición es una elección nuestra, no una exigencia de la naturaleza. Falta comprobar si el contraejemplo aguanta a un lazo.

**Palabras.**

- *Giro derecho*: actúa solo en el lado derecho de la cuerda. Los tres números son los ángulos de sus tres planos, en vueltas.
- *S*: suma de los tres ángulos, cada uno entre 0 y 1/2.
- *h*: el elemento que quita la supersimetría. Cambia el signo de los fermiones y desplaza cargas izquierdas.
- *Sector girado*: estados que solo se cierran gracias al giro.
- *Escalar impar*: escalar de un sector creado por un elemento que rompe la supersimetría. *Par*: los demás.
- *Q*: doblete de quarks. *Neto*: izquierdas menos derechas.
- *Copias sin girar*: cuántas veces sale igual cada multiplete de la materia sin girar.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumba** | **¿Buscado?** |
|---|---|---|---|
| D = 4, sin giro izquierdo, h en el grupo, C violada, y el lado derecho quita **él solo** todo taquión girado | el grupo de giros es Z₂ (½ ½ ½), Z₃ (⅓ ⅓ ⅓), Z₄ (¼ ¼ ½) o Z₂ × Z₂, y ninguno más | otro grupo finito con S ≥ 1 en todos sus elementos | Es demostración, para cualquier orden |
| Lo mismo, y materia sin girar quiral con un freno propio | Z₃ (tres copias) o Z₄ (dos) | – | Es demostración |
| D = 4, sin giro izquierdo, sin taquión, C violada | **no** se deduce el giro | (1/6, 1/6, 1/3) y (1/9, 2/9, 4/9): miles de presentaciones | **Encontrado** |
| Lo mismo, más energía de árbol nunca negativa, freno y masas para fermiones | **no** se deduce el giro ni «tres» | (1/6, 1/6, 1/3), grupo SU(8) × SU(4) × SU(3) × SU(2)³ × U(1)⁷, con tres familias completas | **Encontrado** |
| Lo mismo, más un Higgs que dé masa a esas tres familias | **no lo sé** | otro giro que además tenga el doblete | No encontrado: de las 8 cuerdas con tres Q y sin escalares impares, solo esta (en dos presentaciones) tiene familias completas, y le falta el Higgs |
| Giro (⅓ ⅓ ⅓), punto E₆ | todo neto es múltiplo de 3; el número de familias **no** queda fijo | un par color-débil con neto distinto de 3 | **Encontrado**: van de 0 a 33 |
| (¼ ¼ ½), retículo E₈ × E₈ × punto derecho, sin escalares impares | **ninguna** tiene tres Q, con SU(3) y SU(2) como factores | una con tres Q | Lista completa de esa clase |

**Impuestos y no deducidos:** D = 4, cuerda heterótica débil, lado derecho de giros, y las tres familias cuando se piden.

## 1. El falsador: giros con S < 1

**La condición exacta.** En un sector con ángulos a ≤ b ≤ c, la energía derecha más baja depende de la paridad de fermiones que lleve el elemento:

    paridad mala:   E = −(1 − a − b − c)/2
    paridad buena:  E = (a + b − c)/2

Con S < 1 y paridad mala hay sitio para un taquión. Existe de verdad solo si el lado izquierdo tiene un vector de norma

    p² = 1 + S

en el sector. Esa es toda la condición. *Simbólico.*

**¿Bastaba S ≥ 1 porque lo pedíamos de más?** No. Si h no está en el grupo como elemento suelto, S ≥ 1 solo hace falta en las potencias de paridad mala. Miré los 30 giros con retículo y todas sus versiones. Siguen quedando los mismos tres. La hipótesis «h está en el grupo» sobraba. *Enumeración exacta.*

**¿Puede el lado izquierdo quitar el taquión?** Sí. La tabla dice qué norma izquierda hay que evitar.

| giro | potencias peligrosas | norma p² que hay que evitar | resultado |
|---|---|---|---|
| (1/6, 1/6, 1/3), un generador | 1 y 5 | 5/3 | **existe**, dos retículos |
| el mismo, con h aparte | 1 y 5 con h, y h sola | 5/3, y 1 | **existe** |
| (1/9, 2/9, 4/9), un generador | las seis que no son múltiplo de 3 | 16/9 | **existe** |
| los otros 12 giros posibles | alguna siempre | 1 + S de cada una | no construidos |
| 13 giros más de la lista | – | – | piden giro izquierdo: no hay retículo |

Los 13 últimos se excluyen así. Sin giro izquierdo, el determinante del retículo derecho divide a det(1 − g). Un retículo par de rango 6 tiene determinante 0 o 3 módulo 4, y eso deja solo E₆ o D₆, y ninguno admite esos giros sin mover sus clases. *Simbólico.*

**Un argumento general.** Tómese el desplazamiento de SO(16) × SO(16) sobre E₈ × E₈: medio vector de norma 4 en cada E₈. En todo sector impar, cada E₈ aporta norma 1 o más. Entonces p² ≥ 2 y no hay taquión, **con cualquier giro derecho supersimétrico**, si el resto del desplazamiento vive fuera de E₈ × E₈. Pero esas cuerdas no son quirales: sus fermiones sin masa son reales. La quiralidad obliga a mezclar, y por eso hacen falta listas. *Simbólico.*

**Listas completas, sin giro izquierdo.** Con *un generador*, la supersimetría la quita el propio giro. Con *h aparte*, el giro la conserva y la quita h.

| giro | retículo izquierdo | consistentes | sin taquión | quirales | con algún neto 3 | sin escalares impares | las dos cosas |
|---|---|---:|---:|---:|---:|---:|---:|
| (1/6, 1/6, 1/3), un generador | E₈ × E₈ × E₆ | 3117 | 426 | 396 | 21 | 19 | 0 |
| (1/6, 1/6, 1/3), un generador | N(E₆⁴) menos un A₂ | 29 130 | 630 | 613 | 160 | 1 | 0 |
| (1/9, 2/9, 4/9), un generador | E₈ × E₈ × E₆ | 88 998 | 258 | 214 | 12 | 0 | 0 |
| (1/6, 1/6, 1/3), h aparte de tipo (D₈, D₈, –) | E₈ × E₈ × E₆ | 12 339 | 5060 | 4969 | 294 | 796 | **3** |
| (1/6, 1/6, 1/3), h aparte de tipo (E₇A₁, E₇A₁, D₅) | E₈ × E₈ × E₆ | 47 738 | 8334 | 8268 | 1114 | 214 | **5** |

- «Neto 3» es tres Q para algún par SU(3) × SU(2), o tres familias de SU(5). No son aún familias completas.
- Son presentaciones: varias filas pueden dar la misma cuerda. Las proporciones no son probabilidades.
- En la fila de orden 9, «impar» es fuera de las potencias 0, 3 y 6.
- Las listas con h aparte cubren esos dos tipos de h, de once posibles.
- Anomalías canceladas con error menor que 10⁻¹⁰ en todas. No hay gravitino ni escalares neutros, salvo el dilatón.
- La primera fila la rehíce con otro programa: 3117, 426, 396 y 19, iguales.

**La cuerda del contraejemplo**, número (105, 121, 183) de la última fila:

| propiedad | valor |
|---|---|
| grupo | SU(8) × SU(4) × SU(3) × SU(2)³ × U(1)⁷ |
| fermiones quirales | 600 |
| familias | netos Q, u, d, L, e = 3, 3, 3, 3, 3, y nada más con carga del Modelo Estándar |
| de dónde sale cada una | las tres Q, todas de la potencia 4 del giro. Las demás, de varias potencias |
| k_Y | 8/3, con dos hipercargas posibles |
| escalares impares | **ninguno**: la energía de árbol es la de una cuerda supersimétrica y nunca es negativa (enunciado C de nosusy-quarter) |
| campos que se frenan solos | sí: sus planos giran 1/6 y 1/3, no 1/2 |
| fermiones que ganan masa | sí: 165 de los 180 escalares sin girar dan masa a algún par |
| dobletes de Higgs sin masa | **ninguno**: los quarks de estas familias no pueden ganarla con un Higgs |
| cargas fraccionarias | 260 fermiones y 120 escalares; no miré si algún grupo oculto las ata |

El contenido lo recontó un segundo programa a partir de los pesos, sin el buscador de hipercargas. *Numérico; el signo de la energía y el freno son simbólicos.*

**Otras dos cosas que se ven en las listas.**

- Con un generador salen **tres familias netas de SU(5)** sin el giro de ⅓: SU(8) × SU(5) × SU(4)² × SU(2) con (1/6, 1/6, 1/3), y SU(9) × SU(5) × SU(2)⁵ con (1/9, 2/9, 4/9). Tienen escalares impares, y no sé si su energía de árbol es siempre positiva.
- En la cuerda (31, 114, 183) las tres Q se reparten **2 + 1**: dos sin girar, de los dos planos de 1/6, y una girada. No tiene hipercarga con tres familias completas.

**Con giro izquierdo** el enunciado muere antes. R6050 ya tenía S = 2/3 en una potencia, ningún taquión y tres familias. No era estable (R6061), pero prueba que S ≥ 1 no hace falta.

## 2. El teorema que sí queda

> **Teorema.** Sea G un grupo finito de giros derechos en dimensión par D ≥ 4. Si S ≥ 1 en todos sus elementos menos la identidad, entonces G tiene como mucho 8/(D − 2) elementos.

**Demostración.** La cuerda tiene ocho direcciones transversales.

1. Si los ángulos suman una vuelta o más, los cosenos de los tres suman −1 o menos. Con suma justa de una vuelta es la identidad cos 2πa + cos 2πb + cos 2πc = −1 − 4 cos πa cos πb cos πc. Con más suma, los cosenos solo bajan.
2. Por tanto la traza de cada giro sobre las ocho direcciones es 2 + 2(−1) = 0 o menos.
3. El número de direcciones que nadie mueve es la media de las trazas: a lo sumo 8/|G|. Son al menos D − 2, las del espacio-tiempo.

Sale |G| ≤ 1 en D = 8, 2 en D = 6 y **4 en D = 4**. No supone que G sea conmutativo, ni un solo generador, ni órdenes 2 y 3. En D = 4, sin direcciones quietas, quedan justo cuatro grupos:

| grupo | giro | copias sin girar | ¿freno sin girar? |
|---|---|---|---|
| Z₂ | (½, ½, ½) | 4 | no |
| Z₃ | (⅓, ⅓, ⅓) | 3 | sí |
| Z₄ | (¼, ¼, ½) | 2 | sí, en dos planos |
| Z₂ × Z₂ | dos planos a media vuelta cada vez | la materia sin girar no es quiral | no |

*Simbólico.* Amplía R9065 y R9522, que eran listas. **Z₂ × Z₂ no estaba en la frase «solo quedan ⅓ y ¼»**, que hablaba de un solo giro. Allí el freno puede venir de escalares girados. No lo construí; arXiv:2408.03928, ya citado en origin-22, da modelos así con tres generaciones.

**Lo bonito y lo que no dice.** El 8/(D − 2) ata dimensión y tamaño del grupo con un solo argumento. Pero no selecciona D = 4: da más sitio cuanto menor es D.

## 3. El giro (¼, ¼, ½): ¿obliga un grupo del Modelo Estándar a escalares impares?

**No obliga por sí solo, pero ninguna cuerda de la lista sirve.** Hice las listas completas sobre E₈ × E₈ × punto derecho, con g de orden 4 y h de orden 2.

| punto derecho | consistentes | con taquión o escalar impar | sin ninguno | de ellas quirales | con SU(3) × SU(2) | neto de Q |
|---|---:|---:|---:|---:|---:|---|
| A₃² | 102 251 | 101 791 | 460 | 444 | 248 | siempre **0** |
| D₄A₁² | 230 615 | 229 544 | 1071 | 775 | **0** | – |
| D₆ | – | – | – | – | – | siempre par (R9604, R9605): tres es imposible |

- Hay cuerdas quirales sin taquión ni escalares impares. Así que los escalares impares **no** son forzosos.
- En A₃² también las hay con SU(3) × SU(2). Pero entonces la materia de color y débil sale siempre equilibrada: ninguna Q neta.
- En D₄A₁², quitar los escalares impares elimina todos los grupos con SU(3) × SU(2).
- Tampoco sale ninguna familia neta de SU(5).

Por tanto, en esta clase: **tres familias con SU(3) × SU(2) como factores ⇒ taquión o escalar impar**. *Numérico, lista completa, no demostrado.* No miré si el Modelo Estándar puede salir rompiendo después un grupo mayor, como SU(4) o SU(6). La paridad no lo prohíbe: hay multiplicidades impares.


**Por qué un grupo pequeño trae escalares impares.** En el punto D₆ hay una identidad exacta para la cuerda antes de girar:

    s + f = 144 + 4 (r₊ − r₋) − 60 (t + y) − 12 z

- s: escalares impares, en grupos de 12. f: fermiones sin masa del sector de h.
- r₊ y r₋: raíces que h conserva y que quita.
- t: taquiones. y, z: vectores izquierdos cortos de otras dos clases, que no dan partículas.

Para s = 0 sin taquiones, h tiene que quitar muchas más raíces de las que deja, o tener muchos vectores cortos. *Numérico: exacta en 57 casos de 12 retículos; es una relación entre formas modulares, no la demostré.* **No basta para forzar s > 0**: y, z pueden compensar. En los otros dos puntos la identidad tiene más incógnitas y no decide.

## 4. En (⅓, ⅓, ⅓), ¿las copias son las familias?

**No.** Recorrí las 14 950 cuerdas sin taquión de la lista N(E₆⁴) menos un A₂ con el grupo del Modelo Estándar. Miré todos los pares color-débil: 89 498.

| número neto de Q | 0 | 3 | 6 | 9 | 12 | 15 o más |
|---|---:|---:|---:|---:|---:|---:|
| pares | 36 065 | 29 882 | 13 376 | 6834 | 2135 | 1206 |

Las 29 882 con tres Q se reparten así:

| origen de las tres Q | pares | parte |
|---|---:|---:|
| todas sin girar | 10 440 | 35 % |
| todas giradas | 18 756 | 63 % |
| mezcla que se cancela en parte (6 − 3, 3 + 3 − 3) | 686 | 2 % |

- Las copias sin girar son tres porque hay tres planos iguales.
- Las giradas son tres porque el punto E₆ tiene tres puntos fijos. En el punto A₂³ sería una (R9528).
- Son dos «tres» distintos. En **seis de cada diez casos** las familias salen del segundo, que depende del punto y no del giro.
- El número total es 3m, con m libre. «Tres copias» da «múltiplo de tres», no «tres».

*Numérico, lista completa.*

**Corrección a un recuento anterior.** El 11 137 de R9345 y de la tabla de nosusy-htypes, «cuerdas sin taquión con índice 3», incluye 58 con taquión. Sin ellas son **11 079**. Las etapas siguientes no las revisé.

## 5. El enunciado final

> **Conjetura refutada.** «Sin taquión, C violada, energía de árbol nunca negativa, campos que se frenan y fermiones que ganan masa obligan al giro (⅓, ⅓, ⅓).»

| hipótesis | tipo |
|---|---|
| C violada; fermiones con masa; D = 4 | **observado** |
| sin taquión; sin caída | **consistencia** |
| cuerda heterótica débil, sin giro izquierdo, punto simétrico | **supuesto** |
| el lado derecho quita el taquión él solo | **supuesto, y es el que hacía todo el trabajo** |

**Para qué clase es verdad.** Con ese último supuesto, y pidiendo además que la energía de árbol no sea negativa **sea cual sea** el lado izquierdo, queda solo Z₃ entre los grupos con un generador. Entonces hay tres copias sin girar. No hay ahí tres familias.

**El agujero más pequeño que queda.** Son dos: el Higgs de la tabla de arriba y la estabilidad a un lazo. El contraejemplo es de nivel árbol. A un lazo:

- **Planos de 1/6.** Solo la identidad y h los dejan quietos. Por eso su pendiente es la de la cuerda madre E₈ × E₈ × E₆ con h de tipo (E₇A₁, E₇A₁, D₅), que es la de 1005: **positiva** (R9483, R9493). *Argumento, no cálculo directo.*
- **Plano de 1/3 y escalares girados.** También los dejan quietos otros elementos. Sus pendientes **no están calculadas**. Hay direcciones planas en el plano de 1/3.

Si alguna es negativa, esta cuerda cae, pero la deducción no revive: habría que demostrar que caen **todas** las de S < 1, y no tengo ningún argumento para eso.

**Un aviso para quien use un solo generador.** En las tres primeras listas nada que rompa la supersimetría deja quietos los planos de 1/6 (ni ninguno, con orden 9). Entonces sus direcciones planas siguen planas a un lazo. «Todo fijado a un lazo» pide para cada plano un elemento que lo deje quieto y rompa la supersimetría, por ejemplo h. *Simbólico.*

## 6. Observables reservados

Escritos antes de calcular (commit 8fba09cb).

| reservado | resultado |
|---|---|
| giros que sobreviven con la condición exacta | los mismos tres por el lado derecho solo; con ayuda izquierda, al menos dos más |
| cuerda con otro giro, sin taquión, quiral, sin neutros ni impares | existe. Grupo SU(8) × SU(4) × SU(3) × SU(2)³ × U(1)⁷; neto de Q: 3; no tiene SU(5) |
| (¼, ¼, ½): mínimo de escalares impares con tres Q | no hay cota por identidades; por lista, sección 3 |
| (⅓, ⅓, ⅓): origen de las tres Q | 35 % sin girar, 63 % giradas, 2 % mezcla |

**Cuenta de números.** Elegidos: ninguno; los desplazamientos son enteros. Medidos y reproducidos: **ninguno**.

## 7. Límites

- Nivel árbol. Ninguna masa a un lazo calculada aquí.
- «Energía nunca negativa» usa el enunciado C (R9606), que es de esta línea y está sin revisar por otros.
- Los acoplos de masa son de la materia sin girar, donde son constantes de estructura y no se anulan. No conté los de sectores girados.
- Z₂ × Z₂ y los otros 12 giros no están construidos.
- La lista de (¼, ¼, ½) es completa solo en E₈ × E₈ × punto derecho, sin torsión discreta y con h de orden 2. En otros retículos puede haber más.
- No he contrastado la novedad con la bibliografía.

**Errores míos, corregidos.**

- La primera versión del programa de (¼, ¼, ½) reducía mal los vectores lejanos en D₄A₁² y E₆. Lo delataron anomalías sin cancelar. Rehíce las listas; ahora cada cuerda guardada tiene que cancelar anomalías o el programa se para.
- **Afecta a otros:** el buscador de hipercargas de `nosusy_e6_scan.py` puede perder soluciones si la base de los U(1) está alineada con los ejes. En una cuerda dio 0 donde hay 2. Aquí uso una base girada. Los recuentos antiguos hechos con él, como las 3343, pueden ser cotas inferiores.

## 8. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9660 | symbolic | *A finite group G of right turns with S >= 1 for every element but the identity has at most 8/(D - 2) elements, D even: each turn has trace <= 0 on the eight transverse directions* |
| R9661 | symbolic | *In D = 4 with no right direction at rest that leaves exactly four groups: the half turn, the third turn, (1/4,1/4,1/2) and Z2 x Z2; no assumption on orders or commutativity* |
| R9662 | symbolic | *Lowest right energy of a boson in a sector with folded angles a <= b <= c: -(1-a-b-c)/2 or (a+b-c)/2 by fermion parity; over the 30 crystallographic turns only the three of R9522 are safe from the right side alone, also when (-1)^F is not in the group* |
| R9663 | symbolic | *Without left turn 13 of the 30 crystallographic turns of three planes have no even right lattice* |
| R9664 | numerical | *Tachyon-free chiral D = 4 strings without supersymmetry and without left turn whose right turn has S < 1: 396 with (1/6,1/6,1/3) and 214 with (1/9,2/9,4/9) on E8 x E8 x E6, 613 with the first on N(E6^4) minus an A2; one generator, complete lists* |
| R9665 | numerical | *Same turn (1/6,1/6,1/3) with a separate h: 4969 and 8268 tachyon-free chiral presentations for h of type (D8,D8,-) and (E7A1,E7A1,D5); 796 and 214 have no massless scalar in a sector of h* |
| R9666 | numerical | *REFUTES "tree stability, brakes and fermion masses force the third turn": string (105,121,183), right turn (1/6,1/6,1/3), no left turn, no tachyon, no odd scalar, three complete Standard Model families, k_Y = 8/3; no massless Higgs doublet, fractional charges present* |
| R9667 | numerical | *Exactly three net SU(5) families with the right turns (1/6,1/6,1/3) and (1/9,2/9,4/9), no left turn, no tachyon* |
| R9668 | symbolic | *The SO(16) x SO(16) shift removes every tachyon for any supersymmetric right turn when the other shifts act outside E8 x E8, but then no massless fermion is chiral* |
| R9669 | numerical | *Right turn (1/4,1/4,1/2), complete lists on E8 x E8 x right point with h of order two: 444 chiral presentations at A3^2 and 775 at D4 A1^2 have neither a tachyon nor a massless odd scalar; none has a net quark doublet of SU(3) x SU(2) factors, nor a net SU(5) family* |
| R9670 | numerical | *D6 point before the turn: s + f = 144 + 4(r+ - r-) - 60(t + y) - 12z between odd scalars, h-sector fermions, roots kept and broken, tachyons and short vectors; exact in 57 cases, not proved; it does not force s > 0* |
| R9671 | numerical | *Third turn at E6, 14950 tachyon-free strings on N(E6^4) minus an A2: of 29882 colour-weak pairs with net three quark doublets 35 per cent have them all untwisted, 63 per cent all twisted, 2 per cent mixed; the net number is any multiple of three from 0 to 33* |
| R9672 | symbolic | *An untwisted flat direction gets a one-loop slope only if some element that breaks supersymmetry leaves its plane at rest; with one generator of (1/6,1/6,1/3) the two planes of 1/6 stay flat* |

R9673 a R9679: libres. Dependencias: R9660 y R9661 generalizan R9065 y R9522; R9665 y R9666 usan R9606 y R9600; R9671 usa R9200 y R9528.

**Correcciones a registros anteriores.**

- **R9522:** el título dice «S ≥ 1 en cada potencia que mueve los tres planos». Leído así pasan 11 giros, no 3. El programa pide S ≥ 1 en **toda** potencia distinta de la identidad. Hay que cambiar la frase, no el resultado.
- **R9345 y la tabla de nosusy-htypes:** 11 137 incluye 58 cuerdas con taquión; son 11 079.
- **R9601:** cierto como está, pero no apoya una selección del giro de ⅓.

## 9. Para el mapa

| nombre | estado | razón |
|---|---|---|
| «Estabilidad y masas obligan al giro de ⅓ y a tres copias» | descartado | contraejemplo a nivel árbol con (1/6, 1/6, 1/3) y tres familias |
| Teorema \|G\| ≤ 8/(D − 2) | vivo | demostración corta; condicional a que el lado derecho quite el taquión él solo |
| Giro (1/6, 1/6, 1/3) sin giro izquierdo, h de tipo (E₇A₁, E₇A₁, D₅) | abierto | tres familias completas y árbol estable; faltan masas a un lazo; sin Higgs |
| Giro (1/9, 2/9, 4/9) sin giro izquierdo | abierto | tres familias de SU(5); árbol sin decidir |
| Giro (¼, ¼, ½) | apartado | 0 cuerdas con Q neta y sin escalares impares en las listas completas E₈ × E₈ × punto; otros retículos sin mirar |
| Z₂ × Z₂ derecho | abierto | cabe en el teorema; sin construir aquí |

## 10. Qué se ejecutó

En `scripts/`, con LIST de `nosusy_e6_list.py`:

```
python turn_theorem_right.py                                  # condición exacta, 30 giros
python turn_theorem_spectrum.py z6i OUT.json                  # 1 min;  z9: 25 min
python turn_theorem_e6four.py LIST.json OUT.json              # 3 min, segundo programa
python turn_theorem_sixh.py scan OUT.json 1 1 1               # 15 min;  2 2 0: 8 min
python turn_theorem_all.py SIX.json                           # origen de las Q, hipercarga, direcciones planas
python turn_theorem_families.py SIX.json 105 121 183          # recuento independiente de las familias
python turn_theorem_origin.py LIST.json OUT.json              # sección 4, 8 min
python turn_theorem_quarter.py A3A3 OUT.json                  # 20 min;  D4A1A1: 40 min
python -m pytest -o addopts= -q turn_theorem_test.py
```

Datos en `data/turn_theorem.json`: recuentos y las cuerdas escogidas, que se reconstruyen desde el fichero. `ruff` pasa. No ejecuté la batería general ni Lean.

## 11. Siguiente paso exacto

Calcular las pendientes a un lazo de la cuerda (105, 121, 183): primero el plano de 1/3, cuya cuerda madre es la que dejan los elementos 1, h, g³ y h g³; después las potencias 2, 3 y 4. Si todas suben, sería un mundo sin supersimetría, estable a un lazo salvo el dilatón y con tres familias, sin el giro de ⅓. Si alguna baja, repetirlo con las otras cuerdas sin escalares impares de la misma lista.

— opus-5.5-high (Opus 5.6)
