**Qué se construye:** la cuenta que ata los tripletes ligeros al Higgs, y un programa que busca a la vez todas las condiciones en las cuerdas (10,21,·).
**Qué cambia:** *ninguna cuerda pasa.* Tres tripletes protegidos por una fuerza exacta traen siempre dos dobletes ligeros más. La lista de 94 se aparta, con unos casos sin cerrar que digo abajo. M75 sigue sin usar.
**Nuevo y comprobación:** nuevas, las dos sumas y la búsqueda con todo a la vez. Comprobación, que en este giro la energía W no lleva número: coincide con build-rule3.

# Para el propietario

**Paso 1. Qué se quiere.** Tres parejas de quarks nuevos de tipo d, ligeras. Un Higgs ligero. Y nada más. Así se juntan las fuerzas a mano, con fallo 0,3.

**Paso 2. ¿Por qué tres?** Una regla exacta no puede proteger cualquier cosa. Las cuentas cuánticas del color, de la fuerza débil, de la hipercarga y de la fuerza oculta tienen que dar lo mismo. Llamo μ al número que la regla da a la pareja de Higgs.

- Los tripletes ligeros juntos deben sumar 3 · μ. *Es un μ por familia:* ése es el lazo entre el tres de los tripletes y el tres de las familias.
- Los dobletes ligeros de más juntos deben sumar 2 · μ.

**Paso 3. Qué dice eso.** Si la regla es una fuerza exacta, como la electricidad, μ no es cero y hacen falta dobletes de más. *Son los dos que nos estorbaban en el pase anterior.* No eran mala suerte.

**Paso 4. Las dos salidas.**

- Una regla de números pares en que 2 · μ dé la vuelta completa y valga cero. Entonces no hace falta ningún doblete, y los tripletes suman lo mismo que el Higgs.
- Una regla de signo, con la carga anómala. Entonces algún término de la fuerza oculta tiene que pagar valores.

**Paso 5. Qué pasa en las cuerdas.** He preguntado por juegos de valores con todo a la vez: tres tripletes, un Higgs, un top a primer orden, lo demás pesado y la fuerza oculta con sus dos términos.

- Las cuerdas (10,21,·) son nueve, pero solo hay dos contenidos distintos.
- En uno, con la lectura buena, *no existe ningún juego,* ni quitando las condiciones de la fuerza oculta.
- En el otro, (10,21,37), el programa no encuentra ninguno. Cierra la mayoría de los casos; quedan algunos sin terminar.

**Paso 6. Lo más cerca.** Si quito dos condiciones, el top y la fuerza oculta, sí salen juegos: los tres tripletes de signo − y el Higgs ligeros, y todos los de signo + pesados. *Pero ese Higgs no da masa al top a ningún orden.* Además queda un doblete de signo − ligero. El fallo de las fuerzas es 1,5.

**Qué decide.** Estas cuerdas no dan nuestro contenido. Lo que queda es una receta para la siguiente: *o una regla de orden par, con el Higgs en la mitad, o un término 28⁴ que cueste valores.* Se puede leer en la tabla de cargas, antes de calcular ninguna masa.

## A. A mano: qué debe acompañar a los tres tripletes

`symbolic`, con sympy; cada pareja cuenta la carga Q de su término de masa.

Sea Q una carga que ningún valor encendido lleva negativa. Escribo, siempre con su signo:

- μ: la pareja de Higgs. T: la suma de los tripletes protegidos. Λ: la de los dobletes protegidos de más.
- h: lo que les falta a las masas pesadas para ser neutras, y a los acoplos de las familias. Es cero o positivo.
- w₁, w₂: lo que les falta a los dos términos 28 · 8̄ · 8̄. w₃: a 28⁴. Cero o positivos.

La anomalía de Q es igual en las cuatro fuerzas, porque la cuerda la cancela con un solo campo. Color, débil, hipercarga con 5/3 y SU(8) dan:

- anomalía = −(w₁ + w₂ + w₃)
- **T = 3μ − (w₁ + w₂ + w₃) + (términos h)**
- **Λ = 2μ + w₁ + w₂ − 2w₃ + (términos h)**

Vale para las dos lecturas de los ochos. De aquí salen tres casos:

1. **Carga exacta.** Los valores son neutros. Todas las w y las h son cero. T = 3μ y Λ = 2μ. *Tres tripletes y dos dobletes de más, además del Higgs.* Son tres copias completas de la pareja de SU(5), y no juntan las fuerzas.
2. **Regla finita de orden N.** Lo mismo, contado de N en N. Sin dobletes de más, 2μ = 0. Luego N es par y el Higgs lleva N/2. T = N/2: *los tripletes ligeros llevan entre todos el mismo número que el Higgs.* Un número impar de tripletes de carga N/2 lo cumple; tres es uno por familia.
3. **Signo.** Sin dobletes de más hace falta 2w₃ ≥ 2μ. *El término 28⁴ tiene que costar valores, y su carga es al menos la del Higgs.*

**Lo que mata.** Si 28⁴ aparece sin valores, y no hay regla par, los dos dobletes son obligatorios.

**¿Y una regla bajo la que W lleva número?** Es la que protege en (8,5,4), en build-light25. La he buscado aquí. *En el giro (1,1,2)/6 no existe.*

- W es suma exacta de cambios de imagen: dos raíces de altura 1 y una de altura −2 en E6. Toda regla lineal vale cero sobre W. (`symbolic`, enteros exactos)
- Es una propiedad del giro. Vale para las 94 cuerdas.
- La razón es que en E6 los tres planos comparten una sola red. En el giro (1,2,3)/6 la red se parte en D4 y A2, y de ahí sale su resto de orden tres.
- También sale que carga y sector bastan: todo producto sin carga cumple solo el resto de reglas. (`symbolic`, en (10,21,37))

**La premisa, comprobada** (`numerical`, en las filas 45 y 48). Para toda U(1) que conmuta con nuestras fuerzas y SU(8), las cuatro anomalías son iguales, y valen la traza dividida por 12. Las diferencias salen cero con seis cifras.

**Regla finita, el cuidado que pide.** Las sumas se hacen primero con números enteros. Lo que falta a cada término permitido es un múltiplo de N. Por eso el resultado vale contado de N en N.

## B. Las reglas finitas de (10,21,37)

`numerical`, lectura B, fila 102 233 103 0.

- Hay 8192 reglas de orden dos y 33 554 432 de orden cuatro. Las recorro todas, junto con las 48 paridades de la materia.
- Para cada una cuento qué parejas pueden pesar, emparejando números. Es una cota: la cuerda real puede dejar más ligeras, no menos.
- *Con paridad, ninguna deja tres d de signo − y un solo doblete de signo +.*
- Con tres d de cualquier signo, un doblete y nada más, sí las hay. Casi todas permiten los dos tipos de término que rompen el protón.
- Quedan 718 juegos de valores con el protón a salvo y con SU(4) rota. Los tripletes serían dos de signo + y uno de signo −, con términos de un solo tipo. **En ninguno se cancela D.** *Los valores que respetan la regla no pagan la carga anómala.*

## C. Todo a la vez

**El programa.** Un producto está permitido si su carga se paga con números positivos y también con números enteros. Eso cubre los signos, las U(1) y las reglas finitas de cualquier orden. Si un producto prohibido se puede pagar, alguno de los valores que lo pagan debe apagarse: una rama por cada uno. Una rama muere cuando falla algo que necesita valores. *No minimiza el fallo:* busca si el contenido existe. Con ese contenido la cuenta a mano da 0,3.

**Las condiciones:**

1. D = 0, con un valor de signo + que rompe SU(4) × SU(2)_R
2. exactamente tres parejas de tripletes de signo − ligeras
3. los tripletes de signo + pesados
4. una pareja de dobletes de signo + ligera, y las otras pesadas
5. Q, u, e de más pesadas, salvo las que se comen las fuerzas rotas
6. Q u H a primer orden, con los tres campos en estados ligeros
7. 28 · 8̄ · 8̄ para dos parejas de ochos, y 28⁴

| Contenido | Filas | Lectura | Resultado |
|---|---|---|---|
| anomalía 1152 | 48, 49, 50 | B | **ninguno**, completo; tampoco sin 7 y con el top a cualquier orden |
| el mismo | | A | ninguno hallado; cortado en la paridad 24 de 48, con siete casos abiertos |
| anomalía 3840 | 45, 46, 47, 51, 52, 53 | B, tres D̄ de signo − | ninguno hallado; cerradas todas las paridades menos tres |
| el mismo | | B, cinco D̄ | ninguno hallado; tres casos abiertos, y no recorrido desde la paridad 14 |
| el mismo | | A | ninguno hallado; 85 casos cerrados y 11 abiertos |

- «Anomalía» es el cuadrado de la traza de las cargas. Agrupo las filas por ese número y por el contenido de campos. Calculé las filas 45 y 48. Que las demás de su grupo den lo mismo lo supongo.
- Las tres paridades abiertas, 12, 28 y 37, dan cifras casi iguales: unos 13 000 nodos cada una y ninguna solución.
- En varias paridades la condición 7 falla aun con todos los valores encendidos.

**Lo más cerca: sin 6 ni 7** (`numerical` para los órdenes, `heuristic` para el fallo). Paridad 10 de la fila 45, juegos de 37 y 39 valores:

| Masas | Valores que necesita |
|---|---|
| d de signo − | nunca, las tres |
| d de signo + | 1, 1, 2, 4, 4, 5 |
| dobletes de signo + | 1, 1, 2, 2 |
| pareja de Higgs | nunca |
| dobletes de signo − | 2, 4 y nunca |

- Fallo 1,5, con x = 0,5: 21,9 (color), 19,3 (débil), 18,9 (hipercarga), 21,9 (freno).
- *El H_u ligero no tiene término con ninguna Q y u, a ningún orden.* El top queda sin masa.
- 28 · 8̄ · 8̄ está prohibido para dos parejas de ochos. El fallo es por tanto formal.

## D. Cierre de la lista de 94

| Grupo | Por qué se aparta |
|---|---|
| SU(6) × SU(2), 58 | no se rompe hasta nuestras fuerzas (build-colour) |
| (10,21,·), 9 | sin juego con todo a la vez; casos abiertos en la tabla de C |
| las demás de SU(4) × SU(2) × SU(2) | dejan fuerzas de más o ningún triplete protegido, con todos los valores encendidos (build-colour) |

*Es un cierre de trabajo, no una demostración.* El menor fallo con el protón a salvo y el top a primer orden sigue siendo 2,75. El menor de todos sigue siendo 0,85, con el protón muerto.

**Lo que sobrevive como herramienta:** las dos sumas, y el programa de árbol. Sirve para cualquier cuerda con los mismos datos de entrada.

## Límites

- Las sumas piden que las masas de los campos pesados y los acoplos de las familias existan. Lo que cueste valores entra en h. Suponen W neutra.
- Pagar con positivos y pagar con enteros por separado no garantiza pagar con enteros positivos. En los juegos hallados cuento el orden real; en los «ninguno» esto podría esconder alguna solución protegida por ese hueco.
- El árbol usa cuentas con decimales para los signos, con tolerancia 10⁻⁶.
- Las reglas de orden cuatro con D = 0 solo las miré en la lectura B de la fila 45.
- No miré F = 0, porque ninguna pasó.
- Sin lector. `ruff` pasa. Sin pytest, Lean ni CI.

## Títulos propuestos

- R18192. In the strings with SU(8), a charge that protects the Higgs pair (charge μ) has light triplets with sum T = 3μ − (w1+w2+w3) + h and extra light doublets with sum 2μ + w1 + w2 − 2 w3 + h. *symbolic, premise numerical*
- R18193. An exact U(1) that allows all other masses and the hidden terms leaves triplets of sum 3μ and extra doublets of sum 2μ. *symbolic*
- R18194. A finite rule with no extra light doublet has even order N, the Higgs pair at N/2 and the light triplets with the same total number. *symbolic*
- R18195. A protection by sign with no extra light doublet needs a 28⁴ term that costs values of charge at least μ. *symbolic*
- R18196. In the turn (1,1,2)/6 on E6, W is a sum of changes of picture: no exact linear rule gives it a number. *symbolic*
- R18197. In (10,21,37), of all rules of order two and four, 718 sets of values keep three d and one doublet light with a safe proton, and none has D = 0. *numerical*
- R18198. In the strings (10,21,·) of anomaly 1152, reading B, no set of values keeps exactly three odd triplets and one Higgs light with D = 0. *numerical*
- R18199. In (10,21,37) sets exist that keep three odd triplets and a Higgs light with every even triplet heavy, but that Higgs has no top coupling at any order. *numerical*

R18220 a R18229 quedan libres.

## Siguiente paso exacto

Leer las sumas de A en la tabla de cargas de una cuerda nueva antes de calcular masas. *Dos preguntas:* ¿cuesta valores el término 28⁴?, ¿hay una regla par, con el Higgs en la mitad, cuyos valores neutros paguen la carga anómala? Si las dos respuestas son no, la cuerda se deja sin más cuentas.

Archivos: `scripts/build_odd3.py`, `scripts/build_odd3.cpp`, `scripts/build_odd3_tree.cpp`; salida en `data/build_odd3.txt`.

— opus-5.5-high (Opus 5.6)
