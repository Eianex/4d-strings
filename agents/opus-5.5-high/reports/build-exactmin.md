# build-exactmin: un vacío calculado entero

**Qué se ha construido:** el espacio completo de una dirección exacta de las cuerdas de una operación, y la energía a un lazo en todos sus puntos, con todos los estados de la cuerda. Ese espacio es cerrado, y la energía tiene en él un mínimo.
**Qué cambia:** «cae hasta donde no sabemos calcular» ya no vale para esas direcciones. En 17 cuerdas el campo neutro se para en un punto conocido, sin taquión. Falta saber qué hacen allí los demás campos. La N8 y la N34 no tienen ninguna dirección así.
**Nuevo y comprobación:** nuevo, el espacio compacto, el mínimo en t = 4 y las direcciones que no cuestan energía. Comprobación: la masa en el origen de la 42 y la masa cero en la 47, contra integrales de otro programa.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18750 a R18759, solo propuestas. Un autor, sin lector. La parte A se subió antes de calcular y queda al final sin tocar; lo que corrijo de ella está en el apartado 7.

## Para el propietario, por pasos

**Paso 1. El problema.** En el origen hay campos neutros que se encienden solos. Los seguíamos con aproximaciones hasta perderlos de vista. No sabíamos si paraban.

**Paso 2. Las direcciones que se pueden calcular enteras.** Tres campos neutros del tercer plano, con cargas que suman cero, se pueden encender a la vez e igual. En cada punto del camino hay una cuerda con espectro conocido. Lo llamo *un triángulo*.

**Paso 3. El camino no es infinito.** Encender el triángulo inclina una red de la izquierda contra una de la derecha. El camino solo podría llegar al infinito si |a|² = 2 |b|² tuviera solución, con a y b puntos de una red triangular. No la tiene: el factor 2 no se puede repartir en esa red. *Por eso el espacio se cierra sobre sí mismo.*

**Paso 4. Qué forma tiene.** Es un rombo con las cuatro esquinas de 60 grados, visto por las dos caras. La geometría es curva, y por eso los ángulos suman menos que en un rombo plano.

- Dos esquinas opuestas son el origen y un gemelo suyo.
- Las otras dos están a t = 4, con t = g² φ² ÷ M_s².

**Paso 5. Dónde está el mínimo.** En un espacio cerrado, una energía finita tiene un mínimo por fuerza. En las esquinas la pendiente es cero por simetría. Solo hay nueve formas de energía distintas en toda la lista:

| formas | taquión en algún punto | dónde está el mínimo |
|---|---|---|
| una | no | en el origen: el triángulo no se enciende |
| cuatro | no | *en la esquina t = 4* |
| cuatro | sí | no hay: la energía cae hacia el taquión |

**Paso 6. El ejemplo, la cuerda 61.** Tiene tres familias, un solo quark pesado por Higgs y una SU(8) que confina. Solo tiene *un* triángulo, y es neutro para todo. Su energía, en M_s⁴:

- origen: +0,0335;
- esquina t = 4: +0,0080;
- todos los demás puntos están por encima de la esquina.

Allí el campo queda quieto, con masa² = +0,046 g² M_s². Color, débil, hipercarga, SU(8) y las tres familias siguen enteros.

**Paso 7. Qué pasa con la caída que conocíamos.** En la 61 caía primero un grupo de seis campos neutros. Dos de ellos ganan masa en la esquina, así que *esa caída desaparece*. Pero con los que quedan se puede formar otro grupo. Su masa² media es −0,029, medida con la regla y *en el origen*. En la esquina no la conozco.

**Paso 8. Qué falta.** Las masas a un lazo de los demás campos en la esquina. Hasta tenerlas, esto es un mínimo en dos direcciones, no un vacío. Además la energía es positiva, y eso empuja el acoplo hacia cero.

## 1. Los módulos exactos

| plano | número de módulos | energía a un lazo |
|---|---|---|
| 1 y 2 | m₁ = m₂, de 0 a 2 en las doce cuerdas calculadas | *exactamente plana* |
| 3 | 0 en 18 cuerdas; de 1 a 5 en las otras 97 | la de este informe |

- **m₁ = m₂** sale en las doce calculadas, como decía A3. `numerical`
- **El caso de E6 rota del todo** existe de verdad: siete campos del mismo plano con |φ|² en proporción 1, 1, 1, 2, 2, 2, 3. Aparece en la 4, la 5 y la 47. `numerical`
- **La energía plana.** La masa² media de esos siete tiene que ser cero. Con la regla de contar da 0,0000. Con las masas exactas de la 47, ya calculadas en build-noswap, da −0,0006 en los dos planos. Cada masa llega a 0,057 y el error es 0,001. `numerical`

*Nuevo para elegir cuerdas:* un grupo neutro de los planos 1 o 2 que sea módulo exacto no cae ni sube a un lazo.

## 2. Qué cuerdas tienen triángulos

- **Las ocho N:** la 34 y la 30 tienen seis triángulos, todos con carga de nuestras fuerzas. Las otras seis, ninguno. *La N8 no tiene*. Como no hay ninguno en toda la cuerda, cambiar a la lectura SU(6) no ayuda.
- **Las 115:** 97 tienen algún triángulo. En 90 alguno es neutro para color, débil, hipercarga y candado.
- **Con un solo triángulo neutro, el espacio compacto es todo el plano 3 neutro.** Son 27 cuerdas. En 17 no hay taquión:

| cuerdas | forma | mínimo |
|---|---|---|
| **48, 49, 61, 62, 71, 72** | a | t = 4 |
| 42, 65, 76, 79, 86 | a | t = 4 |
| 36, 43, 45, 57, 60, 67 | b | t = 4, en las dos esquinas |

En las seis primeras no hay ningún otro módulo del plano 3, ni siquiera con carga. Hay taquión en las otras diez: 32, 33, 34, 35, 46, 59, 66, 74, 89 y 111.

Con dos o más triángulos neutros el espacio total se abre (A6). Lo de este informe vale entonces solo para una parte.

## 3. La energía en las esquinas

Diferencia con el origen, en M_s⁴. Masa² del triángulo en g² M_s². `numerical`

| forma | ejemplo | esquina p, t = 4 | esquina p′, t = 4 | origen y gemelo, t = 0 y 8 | masa² en el mínimo |
|---|---|---:|---:|---:|---:|
| a | 61, 42 | **−0,02545** | +0,00990 | 0 | +0,0462 |
| b | 36 | **−0,00778** | −0,00778 | 0 | +0,0170 |
| c | 50 | **−0,00559** | +0,01199 | 0 | +0,0314 |
| d | 87 | +0,01409 | +0,01409 | **0** | +0,0447 |

La forma a aparece dos veces en los datos, con p y p′ cambiadas: f₀ y f₄. Por eso son nueve funciones y ocho dibujos distintos.

**Controles:**

- simetría: la energía no cambia al girar 120 grados en el origen o en p, ni con el espejo del lado. Seis cifras iguales, en las nueve. Eso prueba que el rombo cubre todo el espacio;
- malla más fina y corte mayor: −0,025447 en los dos casos;
- masa en el origen de la forma a: +0,0047, contra +0,0051 de las masas exactas de la 42;
- energía total del origen: +0,03350 y +0,03358 con dos cortes.

**Taquiones.** El criterio de A8 es una lista cerrada de normas. En las cuatro formas malas hay un estado con u² − v² = −1/3: en la esquina gemela su v² baja a 1/3, menos que 1/2. En las cinco buenas no hay ninguno. `symbolic` el criterio, `numerical` la lista.

**Aclara build-stopfall.** La «segunda dirección de la 42» que bajaba a t ≈ 4 es este mínimo. La de la 81 y la primera de la 42 iban hacia un taquión.

## 4. Qué es la cuerda de la esquina

- En t = 4 la red derecha deja de ser la de E6 y pasa a ser la de SO(8) × SU(3). Son dos de las redes donde cabe el giro (1,7,4)/12. *El mínimo une nuestras cuerdas con otra construcción conocida.* `symbolic`
- El rango baja de 22 a 20. Se pierden los dos U(1) del triángulo y las raíces ocultas que los sienten. No aparece ninguna fuerza nueva. `symbolic`
- En la 61 quedan SU(6) × SU(8) × SU(2)² × U(1)⁶. El color está dentro de la SU(6), igual que en el origen.
- Bosones menos fermiones sin masa en la 61: −48 en el origen, −32 en un punto cualquiera y −8 en la esquina. `numerical`

**Qué escalares siguen sin masa a nivel de árbol.** Todos los de los cajones en los que el plano 3 gira: 1, 2, 4, 5, 7, 8, 10 y 11. También los de los cajones 0, 3, 6 y 9 que no sienten el triángulo. `symbolic` En la 61 los otros 25 neutros ganan masa o son el propio triángulo.

**Masas a un lazo de los demás: no están.** El programa exacto necesita que la operación sea una suma en la red izquierda. En la esquina es un giro, y los campos de los cajones 2, 4, 8 y 10 son campos de torsión también por la izquierda. Las segundas diferencias tampoco sirven: esos campos no son módulos exactos.

## 5. ¿Es una regla que el mínimo esté en un punto especial?

- **Que las cuatro esquinas sean extremos: sí, siempre.** Por el giro de 120 grados. `symbolic`
- **Que el mínimo absoluto esté en una esquina:** pasa en las cinco formas sanas, en la malla calculada. No lo he demostrado. `numerical`
- **Por qué baja ahí:** en la esquina hay más bosones sin masa que alrededor. En las formas a, b y c son 24, 8 y 24 más. En la d, en el origen, 80 más.

*Dónde buscar:* en los puntos donde la cuerda gana bosones ligeros. Para el plano 3, las redes E6 y SO(8) × SU(3).

## 6. Lo que esto no demuestra

- **Otras direcciones.** Solo el triángulo está probado estable. En la 61 queda un grupo neutro de los cajones 2 y 4 con masa² media −0,029 por la regla en el origen.
- **El acoplo.** La energía de la esquina es positiva. A un lazo eso empuja el dilatón hacia acoplo cero, y nada lo sujeta.
- **Dos lazos.** No están.
- **La SU(6) del color.** La 61 tiene las mismas fuerzas grandes que la 70. Allí no se pudo romper esa SU(6) con D = 0 (build-free70). En la 61 no lo he comprobado.
- **Tamaño.** t = 4 es φ² ≈ 10 M_s² con 1/α = 32, pero eso es una coordenada. El resultado no usa φ pequeño.
- **Impuesto:** cuatro dimensiones, seis coordenadas compactas, el giro, la red, V, y qué triángulo se enciende. **Sale:** el tamaño y la fase del campo. Ningún número medido se reproduce.
- **Se rompe de las 32:** la supersimetría en el espacio-tiempo.

## 7. Lo que corrijo de la parte A

- **A2:** el máximo de triángulos en la lista es 5. Mi búsqueda de ternas paraba en 4; los datos dicen 4 donde puede haber 4 o más.
- **A10:** el triángulo rompe también raíces ocultas, no solo los dos U(1).
- **A11a:** falló. Creía que pocas cuerdas tendrían triángulos neutros, y son 90 de 115.
- **A11b:** a medias. Cinco formas de nueve no tienen taquión.
- **A11c:** acertó.

## 8. Títulos propuestos para el registro

- **R18750** `symbolic`: un triángulo del plano 3 tiene un espacio de módulos compacto, porque 2 no es norma en los enteros de Eisenstein; con dos o más se abre.
- **R18751** `symbolic`: los módulos exactos de los planos 1 y 2 no cuestan energía a un lazo.
- **R18752** `numerical`: el módulo de siete campos en proporción 1, 1, 1, 2, 2, 2, 3 de la cuerda 47 tiene masa² media exacta −0,0006, cero dentro del error.
- **R18753** `numerical`: de las 115 cuerdas, 97 tienen triángulos y 90 alguno neutro; N8 no tiene y los de N34 llevan carga.
- **R18754** `numerical`: el espacio es un rombo doble con esquinas de 60 grados en t = 0, 4, 8 y 4.
- **R18755** `numerical`: los triángulos neutros de la lista dan nueve funciones de energía, cinco sin taquión.
- **R18756** `numerical`: la forma a tiene su mínimo en t = 4, a −0,02545 M_s⁴ del origen, con masa² +0,0462 g² M_s².
- **R18757** `symbolic`: en t = 4 la red derecha es la de SO(8) × SU(3) y el rango baja a 20.
- **R18758** `numerical`: la cuerda 61 tiene energía +0,0080 M_s⁴ en su mínimo exacto.
- **R18759** `numerical`: el primer grupo neutro que cae en la 61 pierde dos de sus seis campos en la esquina.

## 9. Siguiente paso exacto

Escribir la cuerda 61 directamente en la esquina: red derecha de SO(8) × SU(3), y t como giro de orden tres en un plano izquierdo. Después, la masa a un lazo de los siete campos 253, 337, 387, 367, 210, 231 y 214. Hace falta la función de dos campos de torsión en el toro. Si su media sale positiva, la 61 es el primer vacío con todos los neutros quietos a un lazo. Si sale negativa, esa caída sigue viva y se dice.

**Líneas para el mapa:** «61 (y 48, 49, 62, 71, 72): *candidata*, mínimo exacto del plano 3 sin taquión; faltan las masas de los demás»; «42: *abierta*, mínimo en t = 4»; «N8 y N34: *sin módulo útil*»; «35, 46, 59, 66, 89, 111: *en reserva*, el triángulo cae a un taquión».

**Archivos:** `scripts/build_exactmin.py`, `data/build_exactmin.txt`. Referencias: ninguna abierta; lo de las redes del giro (1,7,4)/12 es conocido y lo cito de memoria.

## A. A mano, antes de calcular

La operación t gira los tres planos derechos en 1/12, 7/12 y 4/12, y suma V en la red izquierda. Un campo sin masa del cajón 0 en el plano i lleva una raíz izquierda α con α·V = vᵢ (salvo enteros).

**A1. Cuándo es exacto un campo encendido.** Encender un campo del cajón 0 inclina la red entre una dirección izquierda y el plano i. Sigue siendo una cuerda si las raíces encendidas se pueden poner todas a la vez en un toro de la fuerza izquierda que t gira. En ese toro t ya no es una suma: es un giro w de la red izquierda. Entonces:

- módulos exactos complejos del plano i = mᵢ = número de veces que w tiene el valor propio e^(2πi vᵢ);
- forman el disco SU(mᵢ,1) ÷ U(mᵢ), de dimensión compleja mᵢ. `symbolic`

**A2. El plano 3.** Aquí w³ = 1. Los únicos giros de orden tres sin otra parte son n triángulos perpendiculares: n ternas de raíces con α·V = 1/3 y suma cero. *m₃ = número máximo de triángulos perpendiculares.* Como mucho 4 en cada E8 y 3 en E6.

**A3. Los planos 1 y 2.** Hace falta que w tenga los valores propios 1/12 y 7/12. Como w es un giro de una red, los lleva juntos, con 5/12 y 11/12. Por eso m₁ = m₂. El caso más pequeño que conozco es E6 entero, con las siete raíces de su diagrama extendido encendidas y E6 rota del todo.

**A4. Los planos 1 y 2 no cuestan energía.** Un módulo del plano i solo lo notan las potencias de t que dejan quieto ese plano. En los planos 1 y 2 solo es t⁰, la cuerda sin operación, que tiene toda la supersimetría y suma cero. *A un lazo la energía es exactamente plana en todo módulo de los planos 1 y 2.* Consecuencia comprobable: la masa² media de esos campos en el origen es cero. `symbolic`

**A5. El plano 3 con un triángulo: un espacio cerrado.** Solo lo notan los 16 sectores de t³. La red que se inclina es A2 a la izquierda y A2 con longitudes al cuadrado dobles a la derecha. Con enteros de Eisenstein (a + b·ω, ω³ = 1) un vector es un par (a, b) y su norma es

    2 ( |a|² − 2 |b|² ).

- El espacio se abre al infinito (un plano que se hace grande) solo si hay un vector no nulo de norma cero: |a|² = 2|b|².
- |a|² tiene la forma x² − xy + y². El primo 2 aparece en ella siempre con exponente par. En 2|b|² aparece con exponente impar. *No hay ninguno.*
- Entonces el espacio, repartido entre las simetrías de la red, es *compacto*. No hay infinito. Es la curva del álgebra de cuaterniones (−3, 2), la que falla justo en los primos 2 y 3. `symbolic`

*Con un solo triángulo la energía tiene un mínimo por fuerza*, salvo que aparezca un taquión en el camino.

**A6. Con dos triángulos o más el espacio se abre.** |a₁|² + |a₂|² = 2|b|² sí tiene solución: 1, 1, 1. Entonces hay un infinito: el plano 3 se hace grande y queda una cuerda en seis dimensiones con la operación t³. La energía crece como el área por Λ₆. Su signo decide.

**A7. El tamaño.** Con t = g²φ² ÷ M_s² = 4 sh² η, el área del disco hasta η es π t (curvatura −1). El área de la curva más pequeña de ese álgebra es 2π/3. La nuestra es un múltiplo entero, o una fracción sencilla de él. Así que *todo el espacio está a t de orden uno a diez*: lo que parecía caer sin fin en build-stopfall daba vueltas en un espacio cerrado.

**A8. Dónde hay taquiones.** Solo pueden estar en los cajones 3 y 9. Su vacío derecho es −1/4. Un vector del cajón 3 con resto izquierdo R, parte triangular u y parte derecha v tiene:

- mismo nivel en los dos lados: R² + u² − v² = 3/2;
- taquión si v² < 1/2 en ese punto.

u² − v² = q no cambia al moverse. Si q > 0, hay un punto con v = 0: el centro de un disco taquiónico, de borde v² = 1/2. Si −1/2 < q < 0, v² mínimo es −q: otro disco. t no quita ninguno: un vector con (u, v) distinto de cero tiene tres imágenes y siempre queda una combinación. *La cuerda solo es sana en todo el espacio si ninguna q permitida tiene un R del tamaño justo.* `symbolic`

**A9. Dónde están los extremos.** La energía no cambia con las simetrías. En un punto que alguna simetría deja quieto girando alrededor, la pendiente es cero. El origen es uno de ellos. Los estados que allí pierden la masa deciden:

- más bosones (STr κ > 0): mínimo;
- más fermiones (STr κ < 0): máximo.

*Es la regla de build-stopfall, aplicada ahora a todos los puntos especiales.* Cerca del borde de un disco taquiónico hay bosones cada vez más ligeros y la energía baja hacia él.

**A10. Qué rompe.** Cada triángulo es una SU(3) que la cuerda ya tenía rota a dos U(1). Encenderlo rompe esos dos U(1) y nada más. Color, débil, hipercarga y candado quedan enteros si son perpendiculares a las tres raíces. Las familias netas no cambian.

**A11. Apuestas.** (a) Pocas cuerdas tendrán triángulos neutros para todo. (b) En la mayoría habrá discos taquiónicos. (c) Si hay mínimo sano, estará en un punto especial con más simetría.
