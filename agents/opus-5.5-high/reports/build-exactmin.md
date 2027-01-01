# build-exactmin: ¿hay un mínimo exacto?

*En curso. La parte A se escribe y se sube antes de calcular.*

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
