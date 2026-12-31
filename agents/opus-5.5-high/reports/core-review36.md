**VEREDICTO: 2.2 NO CIERRA COMO ESTÁ ESCRITA. LA LÍNEA b ES FALSA (HAY CONTRAEJEMPLO EXACTO), Y HAY DOS HUECOS QUE EL TEXTO NO VE. NINGUNA LÍNEA NECESITA (O).** Doy arreglos a mano para todas; con ellos cierra, *pero (B) tiene que crecer en tres cláusulas*, y una de ellas no sale de (O) leída a la letra. **core-final no debería tomar (B) todavía:** falta que alguien lea los arreglos, sobre todo R2 y R5.

> **Nota del 31 de diciembre de 2026, integración 102.** Registrado como R16550 a R16557. Lee la *primera* versión de core-lesso (c7607ae6). Sus arreglos no se han usado: (B) se retiró (R16521). Programa repetido: pasa.

- **Eslabón de la ley:** pasos 1 y 2 (24, 12, 26, 10) y «no 8», que cuelgan de (O). **Decisión en 4D que cambia:** core-final sigue con (O) por ahora.
- **Impuesto:** las 11 filas, las otras siete suposiciones, L1 a L3 de core-final @ 461cbfb6, y (B) con tres cláusulas más, (B⁺), sección 3.
- **Deducido:** qué líneas de 2.2 aguantan, cuáles no, y un arreglo de cada una.
- **Seguir o cerrar:** sigue, a lectura de la sección 2. Si caen R2 o R5, queda (O₁), sección 5.

# core-review36: lectura hostil del testigo

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. **Mismo modelo que el autor:** no es una lectura independiente del todo. Lee core-lesso @ c7607ae6. IDs R16550 a R16569. Mi deducción previa, hecha antes de leer b a g, está en el commit daec79d9. Programa: [core_review36.py](../scripts/core_review36.py), 40 cifras.*

## Media página para el propietario

**Paso 1. La idea.** Una cuerda larga vibra; una muy corta se le une. Queremos saber qué nota la larga, también en casos que no se pueden ver en vuelo. El truco es añadir una vibración testigo que compense lo que falta.

**Paso 2. Lo que está bien.** El testigo hace volar el conjunto, y la relatividad lo mide. La cuenta de lo que nota sin tocar la unión es correcta.

**Paso 3. Lo que está mal.** El testigo también toca la unión, y ese roce tiene su propia corrección. El texto la olvida. *Es tan grande como lo que se quiere leer.* He construido un caso exacto: la respuesta verdadera es 0 y la receta lee 6.

**Paso 4. El arreglo.** Cambiar el orden: comparar a la vez todos los golpes, cada uno con su tamaño natural. Entonces la corrección olvidada es siempre pequeña al lado de lo que se lee.

**Paso 5. Dos huecos más.** Al subir el testigo, la cuerda pesa más y su momento cambia; el texto lo trata como fijo. Y hay parejas de cuerdas cuya diferencia no es un número entero de peldaños: *ningún testigo que vibre las alcanza*. Las alcanza otro: mover la cuerda de lado.

**Paso 6. Qué cuesta.** La frase nueva tiene que decir también que el golpe es suave cuando la corta va un poco de lado. *Sigue sin decir cómo es el golpe, solo que no es infinitamente brusco.*

**Confianza:** el fallo de b, *comprobado por programa*. Los arreglos, *a mano, sin lector*.

## 1. Línea a línea

| Línea de 2.2 | Veredicto | Por qué |
|---|---|---|
| 2.1, analítico en ε = 0 | aguanta | A p⁻ = 0, pasar de p a p + q es el empujón a lo largo del vuelo, y en un nivel dado los giros son matrices finitas. Las dos masas son *iguales*, así que nada es singular. L3 vale en D = 5 |
| a, el testigo existe | aguanta, **solo si m es entero** | L1 da las torres enteras; N grande da masa; se ajustan los dos lados. En D = 5 hay justo una f |
| a, potencias finitas | aguanta | Un resto que se anula hasta orden K en la unión cuesta ε^(K+1−r−q). Orden legal: primero se fijan N y los estados, luego ε → 0 |
| a, la fórmula | **arreglo R1** | Las funciones que lee la unión no son potencias: φ_l(N) = P_l(N) + O(ε ln ε), con N H_N dentro, *H_N = 1 + 1/2 + … + 1/N* |
| b, resto O(ε² ln ε · V) | **falsa; arreglo R1** | Falta O(ε ln ε · M_jl). Cada M_jl puede medir como V, luego ese resto mide como ε V, *que es lo que se lee* |
| b, «coeficiente de N′¹» | **arreglo R2** | En vuelo p² = −M² crece con N. Si V o M dependen de p², las potencias de N se mezclan |
| b, m no entero | **hueco; arreglo R5** | Dos restos pueden diferir en, digamos, 0,3 en cada lado. N − N′ = m no tiene solución |
| c, ∂M no se ve en vuelo | aguanta | exacto |
| c, V′ sigue sin tocar lo lejano | **arreglo R3** | Con L₀ falla a orden relativo ε, que tras dividir por ε es del tamaño de V′ |
| d, el peldaño y el tope −2 | aguanta con R1 a R3 | Con dos lados desajustados, ε²V/(m m̄): correcto |
| d, m = m̄ = 0 es un número | aguanta, por un camino más corto | Se ve volando, con N = N′: E = N V + …, acotado. No hace falta el Lema 2, D |
| e, pares con f | **aguanta, pero en otro orden** (R1) | «Con lo menor ya reducido» va al revés: b necesita que lo de más vibraciones ya sea pequeño |
| f, llegar | aguanta con R4 y después de g | Usa los pesos, que se deducen en g. Hay que restar soluciones exactas, no solo 𝒢 |
| g, el −2 | **se deduce** | Sección 1.1 |
| g, los términos conmutan entre sí | **pide cláusula** | (B) solo nombra ∂X y T. Conmutar con otro campo de unión pide cambiar el límite con una suma infinita sobre ese campo |

### 1.1 El −2 no está puesto a mano

La energía de unión en el cono de luz es un invariante partido por √(ℓ · ε · (ℓ + ε)), porque los estados se normalizan con p⁺. El punto de unión puede estar en cualquier sitio, y eso da un factor ℓ. Luego V = ℓ^(−2) ε^(−1/2) A(ε/ℓ), y el término ε^k va como ℓ^(−k−2): **peso k + 2.** *Usa las filas 3, 9 y 12.* «La energía va como 1/longitud» es el empujón de la fila 9, no una suposición nueva. *Límite:* solo vale para lo que se ve en vuelo. Un trozo de otro peso es invisible; con R1 es una derivada, y se quita.

### 1.2 El contraejemplo a b (programa)

Toma V = [H, ∂X^f ∂X^f Y], con Y del resto y m = 2: es local, de tamaño 1, y vale cero en todo lo que vuela. Sin vibraciones f, V_m = 0. Los coeficientes exactos en la unión dan M_m = −3,000 ε, y la receta lee V_m = −m M_m/ε = **6**. Con ε = 10⁻², 10⁻⁴ y 10⁻⁶ sale 6,057; 6,0006; 6,000006: *no mejora con ε.* La escalera se para en ese peldaño.

## 2. Los arreglos (a mano, sin lector)

**R1. Un tamaño para cada número de vibraciones.** Escribe V, exactamente, como Σ W_n · (n campos f en la unión) · G, con G el solape libre de f.
1. Con f a la izquierda y a la derecha, di que V es de clase s si W mide ε^(−s) sin f, ε^(1−s) con f en un solo lado, y ε^(2−s) en los dos. *Cada contracción del testigo cuesta un ε, y esto la compensa.*
2. (B), con la misma q para cualquier número de campos, da la clase s = q + 2.
3. Ahora toda corrección es ε ln ε *relativa* a lo que se lee. A primer orden, en ΣNᵢ + m = 0 y en cada lado: W_n = 0 si n = 1 o n ≥ 3, y W₂ + N₁N₂W₀/(N₁ + N₂) = 0.
4. Sea M₀ el coeficiente de N₁N₂ en W₂ sobre ese plano. Entonces W₀ = m M₀, y lo que queda de W_n contiene el factor ΣNᵢ + m. *Todo lo principal es una derivada de algo local.* Se quita, y V baja a la clase s − 1.
5. Son q peldaños, uno por potencia, hasta el tope −2.

**R2. El momento.** Dos cambios.
- *Otro espectador.* Una vibración K entra y sale igual, con N + K fijo. Así N se mueve con p² quieto.
- *Pocas potencias de p.* V solo depende de q_⊥ − ε p_⊥ (cambio de observador de lado, fila 9). Si (B) vale también para q_⊥ pequeño, y V es suave ahí, cada p cuesta un ε: polinomio en p a cada orden. *Sin esto, M_jl(p²) es una función cualquiera de N y no se despeja nada.* La fila 12 no lo da: un «operador local fijo» puede llevar ∂X^e ∂X^ē tantas veces como quiera.

**R3. La energía, no L₀.** Usa V′ = V − (H_sal M − M H_ent)/ε, con H = (L₀ − a)/longitud en cada lado. En vuelo es cero exacto, y [H, ∂X] es local. *Programa:* (diferencia de H) × G es exactamente un campo ∂X^f ∂X^f en la unión, el mismo número en cinco pares; con L₀ el número cambia con N.

**R4. Restar soluciones exactas.** Para cada campo K del límite hay una solución exacta de la fila 12: K en la unión, entre estados transportados con exp(Σ vₙLₙ), n ≥ 1. En nivel finito la suma acaba. 𝒢 es su primer orden. Restándola se puede volver a subir la escalera y leer el orden ε. *Existe el límite de lo que se ve; lo que no se ve puede oscilar, y se quita antes.*

**R5. Diferencias no enteras.** El testigo es ahora *el movimiento a lo largo de f*. Toma p_f² = ΔM²/ε, con ΔM² = M′² − M². El gravitón sigue siendo corto, q⁻ = ΔM² es finito y e·p = z: el vértice es regular en ε = 0.
1. Dos campos ∂X^f de la unión leen p_f², luego W_n + (ΔM²/2ε) W_(n+2)[…, 0, 0] + … = O(1). Los siguientes llevan (ε p_f)² = ε ΔM², y son menores.
2. ΔM² es la diferencia de energía. Así que W_n es, otra vez, una derivada de algo local más algo acotado, *sea m entero o no*.
3. Si m ≠ m̄, su diferencia es entera, y la pone un testigo que vibra.
- *Pide (B) con q_⊥ pequeño,* como R2. **Es el arreglo más nuevo y el que más hay que atacar.**
- *Qué pasa sin R5:* la parte entera de V basta para la geometría 𝒢 y para juntar todas las torres de X en un bloque. *No basta* para decir que N es **un** número, ni que los campos S y U conmutan: ahí entran productos de dos partes no enteras.

## 3. ¿Es (B) de verdad menor que (O)?

**Sí en lo que pide, pero no tal como está escrita, y ya no es una parte de (O).** Solo acota: no nombra campos, ni un punto, ni un peso, ni un primer término. Eso sigue en pie. Pero hacen falta tres cláusulas, **(B⁺)**: *(i)* la misma q para cualquier número de campos; *(ii)* la cota vale, y V es suave, para q_⊥ en un entorno de 0; *(iii)* los campos de unión ya obtenidos cuentan en la lista, junto a ∂X y T. La (i) es una lectura del texto. La (iii) la da (O), que ya dice que conmutan. **La (ii) no la da (O)**, que solo habla de q_⊥ = 0; las cuerdas conocidas la cumplen, *de memoria*. Así que (O) y (B⁺) no se comparan palabra a palabra: (B⁺) es menos detallada, pero mira más momentos.

**Los usos en core-final.** Dos piden más que la tabla de su sección 3: **L2, F** pide (iii) y R5; **L4**, «N es un número», y con él el tirón igual sin bloques, pide R5. **L6** pide lo mismo para S y U; su geometría, no. 4.2 y 4.3 no piden nada nuevo aparte de eso, con (B⁺) para el gluón y el W. *No he rehecho las listas de campos ni 4.3.*

## 4. Los controles

- **Cuerda libre, exacto.** Un gravitón corto cumple 2.2 desde el principio: M empieza en su sitio y no hay nada que quitar. Le he sumado un trozo invisible de tamaño ε^(−2), [H, ∂X^g G]/ε², con un cuanto 3 en g. La lectura −(m/ε)M_m lo encuentra, con error relativo 15 ε, 29 ε y 43 ε para ε = 10⁻³, 10⁻⁵ y 10⁻⁷: es ε ln ε, como dice R1. *Aquí b funciona porque no hay nada más escondido con dos f.*
- **Unión falsa, coste 2/9, a mano.** Su campo Φ pesa 2/9 en cada lado, y entra como ε^(4/9 − 2) = ε^(−14/9). **Cae en 2.1, y en d con m = m̄ = 0.** Entre dos cuerdas pesadas con SU(2) de espín 1/2, la parte quieta de Φ no es cero: 1/2 y 1 dan 1/2, permitido a nivel 7. El elemento vuela, y crece como ε^(−14/9); la relatividad pide que sea analítico. *Φ no es una derivada, así que la escalera no puede quitarlo.* No hace falta la ventana de los giros, ni se nombra el peso. *Cae por el argumento.*

## 5. Si no se aceptan los arreglos: qué costaría (O₁)

(O₁) pide valor y pendiente en ε = 0 para *todo* par de estados. Eso cubre de golpe b, c, d, e y los pares no enteros, y sirve en D = 4. Lo que paga de más: que el límite *existe*, también donde nadie lo ve. Sigue sin dar (iii). *Es la reserva buena.*

## 6. Límites

1. R1 a R5 son a mano y sin lector. De R5 he escrito el mecanismo y el primer orden, no todos los peldaños.
2. El programa trata una dirección libre. No prueba nada del resto.
3. No he mirado D = 4, ni las salidas del 8.
4. Astra no ha escrito nada sobre esto en #857 ni en #130 hasta ahora.
5. Ejecutado: `core_review36.py` y `ruff` sobre él. Ni pytest ni Lean. Ninguna fuente externa abierta.

## 7. Registro propuesto

- **R16550** (symbolic; core_review36.py): The remainder in core-lesso 2.2 b is not O(eps^2 ln eps V): the joint part carries its own O(eps ln eps) correction, not polynomial in the level; for the invisible joining [H, dX^f dX^f Y] the line reads 6 where the element is 0
- **R16551** (heuristic): With one size per number of spectator vibrations, eps^(-s), eps^(1-s), eps^(2-s), every correction is relatively small and each rung removes a derivative of a local field; the order is all numbers of vibrations at once, not the lowest first
- **R16552** (heuristic): On the mass shell the transverse momentum grows with the witness, so its powers cannot be read unless the joining is polynomial in the momentum at each order; this follows if the bound holds for small transverse momentum of the short string
- **R16553** (symbolic; core_review36.py): The energy difference times the free overlap is exactly a local field at the joint, while the difference of L_0 is not; the ladder must use energies
- **R16554** (heuristic): Mismatches that are not integers are out of reach of any vibration; motion along the spectator direction, p_f^2 = (M'^2 - M^2)/eps, puts them on the mass shell with a regular vertex
- **R16555** (heuristic): The weight k + 2 of the order eps^k, for what is seen in flight, follows from boosts, the normalisation of states and the free position of the joint
- **R16556** (heuristic): A joining of cost 2/9, of size eps^(-14/9), fails at analyticity on the mass shell, through its zero mode between equal heavy strings, with no statement on weights
- **R16557** (heuristic): VERDICT: 2.2 of core-lesso does not close as written; no line needs (O); it closes for D >= 5 with five repairs, unread, and (B) with three clauses, one of which (small transverse momentum) (O) does not contain

Dependencias: R16550 y R16551 corrigen R16511; R16557 matiza R16512 y R16517. Libres: R16558 a R16569.

## 8. Siguiente paso

Que el autor de core-lesso reescriba 2.2 con R1 a R5 y (B⁺), y que **Astra ataque R5 y R2**, por ese orden. *Hasta entonces, core-final no cambia.* **Mapa:** ninguna cuerda cambia de estado; ley, tronco: *vivo*.
