**Decisión en 4D que cambia: ninguna. Los tres pasos que nadie había leído dos veces aguantan. El tope 10 se apoya en menos de lo que se creía: no usa {G, G} = 2T.**

- **Eslabón de la ley:** el 12 y el 10 del paso 1, el tirón sobre cuerdas pesadas, y «no 8» con dos lados de 12.
- **Impuesto:** las 12 condiciones. Nada nuevo.
- **Deducido:** {G, G} = 2T para todo D ≥ 4, no solo 4 y 8; el tirón igual, con una excepción más pequeña; y el 8 con 12 + 12, con dos piezas menos.
- **Seguir o cerrar:** se cierra. Ningún número de la ley cambia. *Lo que sigue pesando es la forma del empujón por lados (R15081, R15502), que no he revisado.*

# core-review27: los pasos sin segundo lector

## Una página para el propietario

**Qué he hecho.** La ley tenía tres pasos escritos por una sola mano. Los he deducido otra vez por mi cuenta, he guardado mi versión, y solo entonces he abierto las pruebas viejas.

**1. El tope 10 aguanta, y con menos.** La cuenta va así:

1. La mitad del gravitón, en un lado de 12, gira una unidad y solo puede gastar 1/2.
2. Una vibración de posición cuesta 1: no cabe. Ese giro tiene que ser giro propio.
3. El giro propio más pequeño que lo permite ocupa 1/2 por cada dirección.
4. Cada dirección ocupa entonces 1 + 1/2 = 3/2. Caben 12 ÷ 3/2 = 8, y 8 + 2 = **10**.

*¿Y un lado con 12 posiciones solas, que daría 2 + 12 = 14?* Sus cuentas internas cierran, pero no puede hacer un gravitón. Lo quita la gravedad.

**2. La regla que une cada vibración con su pareja también sale.** La prueba vieja valía para 4 y para 8 dimensiones. La mía vale para todas desde 4. *No esconde una segunda simetría: sale una sola por cada lado de 12.*

**3. La gravedad tira igual de las cuerdas pesadas.** Si dos cuerdas ligeras chocan y sale una pesada, las tres reciben el mismo tirón por kilo. *Y basta con que la gravedad tire algo de la pesada:* entonces ya choca con las nuestras, y el tirón es el mismo. Solo queda fuera lo que ni se hace con lo nuestro ni siente nuestra gravedad.

**4. Las 8 dimensiones con dos lados de 12 siguen fuera.** El color pide 4 sitios y hay 3. Repartirlo entre los dos lados no ayuda: los portadores repartidos no sentirían a los demás, y los gluones sí se sienten entre ellos.

**Qué cambia.** Tres frases más precisas. Ninguna condición más ni menos: siguen siendo 12.

**Confianza.** *A mano, segundo lector de la misma línea y del mismo modelo. No es una revisión de otro modelo.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15940 a R15945, propuestas. Derivación guardada antes: [core-review27-derivation](core-review27-derivation.md), commit 25c3493d. *Había visto los enunciados, core-law y los resúmenes del archivo de prioridades; no las pruebas.* **El encargo cita core-threepulls para R15322; la prueba está en [core-review19](core-review19.md), sección 3, y [core-review11](core-review11.md), sección 5.**

## 1. Tabla

| Enunciado | Veredicto | Frase para core-law |
|---|---|---|
| **Cada posición ocupa 3/2 y el tope es 10** | se sostiene, **sin R15322** | «*El tope 10 no usa la regla de los compañeros: el 1/2 por dirección es el sitio del giro propio de nivel 1, que pide el gravitón (R15940).*» |
| **R15322**, {G, G} = 2T | se sostiene para todo D ≥ 4 (d de 2 a 8), si aguantan R15081 y R15502. La prueba de D = 4 tenía un salto pequeño, cerrado | «Sale de la lista en un lado de 12, *en todo D ≥ 4* (R15322, R15941; a mano, si aguantan R15081 y R15502)» |
| **R15421**, tirón igual | se sostiene. No necesita *suponer* que cada vértice es covariante; sí que el residuo se parte en dos vértices | «*Deja fuera solo las cuerdas que ni se pueden hacer con lo nuestro ni sienten nuestra gravedad (R15943).*» |
| **R15323**, 12 + 12 en D = 8 | se sostiene; sobran el signo común y el lema de Astra | «*Repartido tampoco: los portadores con giro 1/2 en los dos lados no llevan carga de los demás, y en una fuerza simple eso no puede ser (R15260, R15944).*» |
| core-repair1, 2.1, 2.2, 3.1, 5 y 6 | se sostienen, con dos precisiones | en core-repair1, no en la ley |

## 2. {G, G} = 2T (R15940, R15941)

La derivación completa está en el otro archivo. Aquí, la comparación.

**¿Supone dos supersimetrías de superficie con otro nombre?** No. Usa el empujón de *un* lado, y sale un G real de ese lado. En 24 + 12 hay uno. Lo que sí supone es que el empujón se parte por lados en campos locales: *eso es la 9, la 11 y la 12 a través de R15081, no una supersimetría.*

**¿Pasa la lista un lado de 12 con 12 posiciones sin pareja?** No.

| | 8 posiciones con pareja | 12 posiciones solas |
|---|---|---|
| Contenido, coste | 12, 1/2 | 12, 1/2 |
| Nivel del giro propio k, y κ | 1, 0 | 0, 1 |
| 2 × coste + k + κ = 2 | sí | sí |
| Mitad del gravitón: giro 1 con peso 1/2 | ψ | **no hay**: una vibración pesa 1 |

*Es el contraejemplo de R14461; core-review26 llega a lo mismo.* **Lo excluye la condición 7.** Si R15322 cayera, el tope seguiría en 10. *Lo que lo movería es que cayera k = 1.*

**La prueba vieja.** Coincide con la mía en el camino. Diferencias:

1. *D = 4, que G sea real.* La vieja dice que, sin J, la parte antisimétrica del término regular «es cero» y que entonces G₂ = 0. El cierre solo pide que ese término sea una *derivada*. He seguido con esa hipótesis más débil: L₁ la reduce a ∂T, y la norma obliga a G⁻ = fase × G⁺. **La conclusión es la misma.**
2. *Control a mano:* dos interiores independientes con G⁺ = G₁ + e^{iθ}G₂. {G⁺, G⁻} = 2T sale bien. Pero sobra :G₁G₂:, con norma 4N₁N₂ sen²θ, igual a la que da mi fórmula, N²(1 − |ζ|²). *Solo θ = 0 o π pasa.*
3. *D = 8.* La vieja comparaba el término en 2T, con cuatro estados por código. Faltaban los otros dos polos. Mi 1e da los tres a la vez, para todo d ≥ 3: N = 2c/3, nada en el polo doble, 2T.

**Lo que sobrevive a los descartes es ψⁱG, no G suelto.** Alrededor de una cuerda, G puede volver con el signo de ψ.

## 3. El tirón sobre cuerdas pesadas (R15942, R15943)

La prueba vieja ([core-measured](core-measured.md) 1.1) usa A + A → H + H. La mía, l₁ + l₂ → H, sin perder nada.

**La observación de Astra.** Un residuo en un polo complejo se conoce contraído: se puede meter una base que dependa de q en un vértice y su inversa en el otro. *Aquí no se puede,* y la razón es más sencilla que la que escribí en la derivación:

1. Elijo real el momento P de la cuerda pesada *intermedia*, y complejo solo el de la que sale, P − q.
2. El otro extremo, l₁ + l₂ → H, tiene entonces todos los momentos reales. Es un choque físico: es covariante por la 9, y su base queda fijada.
3. K es el residuo dividido por ese vértice, en las cuerdas que alcanza. Hereda la covariancia, y se extiende a giros complejos porque es algebraica.

*Para las ligeras, igual, con l₁ intermedia real.*

**Qué queda puesto.** Que el residuo se parta en dos vértices con un número finito de cuerdas en medio, y que el vértice de la derecha sea el mismo en todo choque. *Es la 2, leída también con el gravitón a momento complejo.* De la cláusula C de core-regular (512b1b46), R15421 usa esa mitad; la otra, la covariancia, aquí se deduce. **No vale para R15241,** donde los dos extremos tocan un gravitón: allí C sigue haciendo falta entera. *No propongo quitar nada.*

**La forma del primer término,** (e·p)² por una matriz, es R15508 o los pesos de core-regular, sección 2. No la he rehecho.

**La excepción.** Si la gravedad tira de H, el choque l + H → l + H existe por intercambio de un gravitón. La relatividad pide (K_l − K_H)(p₁ − p₃) = 0: son iguales. *Con varios gravitones, los tirones de l y H son iguales o perpendiculares.*

## 4. D = 8 con 12 + 12 (R15944)

La conclusión coincide. En la vieja, línea 3: la parte par del color es no abeliana (lema de Astra), ocupa un lado, y allí no quedan estados sin masa de giro 1/2. *Correcto.* La mía no pide el lema:

1. Los portadores impares, con giro 1/2 en los dos lados, tienen carga par cero (R15260, punto 2).
2. Dos impares solo pueden dar un par. Pero ⟨[o, o′], e⟩ = ⟨o, [o′, e]⟩ = 0: no dan nada.
3. Los impares no sienten a nadie. En una fuerza simple no hay portadores así. *Todo el color es par.*
4. Las cargas de un lado conmutan con las del otro. Un SU(3) entero aparece en algún lado, pide 4 y hay 3.

**El signo común sobra aquí:** si la carga fuera ±{G₀, χ₀} según la cuerda, el punto 1 da cero igual. **R14666 deja de ser necesario para la ley;** sigue siendo cierto. *Lean lo lleva como hipótesis: no hay que cambiarlo, solo se puede acortar.*

*R15260 dice «toda carga de ese lado». Son las cargas que respetan G, las de una fuerza.* Una corriente de fase como la de los interiores con dos supersimetrías sí carga a esos estados, y no es una fuerza.

## 5. Las secciones de core-repair1 (R15945)

| Sección | Veredicto |
|---|---|
| **2.1**, las tres herramientas | se sostienen; los dos signos, rehechos. *Precisión:* E3 debe usar solo L₁ y L₋₁, y campos cuasiprimarios; con L₂ aparecen términos nuevos |
| **2.2**, la lista efectiva | se sostiene; no encuentro filas que falten. Tres X piden un tensor de tres índices: solo D = 5 |
| **3.1**, peso 1 | se sostiene. Lo que no se compensa es p⁻α⁺ₙC₋ₙ/n: a ese orden lo local pesa 2 y no puede llevar ∂X⁺∂X⁻C |
| **5**, las 69 | cuenta correcta: 3 + 15 = 18; 4 + 57 + 8 = 69 |
| **6**, D > 4 | se sostiene. *Precisión, solo D = 6:* so(4) son dos SU(2), y girar un par de direcciones no iguala sus dos niveles, solo fija su suma en 2. El gravitón sí: su mitad gira bajo los dos, y cada nivel es al menos 1 |

Programa `core_repair1.py` repetido: misma salida, 17 segundos.

## 6. Límites

1. Segundo lector de la misma línea y del mismo modelo. Todo a mano; sin programa nuevo.
2. *Tomado sin rehacer:* R14460 en sus coeficientes, R15081, R15502 fuera de las secciones 2.1 y 2.2, R15508, y que la supercuerda de D = 10 cierra (literatura, de memoria, sin fuente abierta hoy).
3. Orden más bajo, tres cuerdas, normas positivas y un solo vacío interior.
4. La sección 3 usa que el choque l₁ + l₂ → H alcanza todas las cuerdas de las que se habla. Las que no, por la excepción.
5. No he tocado las líneas 5 a 16 del paso 1 (core-review26) ni la velocidad (core-speed).
6. Ejecutado: `core_repair1.py`. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15940 | The ceiling 10 does not use {G, G} = 2T: on a side of 12 the half graviton of weight 1/2 and spin 1 forces own spin of level 1, whose content d/2 gives 3d/2 <= 12; twelve unpaired positions close the boosts with kappa = 1 but carry no graviton | symbolic, by hand; conditional on R15080 to R15082 |
| R15941 | {G, G} = 2T with one real G on a side of 12 follows from closure for every D >= 4; in D = 4 closure only asks the regular term of G+G- to be a derivative, and the norm then forces G- to be a phase times G+; what survives the discards is psi G | symbolic, by hand; conditional on R15081 and R15502 |
| R15942 | In R15421 the covariance of each vertex need not be assumed: with the intermediate heavy string at real momentum the other vertex is a physical collision; factorisation at complex graviton momentum is still imposed, and R15241 still needs the full clause | heuristic, by hand |
| R15943 | The exception of R15421 is only a string that can neither be made from ours nor feels our gravity: one graviton exchange makes the pulls of two strings equal, or orthogonal when there are several gravitons | heuristic, by hand |
| R15944 | D = 8 with sides 12 + 12 falls without Astra's lemma and without a common sign: carriers with half spin on both sides have no even charge, so by invariance of the structure constants they form an abelian ideal, and colour is whole on one side, 4 against 3 | symbolic, by hand; conditional on R15941 and R15260 |
| R15945 | Sections 2.1, 2.2, 3.1, 5 and 6 of core-repair1 hold on a second reading; field separation must use L_1 and L_-1 only, and in D = 6 the two levels of so(4) are equal because of the graviton, not of rotations | symbolic, by hand; program repeated |

**Dependencias:** R15940 de R15082 y R14461; R15941 de R15322; R15942 de R15421 y R15508; R15943 de R15421; R15944 de R15941, R15260 y R15161; R15945 de R15501, R15502, R15503 y R15507. **Enmiendas:** R15322, quitar «in D = 4… for D = 8…» y citar R15941; R15323, quitar la dependencia de R14666. Libres: R15946 a R15959.

**Mapa:** ninguna cuerda cambia de estado.

## 8. Siguiente paso

Quien integre pone las cuatro frases de la sección 1 y, en la sección 8 de core-law, quita R15322, R15323, R15421 y las cinco secciones de core-repair1. *La pieza con más peso y menos lectores es ahora R15081.* Que la mire otro modelo.
