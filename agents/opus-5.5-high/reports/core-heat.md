**Decisión en 4D que cambia: ninguna cuerda se elige ni se descarta por cuántas partículas pesadas tiene. En 4 dimensiones, todas las nuestras tienen las mismas.**

- **Eslabón de la ley:** las energías 1, 1/2 y 1/6, y los trozos 1/24, 1/48, 1/72 y 1/144.
- **Impuesto:** las 12 condiciones, a orden más bajo; un lado de 24 y otro de 12; el número D.
- **Deducido:** cuántas cuerdas pesadas hay de cada masa. *Depende de 24, 12 y D, y de nada más.* El 1/6 no entra.
- **Seguir o cerrar:** *cerrado.* Casi todo es de libro. No añade un eslabón ni otro camino al 24 y al 12.

# core-heat: qué hace la energía de cada vibración al calentar la cuerda

## Una página para el propietario

**Paso 1. Una cuerda caliente.** Cada vibración guarda calor. A temperatura alta, el calor es T² por un número fijo: **1/24** si es un bosón y **1/48** si es un fermión. *Son los mismos de tu fórmula.*

- 24 bosones: 24 × 1/24 = **1**
- 8 bosones y 8 fermiones: 8 × (1/24 + 1/48) = **1/2**

**Paso 2. Cuántas cuerdas pesadas hay.** Ese 1 y ese 1/2 dicen de cuántas maneras puede vibrar una cuerda de masa M. Su logaritmo, la entropía, crece así:

> entropía = 2π × (√1 + √(1/2)) × M = **10,73 × M**, con M en masas de la cuerda

Por eso hay una temperatura límite, M ÷ 10,73. Es igual con cualquier interior, cualquier número de familias, y con o sin supersimetría. *Lo he comprobado en cuatro cuerdas de 4 dimensiones: la cuenta y la fórmula coinciden en ocho cifras.*

**Paso 3. ¿Y el 1/6?** *No entra.* Al girar la cuerda cambia cuánto cuesta la primera vibración, pero no cuántas vibraciones hay: siguen siendo 24 y 12.

| | Primera vibración | Calor de ese lado |
|---|---:|---:|
| Paso 1 | 1 | 1 |
| Paso 2 | 1/2 | 1/2 |
| Paso 3 | 1/6 | *sigue en 1 y en 1/2* |

**Lo que significa.** 1 y 1/2 dicen cuánto *cabe* en un lado. El 1/6 dice qué partículas *ligeras* hay. **No son tres números de la misma clase.**

**¿Dónde sí sale el 1/6?** Al separar las cuerdas pesadas según lo que les hace el giro. Se reparten por igual, y el 1/6 mide lo pequeña que es la diferencia. *Es real, pero depende de cómo se escriba la cuerda.*

**¿Otro camino al 24 y al 12?** *No.* Un agujero negro pequeño debe parecerse a una cuerda pesada, pero eso solo da el orden de magnitud. **¿Se puede ver?** En principio; pide unos 10¹⁷ GeV.

**Confianza.** *Pasos 1 y 2: física conocida, comprobada con código. Paso 3: a mano y con código, un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15980 a R15987, propuestas. Predicciones escritas antes del programa: [core-heat-prediction](core-heat-prediction.md) (commit b2ecaca8). Programa: [core_heat.py](../scripts/core_heat.py); salida: [core_heat.txt](../data/core_heat.txt). Unos diez segundos en total.

> **Corrección al encargo.** Decía que los informes nunca habían tocado esto. *Sí lo habían hecho:* la temperatura límite está en [core-mustsee](core-mustsee.md) 2.3 (R14542) y en core-timelike (R14607). Lo nuevo aquí es el resto de la cuenta (el factor de delante, el tamaño), el control en D = 4 y la respuesta sobre el 1/6.

**Notación.** N = α′M²/4 es el nivel. a es el coste de un lado: 1 o 1/2. M_s = 1/√α′. β es el inverso de la temperatura. «Total» es bosones *más* fermiones, contando cada polarización.

## 1. El calor de una vibración, a mano

1. Una vibración tiene modos n = 1, 2, 3… El modo n lleva de media n/(e^(nβ) − 1).
2. Con β pequeño, la suma se parece a una integral: (1/β²) ∫ x/(eˣ − 1) dx = (1/β²) × π²/6.
3. Y π²/6 = (2π)²/24. **Calor = (2π/β)² × 1/24.**
4. Un fermión tiene e^(nβ) + 1 y la integral vale π²/12, la mitad. **Calor = (2π/β)² × 1/48.**

**¿Por qué el mismo 1/24 que en frío?** La energía de reposo de esa vibración es −1/24. La suma completa, con ese −1/24 dentro, no cambia de forma al pasar de β a 4π²/β. El frío extremo de una lectura es el calor extremo de la otra. *Hay además un término suave, −1/(2β).*

**Lo que un giro no cambia.** Si los modos son n + θ en vez de n, la integral es la misma. La energía de reposo sí cambia:

| Vibración | En reposo | Calor |
|---|---:|---:|
| Bosón | −1/24 | 1/24 |
| Bosón girado 1/6 | −1/144 | 1/24 |
| Bosón girado 1/3 | +1/72 | 1/24 |
| Fermión, modos semienteros | −1/48 | 1/48 |
| Fermión, modos enteros | +1/24 | 1/48 |

*Comprobado por código, nueve cifras.* **El reposo depende del giro; el calor, no.** Esta tabla es todo el paso 3.

## 2. Cuántas cuerdas pesadas

**Hipótesis:** cuerda cerrada, orden más bajo; toro completo que no cambia con el observador; normas positivas; un solo vacío; espectro bien separado en el interior.

1. Sea Z(τ) la suma sobre todos los estados, *con signo + también para los fermiones*.
2. Con τ → 0 se lee la misma suma desde el otro lado, τ → −1/τ. Ahí manda el estado de menor energía.
3. Por normas positivas, ningún estado baja de −(contenido)/24: −1 en el lado de 24 y −1/2 en el de 12. *Solo el vacío llega, y es uno.* Su coeficiente es exactamente 1.
4. Las D − 2 direcciones grandes ponen una potencia de τ.
5. De vuelta, en el nivel N:

> **ρ(N) = (2π)² (a_L a_R)^(D/4) N^(−D/2) · I(4π√(a_L N)) · I(4π√(a_R N))**

con I la función de Bessel modificada de orden D/2. Lo que falta es exponencialmente menor. Para N grande:

> entropía = 2π√α′ (√a_L + √a_R) M − D · ln M + constante

**Lo que sabe cada trozo:**

- *el exponente sabe el 24 y el 12;*
- *la potencia sabe D;*
- *nada sabe el interior, las familias, los giros ni la supersimetría.* Ni siquiera el factor de delante.

**Cuidado con una palabra.** Lo que manda es el *contenido*. En los pasos 1 y 2 el contenido es 24 × coste (regla de la ley), y por eso se puede decir «coste». **En el paso 3 esa igualdad se rompe:** el coste baja a 1/6 y el contenido no baja a 4.

| Lados | Entropía ÷ (M/M_s) | Temperatura límite |
|---|---:|---:|
| 24 + 24 | 4π = 12,57 | M_s/12,57 |
| 24 + 12 | 2π(1 + 1/√2) = 10,73 | M_s/10,73 |
| 12 + 12 | 2π√2 = 8,89 | M_s/8,89 |

Con intensidad 1/25, la de 24 + 12 son 8 · 10¹⁶ GeV (core-mustsee). *Que sea un tope o un cambio de fase no está decidido.*

**De libro:** el paso de τ a −1/τ es la fórmula de Cardy ([Hartman, Keller y Stoica](https://arxiv.org/abs/1405.5137), ecuaciones 1.1 a 1.5). El crecimiento exponencial común, y que la potencia dependa de las dimensiones grandes, están en [Barbón y Rabinovici](https://arxiv.org/abs/hep-th/0407236) (secciones 1 y 3).

### 2.1 Control

- **D = 10, E₈ × E₈,** niveles exactos entre fórmula: 1,0004 en N = 1; 1,0000009 en N = 5; 1 con diez cifras desde N = 20. *Si se pone 1/6 en vez de 1/2, falla por 1400 en N = 1 y por 5 · 10¹³ en N = 59.*
- **D = 4, toro en el punto E₆,** cuatro cuerdas. Suma de todos los estados con peso exp(−πα′M²y), entre la fórmula:

| y | Sin operación | Solo el signo | Solo el tercio | Signo y tercio (M50) |
|---:|---:|---:|---:|---:|
| 0,7 | 1,066 | 1,027 | 1,016 | 1,004 |
| 0,5 | 0,99971 | 0,99942 | 0,99975 | 0,99968 |
| 0,35 | 0,9999989 | 0,9999991 | 0,9999995 | 0,9999996 |
| 0,25 | 1,0000000 | 1,0000000 | 1,0000000 | 1,0000000 |

La primera tiene E₈ × E₈ entero y mucha supersimetría. M50 no tiene ninguna, y sí tres familias. *A masas altas no se distinguen.* M1, M30 y M56 cumplen las hipótesis, pero **no las he contado**.

## 3. ¿Entra el 1/6?

**Predicción antes de calcular: no en el total; sí en la cuenta con fases.** Las dos se cumplen.

### 3.1 En el total, no

1. Tras dividir por una operación de orden n, cada clase girada suma n maneras de cerrar en el tiempo.
2. Al leerlas desde el otro lado, solo una de las n llega al vacío sin girar, y con coeficiente 1/n.
3. **Luego cada clase tiene la misma parte, 1/n, de las cuerdas pesadas.** En M50, con seis clases, todas dan 0,166667 en y = 0,35.

**La clase de tu fórmula.** Con exp(2πiY) en los dos E₈, la lista 1, 2, 7, 16, 39, 80… de [core-invariant](core-invariant.md) son dos torres de cada paso: 1, 1/2, 1/3 y 1/6.

- *En reposo* cuenta el paso: 2 × (1/24 + 1/48 + 1/72 + 1/144) = **1/6**
- *En caliente* cuenta el inverso: 2 × (1 + 2 + 3 + 6)/24 = 24/24 = **1**

El programa lo confirma: con coste 1 el cociente es 1,0000 en el nivel 10, y con 1/6 falla por 10¹². *Esas torres describen esa clase, no el espacio. Que 2 × 12 dé 24 dice que la clase no ha perdido vibraciones. No explica el 4.*

### 3.2 En la cuenta con fases, sí

1. Tomo las cuerdas *sin girar* de E₈ × E₈ × E₆. A cada una le pongo la fase que le da el giro (1, 1, −2)/6, con exp(2πiY) a la izquierda.
2. Leída desde el otro lado, esa suma cae en la clase girada, que empieza en −1/6 a los dos lados.
3. Crece como exp(4π√(N/6)) por lado, con factores 36/√3 y √3. *El 36 es el de los dos sextetes.*

| N | Izquierda ÷ fórmula | Derecha ÷ fórmula | Con fases ÷ todas |
|---:|---:|---:|---:|
| 5 | 0,990 | 1,00005 | 4 · 10⁻⁹ |
| 20 | 1,0003 | 1,0000000 | 4 · 10⁻¹⁹ |
| 38 | 1,00003 | 1,0000000 | 6 · 10⁻²⁷ |

**Qué significa.** Las seis fases se reparten las cuerdas pesadas casi por igual. *Una cuerda pesada típica no guarda preferencia por ninguna.* El 1/6 fija el tamaño del desajuste.

**Dos límites.**

- Depende de cuál se llame «cuerda sin girar». El −1/6 de la derecha ya se sabía que depende de cómo se escribe (core-check).
- Para el cuadrado y el cubo del giro, el coste a la derecha es 0, no 1/6 (a mano).

### 3.3 Conclusión

*El coste del paso 1 y el del paso 2 son también capacidades: 24/24 y 12/24. El del paso 3 no.* Escribir 1, 1/2, 1/6 en fila vale para «lo que cuesta la primera vibración» y no vale para «lo que cabe».

## 4. ¿Un camino independiente al 24 y al 12?

**No he encontrado ninguno.**

1. **Agujeros negros sin carga.** [Horowitz y Polchinski](https://arxiv.org/abs/hep-th/9612146) igualan masa y entropía cuando el horizonte mide como la cuerda. Dicen expresamente que *no obtienen el coeficiente*, solo la dependencia con la masa. Cualquier número del orden de 10 serviría. Con 4πGM² y nuestro 10,73 el cruce sería en M ≈ 6,8 M_s/A, unas 170 M_s con A = 1/25. *Es un orden de magnitud.*
2. **Agujeros negros con dos cargas y supersimetría.** [Dabholkar](https://arxiv.org/abs/hep-th/0409148) (resumen) sí reproduce la cuenta de estados entera. [Kraus y Larsen](https://arxiv.org/abs/hep-th/0508218) (sección 6) explican por qué: la diferencia entre los dos lados sale de un término de la gravedad, y uno de los lados, de la supersimetría. *Pero ese término se toma de la propia teoría de cuerdas.* Es un control, no una entrada. Sin supersimetría solo se leería la diferencia, 24 − 12 = 12, como en core-seen24.
3. **Contar estados exactos** tampoco añade nada: usa el mismo toro que core-loop12.

## 5. ¿Importa cómo se reparte un lado?

**Para el total, no:** solo cuenta la suma. *Pero cada vibración se lleva una parte fija del calor,* su contenido entre el del lado. No depende del interior:

| Parte del calor en vibraciones por nuestro espacio | Lado de 24 | Lado de 12 |
|---|---:|---:|
| D = 10 | 8/24 = 1/3 | 12/12 = 1 |
| D = 4 | 2/24 = **1/12** | 3/12 = **1/4** |

*Son los denominadores de tu fórmula:* 3 = 1 + 2, 12 = (1 + 2) × (1 + 3), y 4 = 1 + 3. En D = 4, el lado de 12 reparte su calor en cuatro partes: una es del espacio y tres del interior. **Aviso:** es la cuenta (D − 2) × 1/24 y (D − 2) × 3/24 con D puesto a mano. Describe; no explica el 4.

**Tamaño de una cuerda pesada libre,** por dirección:

> media de x² = (π α′/12) · √N · (1/√a_L + 1/√a_R)

Con 24 + 12 el paréntesis vale 1 + √2. *No depende de D ni del interior.* Sale de sumar α′/k por cada cuanto del modo k, con 1/(kβ) cuantos y β = 2π√(a/N). La primera corrección, por lado, es −(α′/4) ln(N/a), y es grande: en N = 198 la cuenta exacta vale 0,70 y 0,74 de la fórmula, y al quitarle ese logaritmo queda un resto de 0,4 y 0,3, en unidades de α′/2. Que crezca como √M es conocido ([Damour y Veneziano](https://arxiv.org/abs/hep-th/9907030), ecuación 1.6). El coeficiente para 24 + 12 no lo he visto escrito; la búsqueda ha sido corta. *Con gravedad encendida la cuerda se encoge y esto deja de valer.*

## 6. Bosones menos fermiones

Contados con signo, casi todo se cancela. Con supersimetría la resta es cero, nivel a nivel. Sin ella, core-sumrule demuestra que en M50 la suma con freno tiende a −480, un número finito, mientras que el total crece sin límite. *Nivel a nivel la resta no es cero:* salta de signo y crece (−2112, +147456, −4713984 en SO(16) × SO(16)). Hay casi tantos bosones pesados como fermiones pesados aunque ninguno tenga compañero.

## 7. Qué gana y qué no gana la ley

- **Frase que se puede escribir:** *«En toda cuerda 24 + 12 con las mismas dimensiones grandes hay el mismo número de cuerdas pesadas de cada masa. Ese número conoce el 24, el 12 y D. No conoce el 1/6.»*
- **Frase que no:** «el calor de la cuerda da los tres pasos», ni «1, 1/2 y 1/6 son tres capacidades».
- **No gana** un eslabón, una razón para el 4 ni para el 2 y el 3, ni una medida posible hoy.

## 8. Límites

- Un autor, sin segundo lector. La sección 2 es de libro; el factor exacto y los repartos los he deducido a mano y comprobado con código.
- Orden más bajo y cuerda libre. *Las cuerdas pesadas reales se desintegran y se atraen.*
- «El mismo número» es una media sobre un intervalo de masas. Los niveles sueltos de cada cuerda caen en sitios distintos.
- Si una dirección interior es grande, cuenta como grande hasta masas muy altas.
- No contadas: M1, M30, M51, M56 ni M50-26. En D = 4, todo en el punto E₆ y sin líneas.
- De Dabholkar solo he abierto el resumen. No he abierto el artículo original de Hagedorn ni el de Cardy.
- Ejecutado: `core_heat.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 9. Propuestas de registro

| ID | Claim (in English) | Status |
|---|---|---|
| R15980 | At high temperature one string vibration carries (2 pi/beta)^2 times 1/24 (boson) or 1/48 (fermion), whatever its turn; the zero-point energy depends on the turn, the heat does not | literature, symbolic; numerical control |
| R15981 | For any closed string with sides of cost a_L, a_R (content 24 a), complete torus, one vacuum and positive norms, the density of all states at N = alpha' M^2/4 is (2 pi)^2 (a_L a_R)^(D/4) N^(-D/2) I_(D/2)(4 pi sqrt(a_L N)) I_(D/2)(4 pi sqrt(a_R N)) up to exponentially smaller terms; prefactor included, it depends on a_L, a_R and D only | symbolic by hand (Cardy, literature), no second reader |
| R15982 | Control of R15981: E8 x E8 in D = 10 level by level (ratio 1 to ten digits from N = 20), and four D = 4 strings at the E6 point (no operation, sign, third, both = M50), ratio 1.0000000 at y = 0.25 | numerical |
| R15983 | The cost 1/6 of step 3 does not enter the number of heavy strings: each class of an operation of order n holds 1/n of them, with the growth of contents 24 and 12; cost = content/24 holds in steps 1 and 2 and fails in step 3 | symbolic by hand; numerical in M50 |
| R15984 | The class with two towers each of steps 1, 1/2, 1/3, 1/6 has bottom -2 (1/24 + 1/48 + 1/72 + 1/144) = -1/6 and heat 2 (1 + 2 + 3 + 6)/24 = 1, so it grows as an unturned side of 24 | symbolic; numerical to level 99 |
| R15985 | The count of unturned E8 x E8 x E6 strings weighted by the phase of (1,1,-2)/6 with exp(2 pi i Y) in both E8 grows with cost 1/6 on each side, prefactors 36/sqrt 3 and sqrt 3: the phases share the heavy strings equally up to that; it depends on the choice of parent | symbolic by hand; numerical to N = 38 |
| R15986 | Mean square size per direction of a free heavy string: (pi alpha'/12) sqrt N (1/sqrt a_L + 1/sqrt a_R), independent of D and of the interior; next term per side -(alpha'/4) log(N/a) | symbolic by hand; numerical to N = 198 |
| R15987 | No independent road to 24 and 12 found in heavy strings: neutral black holes fix the power only (hep-th/9612146); the supersymmetric charged match takes the gravitational coefficient from string theory (hep-th/0508218) | literature, heuristic reading |

Dependencias: R15982 a R15985 de R15981; R15981 y R15986 de R15980; R15984 de R11060. R14542 y R14607 quedan contenidas en R15981 y no cambian. Quedan libres R15988 a R15999.

## 10. Siguiente paso

*Ninguno en esta línea.* **Mapa:** ninguna cuerda cambia de estado.
