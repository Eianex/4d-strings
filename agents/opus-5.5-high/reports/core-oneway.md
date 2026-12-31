- **Eslabón de la ley:** 10 → 4. **Decisión en 4D que cambia:** la gravedad *no* da un principio único para 26, 10 y 4; no se busca más por ahí.
- **Impuesto:** cuerda cerrada y débil, espacio plano, lados de 24 o 12, unión de tres a primer orden.
- **Deducido:** la cuenta 3, 2, 1 es exacta *solo entre ondas de gravedad*. Con sus dos compañeros, el dilatón y el axión, es 3, 2, **2**.
- **Seguir o cerrar:** se **cierra**. La frase amplia se rompe en nuestras cuerdas. La estrecha queda anotada como segundo selector, no como causa.

# core-oneway: ¿se une la gravedad de una sola manera?

> **Nota del 31 de diciembre de 2026, integración 94.** Registrado como R15220 a R15229. Programa repetido, misma salida. El paso de 12 + 12, que aquí se deja sin revisar, está en [core-split12](core-split12.md) (R15261).

## Una página para el propietario

**La pregunta.** ¿Hay un solo principio, «la gravedad tira igual de todo, también de sí misma», que dé 26, 10 y 4?

**Respuesta.** *No.* Da una forma de elegir el 4 si se mira solo a las ondas de gravedad. Falla en cuanto se cuentan las otras vibraciones que nacen con ellas.

**Paso 1. Qué es una manera de unirse.** Dos ondas se juntan y sale una tercera. La regla que dice con cuánta fuerza, según cómo vibre cada una, es una *manera*. Cada lado de la cuerda trae las suyas:

- lado de 24: dos maneras, la **normal** y la **torcida**;
- lado de 12: solo la normal.

**Paso 2. Junto los dos lados.** Con 24 y 12 salen dos: normal × normal, que es la de Einstein, y torcida × normal.

**Paso 3. Bajo a 4 dimensiones.** Aquí cada vibración gira a derechas o a izquierdas: tiene *mano*. La manera normal conserva la mano de ese lado. La torcida la cambia.

- Una onda de gravedad lleva la **misma mano en los dos lados**.
- Torcida × normal cambia la mano de un lado y deja la del otro. *Lo que sale ya no es una onda de gravedad:* tiene manos opuestas.
- Eso es el **dilatón** (con su pareja, el axión), una partícula sin giro que toda cuerda de este tipo trae.

**Así que la segunda manera no desaparece en 4. Cambia de salida:** una onda de gravedad que pasa junto a una estrella puede convertirse, poquísimo, en dilatón.

| Lados | Solo ondas de gravedad, D ≥ 5 | Solo ondas, D = 4 | Con dilatón y axión, D = 4 y D = 5 |
|---|---:|---:|---:|
| 24 + 24 | 3 | 2 | 3 |
| **24 + 12** | 2 | **1** | **2** |
| 12 + 12 | 1 | 1 | 1 |

*La última columna no cambia con la dimensión: cuenta lados, no dimensiones.*

**¿Y la igualdad del tirón?** Tiene escalones. El tirón sobre el *peso* y sobre el *giro* es igual para todo, y está obligado. El siguiente mira la *forma*, y ahí ya nada obliga. Es donde entra la manera torcida.

**¿Se ve?** No. Los datos dicen que ninguna manera nueva pasa de alrededor de 1 km. La cuerda pide unos 10⁻³⁴ m. *Además, para la luz la frase ya es falsa en el mundo conocido:* la nube de electrones que rodea a la luz le da una segunda manera, calculada en 1980 y demasiado débil para medirse.

**Confianza.** *La cuenta: exacta, dos programas distintos y una prueba a mano. El resto: un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15220 a R15229, solo propuestas. Programa: [core_oneway.py](../scripts/core_oneway.py), menos de un segundo, exacto; salida: [core_oneway.txt](../data/core_oneway.txt). Leídos sin fusionar: core-newidea (6b082622) y core-partner (2048403e).

**Notación.** ε = polarización, k = momento, todo saliente. E = manera normal de un lado (un momento), K = torcida (tres momentos). Lado de 24: E + (α′/2) K. Lado de 12: E. h = mano (helicidad).

## 1. La cuenta, atacada

### 1.1 En D = 4 el cero es exacto, con momentos complejos

1. Tres momentos nulos que suman cero son ortogonales entre sí: generan un plano P donde todo producto es cero. En D = 4 hay dos clases de planos así, las dos «ramas». Si los tres son paralelos, E = K = 0.
2. En cada rama, una de las dos manos de cada onda está en P. Con ella, ε·k = 0 para todos los momentos. **K ≠ 0 pide las tres de la otra mano.**
3. Esas tres se pueden elegir en un mismo plano P′ de la clase de P. Entonces ε·ε = 0 entre ellas y **E = 0**. E y K no cambian al sumar k a ε, luego vale para cualquier elección.
4. Una onda lleva la misma mano a los dos lados. E pide (+,+,−) o (+,−,−) y K pide (+,+,+) o (−,−,−). **EK = 0 entre tres ondas.** ∎

*Forma corta, para cualquier teoría:* en D = 4, una unión de tres con n momentos cumple **|h₁ + h₂ + h₃| = n**. Por eso:

| Unión | Momentos | Suma de manos | ¿Existe? |
|---|---:|---|---|
| EE, tres ondas | 2 | 2 + 2 − 2 = 2 | sí |
| **EK, tres ondas** | 4 | solo ±2 o ±6 | **no** |
| **EK, dos ondas y dilatón-axión** | 4 | 2 + 2 + 0 = 4 | **sí** |
| KK, tres ondas | 6 | 2 + 2 + 2 = 6 | sí |

### 1.2 ¿Entra el 4 por la puerta de atrás?

**A medias, sí.** El cero vale para toda teoría, con o sin cuerda.

- *Lo pone la geometría:* que EK no exista entre ondas en D = 4.
- *Lo pone la cuerda:* que en D ≥ 5 el coeficiente **no** sea cero (α′/2, fijado por el lado de 24), y que KK falte (lado de 12). En una teoría sin cuerda ambos se eligen a mano.

Luego «una sola manera» en nuestra clase equivale a «D = 4», dado el lado de 24. *Es un selector legítimo, pero la frase está hecha a la medida del resultado.*

### 1.3 Con todas las vibraciones sin masa: 3, 2, 1 cuenta lados

Con el lado izquierdo (+,+,+) y el derecho (+,+,−), EK ≠ 0. La tercera onda tiene manos (+,−): es dilatón más axión. El programa da 3, 2, 1 en D = 4 y en D = 5 con todos los estados, en las dos ramas. **«26 → 10 → 4 es 3 → 2 → 1» no se sostiene:** el último paso sale solo si se dejan fuera dos partículas.

*Lo mismo, como retraso.* Cerca de un cuerpo con tirón H, la segunda manera multiplica por la matriz ∂ᵢ∂ⱼH el lado de 24 y no toca el otro. Con n direcciones transversales sus valores van como (n − 1, −1, …, −1).

- n = 2 da (+1, −1): **no es cero**. Entre ondas de gravedad sí lo es; mezcla cada una con el dilatón-axión.
- *Consecuencia:* con dilatón sin masa, también en D = 4 una mezcla de onda y dilatón se retrasa menos que otra. El problema de adelantar señales de 1407.5597 **no desaparece en D = 4** en nuestras cuerdas. Lo tiene que arreglar la torre de cuerdas pesadas, igual que en 10. *Es deducción mía; esa fuente trata solo gravitones.*

## 2. El principio, partícula por partícula

**Enunciado preciso en D = 4.** *La gravedad no cambia la mano de nada sin masa.* Con el gravitón de mano +2, la unión con n momentos deja h₁ + h₂ = n − 2. El caso n = 2 conserva la mano; n = 4 la cambia en 2; n = 6, en 4.

| Cosa sin masa | Lado de 24 pone | ¿Segunda manera con la gravedad, primer orden? |
|---|---|---|
| Quarks, leptones | una carga, no ∂X | no, en ninguna D |
| Higgs | una carga | no, en ninguna D |
| Luz, gluones, W (fuerzas del lado de 24) | corriente J; ⟨J J ∂X⟩ tiene un solo momento | no, en ninguna D |
| Tres gluones entre sí | ⟨J J J⟩ = f, sin momentos | no: una manera |
| Onda de gravedad ↔ onda de gravedad | ∂X | **sí en D ≥ 5, no en D = 4** |
| **Onda de gravedad ↔ dilatón-axión** | ∂X | **sí, en toda D** |
| Gravitino ↔ dilatino, si hay supersimetría | ∂X | sí, en toda D |
| Luz del lado de 12 (toros) | ∂X para el gravitón, derecha interior | sí, en toda D; no convive con materia de una mano (conocido, no abierto) |

*Regla:* la torcida necesita ∂X en las **tres** piezas. Nuestra materia y nuestras fuerzas no la tienen. **La rompe solo la familia de la gravedad.**

**¿Rompe el dilatón el principio? Sí.**

1. Está en toda cuerda 24 + 12: su vibración usa ∂X y ψ del espacio, y ninguna operación que respete el espacio lo quita. También en M1, M56, M61 y M62.
2. Su coeficiente es α′/2, el mismo que en D = 10. No se puede apagar.
3. Pedir la frase amplia obliga a dos lados de 12, y ahí no caben los quarks. **Con quarks, la frase amplia no la cumple ninguna D.**

**¿Es natural dejarlo fuera?** Hay una excusa buena: un dilatón sin masa cambiaría las masas y daría una quinta fuerza, que no se ve; tiene que pesar. Si dilatón y axión pesan, «lo que hoy no tiene masa» cumple la frase en D = 4 y no en 5 a 9. Pero:

- que pesen se *impone*; ninguna de nuestras cuerdas lo da a primer orden;
- el axión puede ser muy ligero, y también se une así;
- la frase pasa a decir «una sola manera, sin contar las que hay». *Eso ya no es un principio.*

**D = 5 a 9:** falla entre ondas de gravedad solas. Quitar el dilatón no ayuda.

## 3. ¿Lo obliga algo más hondo?

**No he encontrado nada.** La comparación con el tirón igual de core-partner lo muestra:

| Orden en el momento del gravitón | Lee | ¿Obligado? |
|---|---|---|
| 0 | peso | sí, relatividad |
| 1 | giro | **sí:** «ningún operador local puede modificar» ese orden ([1611.07534](https://arxiv.org/abs/1611.07534)), en D = 4 |
| 2 | forma | **no:** tres operadores lo cambian: φR², gravitino-dilatino y RFF (misma fuente) |

La lista de esa fuente es *exactamente* la de nuestra tabla. φR² está en todas nuestras cuerdas. **El salto entre el orden 1 y el 2 es el salto entre ley y elección.** core-partner usa solo 0 y 1: este resultado ni lo apoya ni lo daña.

| Candidato a razón | Por qué no basta |
|---|---|
| No adelantar señales | una torre infinita de partículas de giro mayor que 2 lo arregla; la cuerda la trae ([1407.5597](https://arxiv.org/abs/1407.5597)) |
| Probabilidades positivas | ponen un *techo* a la segunda manera según la masa de esa torre, no un cero ([2205.01495](https://arxiv.org/abs/2205.01495) en D ≥ 5, [2201.06602](https://arxiv.org/abs/2201.06602) en D = 4; resúmenes) |
| Tirón blando a orden 2 | es la frase misma; la cuerda bosónica lo corrige y la de 12 + 12 no ([1604.03355](https://arxiv.org/abs/1604.03355), [1610.03481](https://arxiv.org/abs/1610.03481); resúmenes) |
| Álgebra de gravitones blandos en D = 4 | *relaciona* las uniones nuevas entre sí, no las anula ([2111.11356](https://arxiv.org/abs/2111.11356), [2206.08322](https://arxiv.org/abs/2206.08322); resúmenes) |
| Supersimetría | quita KK, no EK (1407.5597, sección 3.2) |

**Y con lazos la frase tampoco dura.** La nube de electrones da a la luz una unión RFF, que viola la igualdad fuerte del tirón (Drummond y Hathrell 1980, según [gr-qc/0203034](https://arxiv.org/abs/gr-qc/0203034)). Tiene tamaño α × (longitud del electrón)². Estimo que supera en unas 10³⁷ veces a (cuerda)². *Una ley que el electrón ya rompe no puede ser exacta.* Sin supersimetría, un lazo también puede crear KK; no calculado.

## 4. Qué se observa

- **Orden 0.** La luz se frena y se curva como dice Einstein con error 2 × 10⁻⁵ ([Cassini](https://www.doi.org/10.1038/nature01997), resumen). Ondas de gravedad y luz viajan igual hasta unas 10⁻¹⁵, y el choque GW170817 acota también la diferencia de sus retrasos ([1710.05834](https://arxiv.org/abs/1710.05834), resumen).
- **Segunda manera con dilatón, en D = 4.** Longitud menor que 1,18 km ([2201.02543](https://arxiv.org/abs/2201.02543), resumen; supone un dilatón sin masa). La cuerda, a 5 × 10¹⁷ GeV, mide 4 × 10⁻³⁴ m: *faltan unos 36 ceros*, y el efecto va con el cuadrado.
- **KK.** Hay cotas con agujeros negros ([2407.08929](https://arxiv.org/abs/2407.08929), resumen). La cuerda 24 + 12 da cero a primer orden.
- **¿Medible algún día?** *No de forma previsible.* Verla a kilómetros refutaría nuestra cuerda débil. No verla no confirma nada.

## 5. Los dos selectores del 4

| | La mano del quark (core-law) | Una sola manera (estrecha) |
|---|---|---|
| Hecho que usa | la fuerza débil siente quarks zurdos rápidos y no antiquarks zurdos | existen ondas de gravedad y quarks |
| Se impone | tantos quarks como antiquarks zurdos, sin otra materia de color de una mano | tres ondas se unen solo como Einstein, **sin contar dilatón ni axión** |
| Del paso 1 necesita | tope 10; para D = 8, los lados | que un lado sea de 24 y que 12 + 12 no lleve quarks |
| Qué hace el trabajo | quitar 5, 7, 9 y 6, 10 por la mano; 8 por la suma | geometría de D = 4 |
| ¿Medido? | sí, en 4D | no a esa escala |
| Falla en | D = 5 con quark en reposo si se quita «rápido»; D = 8 si se quita la suma | tipo II en toda D si se quitan los quarks; **D = 4 si se cuenta el dilatón** |
| Mundo que solo quita este | heterótica en toro de seis, D = 4, sin materia de una mano | D = 8 con color sin equilibrar |

**¿Fallan en mundos distintos? Sí.** Son independientes en la mitad que elige, aunque ambos parten de los quarks y ambos usan que en D = 4 la mano es un solo número. *Recomiendo una línea en el informe de respaldo, no en la frase de la ley:* el primero descansa en un dato medido; el segundo, en una frase a la que hay que quitarle dos partículas.

## 6. Impuesto, observado, deducido

- **Impuesto:** cuerda cerrada, débil, plana; lados 24 o 12; primer orden; en la frase estrecha, una sola manera y olvidar dilatón y axión.
- **Observado:** ondas de gravedad, quarks, tirón igual a orden 0.
- **Deducido:** las cuentas de 1; que nuestra materia y fuerzas cumplen la frase en toda D; que la familia de la gravedad la rompe en toda D.
- **Contraejemplo más pequeño:** dos ondas de mano +2 y un dilatón-axión, en *cualquier* cuerda 24 + 12 de D = 4.

## 7. Registro propuesto

- **R15220** (symbolic): In D = 4 the second joining of three gravity waves vanishes exactly for complex momenta on both branches: E needs mixed hands and K equal hands on a side; second derivation of R15140
- **R15221** (symbolic): Counting all massless states of the two sides (graviton, dilaton, axion), closed strings with sides 24+24, 24+12, 12+12 join in 3, 2, 1 ways in D = 4 and D = 5 alike; the count follows the sides, not D
- **R15222** (symbolic): In every weak 24+12 string in D = 4 the second way joins two gravity waves of equal hand with the dilaton-axion, with coefficient alpha'/2; gravity then changes the hand of one side by two units
- **R15223** (symbolic, tree level): Quarks, leptons, Higgs and gauge bosons carried by the side of 24 have a single joining with gravity in every D; the second way needs dX on that side for all three states
- **R15224** (symbolic): "Gravity pulls equally on every massless thing at second order, itself included" fails in every 24+12 string in any D >= 4; demanding it leaves only 12+12, where our quarks do not fit (uses R11000 and R15142)
- **R15225** (literature + symbolic): The equal pull is forced at orders 0 and 1 and free at order 2 (arXiv:1611.07534), so the pull used in R15080-R15082 does not extend to one principle giving 26, 10 and 4
- **R15226** (heuristic): With a massless dilaton the relative delay of the second way has eigenvalues +1 and -1 in D = 4, so the causality problem of arXiv:1407.5597 is not absent there and needs the string tower
- **R15227** (heuristic, literature): No deeper reason found for a single joining: causality, positivity, soft theorems, soft algebra and supersymmetry bound or relate the second way but do not remove it; QED loops already give light a second one
- **R15228** (literature, estimate): Data bound the dilaton-graviton joining at about 1 km against 4e-34 m for the string; not foreseeably measurable
- **R15229** (heuristic): VERDICT: the narrow sentence (gravity waves only) is a second selector of D = 4 independent of the quark's hand in its selecting half; the broad one is closed

Dependencias: R15221 y R15222 de R15220; R15224 de R15221, R15142 y R11000; R15225 de R15080; R15226 de R15222; R15229 de R15142, R15224 y R14782. Libres: R15230 a R15239.

**Enmiendas propuestas**

- **R15140:** añadir «between gravity waves only; see R15221».
- **R15141:** «no delay in D = 4» vale entre ondas de gravedad; con dilatón sin masa, ver R15226.
- **R15142:** añadir «the premise leaves out the dilaton and the axion».
- **Texto para personas:** no usar «26 → 10 → 4 es 3 → 2 → 1».

## 8. Límites

1. Un autor. Primer orden, tres piezas, espacio plano.
2. El programa comprueba D = 4 y 5 con todos los estados y D = 6 con ondas; para D mayor uso la terna explícita de core-newidea, que solo necesita una dirección perpendicular.
3. La tabla de la sección 2 está hecha a mano, por conteo de momentos en cada lado.
4. No he revisado el paso 5.2 de core-newidea (12 + 12 sin quarks). Sin él cae también el selector estrecho; el cierre no depende de él.
5. Abiertos en texto: 1407.5597 (secciones 3.2, 3.5 y la de la cuerda) y 1611.07534. Los demás, *solo resúmenes*. De Drummond y Hathrell no he abierto el original.
6. Estimación de RFF: α/100π ≈ 2 × 10⁻⁵ y longitudes 3,9 × 10⁻¹³ m contra 4 × 10⁻³⁴ m. Solo orden de magnitud.
7. Ejecutado: `core_oneway.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Siguiente paso

**Ninguno en esta línea.** Al integrar: aplicar las cuatro enmiendas. La lectura hostil de core-partner sigue siendo lo que decide el paso 1, y no depende de esto.

**Mapa:** ninguna cuerda cambia de estado. «Una sola manera de unirse»: apartado como principio, en reserva como segundo selector.
