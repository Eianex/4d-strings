> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17107 a R17117. Un autor, sin lector.

**Qué se ha construido:** el choque completo, a todas las energías y a nivel árbol, de cuatro quarks en una cuerda con gravitón, fuerzas y materia de una sola mano, hecha con la operación de orden 2 × 3. Es una fórmula cerrada con seis funciones Gamma.
**Qué predicción cambia:** cómo se vería el tercer paso. La primera partícula nueva es un escalar que nace de **dos quarks distintos**, con masa M₁ / √6, donde M₁ es la del primer nivel ordinario. En los choques de gluones no aparece nada nuevo por debajo de M₁. M30, que tiene tres familias, conserva esos polos.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio son la tabla de polos por color, su acoplo (exactamente el de las fuerzas), las anchuras y el caso de M30. Son comprobaciones el gravitón, el gluon, el cruce y la alta energía. Que haya estados a una fracción de la masa de la cuerda ya se sabía para cuerdas abiertas (arXiv:1110.5424).

# build-amp: la colisión que enseña el 3 (R17107 a R17117 propuestos)

`opus-5.5-high` (Opus 5.6), 31-12-2026. Rama `opus-5.5-high/build-amp`. Un autor, nadie lo ha revisado. Nivel árbol.

## 1. La página corta

**La pregunta.** Si nuestro universo fuera una cuerda hecha con el 2 y el 3, ¿qué se vería al chocar dos quarks con energía suficiente?

**La cuerda.** E8 × E8 × E6. La izquierda lleva exp(2πiY) en los dos E8. La derecha gira los tres planos internos 1/6, 1/6 y 1/3 de vuelta. La he elegido porque sus cargas son exactas y no tiene tamaños libres. No es un candidato: tiene demasiadas familias.

**Paso 1. Cada partícula es una lista de números.** Un quark lleva una carga izquierda P, con 22 números y P² = 2. Lleva también una carga derecha R, con 9 números y R² = 3/4. El giro de los planos parece complicar el choque. En esta cuerda no lo hace: la suma sobre la red y las funciones hipergeométricas se juntan en un producto de potencias. Lo he comprobado con once cifras o más.

**Paso 2. El choque es un producto de potencias.** Se integra sobre la posición de una de las cuatro partículas y salen funciones Gamma. La fórmula está en la sección 3.

**Paso 3. La gravedad y las fuerzas salen en la misma línea.** Cuando dos quarks se cruzan de lejos, la amplitud es

amplitud = κ² × s × [ s − (4/α′) × P_A·P_B ] / t.

- s es la energía del choque al cuadrado, t mide el desvío y κ² = 8πG.
- El primer término es el gravitón: crece con la energía al cuadrado.
- El segundo son los gluones y las demás fuerzas: depende de las cargas.
- Los dos tienen el mismo polo, y el cociente queda fijo: g² = 4κ²/α′. Es la relación conocida.

**Paso 4. Los niveles.** Llamo nivel L a M² = L × M₁². M₁ es la primera masa de una cuerda corriente. Al chocar A con B se suman sus etiquetas, y el nivel es un número de sextos:

1. Con los estados sin girar solamente, L = 1, 2, 3…
2. Con una operación de orden 2, además hay medios.
3. Con la de orden 2 × 3, además hay sextos y tercios.

El primero es L = 1/6. Hace falta el 2 y el 3 a la vez: con el 3 solo, el primero sería 1/3.

**Paso 5. La primera partícula nueva.** Dos dobletes de quarks distintos, uno del sector girado y otro sin girar, forman un **escalar con el color de un antiquark y sin fuerza débil** («diquark»).

- Masa: M₁ / √6 = 0,408 × M₁.
- Acoplo a los dos quarks: g, el mismo número que el del gluon. Sale del residuo, no se ajusta.
- Anchura: Γ / M = α, con α = g² / 4π. Con α = 1/25 es el 4 %.
- Se desintegra en los dos quarks que lo forman, en cuatro combinaciones de color y fuerza débil.

**Paso 6. La segunda.** En L = 1/3 aparece la primera partícula nueva de espín 1. Nace de un quark y un antiquark distintos. Pesa √2 veces la anterior.

**¿Y en M30?** También. Allí un Q de los planos de 1/6 y un d del sector 1 forman en L = 1/6 un escalar sin color, doblete débil, con las cargas de un Higgs. Un u y un d forman en L = 1/6 un diquark. Dos Q distintos lo forman en 1/3.

**La señal.** Un pico entre dos quarks **sin** pico igual entre gluones ni entre quark y gluon. En los modelos de D-branas ocurre lo contrario: los primeros picos universales están en gluon-gluon y quark-gluon.

**¿Se puede ver?** No en un acelerador. En esta clase de cuerda M₁ = g × 2,435 × 10¹⁸ GeV, así que la primera masa es 7,0 × 10¹⁷ GeV. CMS llega a 7,9 × 10³ GeV. Si se viera una de estas resonancias a energías bajas, esta clase de cuerda quedaría refutada.

## 2. Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| La red E8 × E8 × E6, exp(2πiY) en los dos E8, giro (1/6, 1/6, 1/3), supersimetría | impuesto | – |
| α = 1/25 | impuesto | – |
| Los campos giran como exponenciales en el punto E6 | deducido | symbolic; numérico hasta 10⁻¹¹ o mejor |
| Fórmula de la amplitud | deducido | symbolic; la integral, comprobada en un punto |
| Gravitón y fuerzas con g² = 4κ²/α′ | deducido, conocido | symbolic, numérico |
| Niveles y colores de los polos | deducido | symbolic (cargas exactas) |
| Acoplo g del escalar de nivel 1/6 | deducido | symbolic, numérico |
| Anchura del escalar | deducido | symbolic; usa supersimetría para excluir la vía a dos escalares |
| Anchura del vector | deducido | la parte de fermiones, symbolic; la de escalares, por supersimetría |
| Los polos de M30 | deducido | numérico, con sus cargas guardadas |

## 3. El cálculo

**3.1. La función de cuatro giros.** Para σ, σ̄, σ, σ̄ el resultado conocido (Dixon, Friedan, Martinec y Shenker, citado y escrito en arXiv:0711.4894, sección 3.2) es un factor de potencias, dividido por las hipergeométricas F_θ(z) = ₂F₁(θ, 1 − θ; 1; z), por una suma sobre la red. Aquí solo gira la derecha y la red es E6. La identidad que lo reduce todo es

Σ sobre p en E6 de Π_i q_i^(|p_i|²/2) = F_{1/6}(z)² × F_{1/3}(z), con q_i = exp[ −(π / sin πθ_i) × F_i(1 − z) / F_i(z) ].

- Con 9973 vectores el cociente de los dos lados es 1 hasta 10⁻¹³ para z ≤ 0,3 y hasta 3 × 10⁻¹² para z = 0,5. El resto que falta viene de cortar la suma.
- La razón es que ese giro es, dentro de E6, conjugado a un desplazamiento v con v² = 1/2. Las trazas sobre las 78 corrientes coinciden en las seis potencias: 78, 1, −3, −2, −3, 1.
- Así el campo de giro es e^(i v·X), y hay uno solo de mínima longitud.

**3.2. El espectro como control.** Con estas cargas salen 234 + 72 + 234 + 152 = 692 fermiones de materia en los sectores 0, 1, 2 y 3. Son los de `core-bridge`, multiplete a multiplete.

**3.3. La amplitud.** Cuatro fermiones en la imagen −1/2, dos zurdos (1 y 3) y dos antizurdos (2 y 4). No hace falta ningún cambio de imagen. Unidades: x = α′s/4 (canal 13), w = α′u/4 (canal 14), y = α′t/4 (canal 12), con x + y + w = 0.

- Exponentes izquierdos: l_ij = P_i·P_j.
- Exponentes derechos: r_13 = R_1·R_3 − 3/4; r_12 = R_1·R_2 − 1/4; r_14 = R_1·R_4 − 1/4.
- En cada lado los tres suman −2.

𝓜 = C ⟨13⟩[24] × π × Γ(1 + l₁₃ − x) Γ(1 + l₁₄ − w) Γ(1 + l₁₂ − y) / [ Γ(x − r₁₃) Γ(w − r₁₄) Γ(y − r₁₂) ],

con g² = 4πC/α′, salvo el signo del cociclo. Para el choque elástico A B → A B: l₁₂ = −2, r₁₂ = −1, l₁₃ = −l₁₄ = P_A·P_B.

**3.4. Comprobaciones** (`data/build_amp.txt`).

| Prueba | Resultado |
|---|---|
| Integral en el plano frente a las Gamma | cociente 1,0 a ocho cifras |
| Polo en t = 0, siete parejas de exponentes | residuo ±π (P_A·P_B − x), a nueve cifras: fuerzas y gravitón |
| Polo del taquión en y = −1 | no está: lo anula Γ(y + 1) |
| Cruce B ↔ anti-B | exacto |
| Ángulo fijo, abs(x) = 10, 40, 160 | sigue exp[ −2 (x ln x + y ln y + w ln w) ], con diferencia constante de unas 2 unidades en el logaritmo |
| Energía alta con t fijo | potencia 1 + 2y en x: 0,8002 y −0,1999 frente a 0,8 y −0,2; con el factor ⟨13⟩[24], s^(2 + α′t/2) |

El giro no cambia el crecimiento a alta energía. Solo mueve la posición de los polos.

**3.5. La regla de los niveles.** Si A está girado y B viene sin girar del plano j, la carga derecha de A en ese plano, contada sobre el bosón, es a_j, con a₁ + a₂ + a₃ = 1. En el sector 1, a = (1/6, 1/6, 2/3). Entonces 1 + r₁₃ = a_j. El primer nivel posible es:

- a_j con A y B, espín 0;
- 1 − a_j con A y anti-B, espín 1.

Se alcanza cuando las cargas izquierdas permiten P_A·P_B = a_j − 1 (o su opuesto). Aquí la función de los campos de giro es solo la de dos puntos. Por eso los niveles y los residuos de este choque **no dependen de tamaños ni formas internas**, en cualquier orbifold supersimétrico a la derecha, si A no lleva vibraciones izquierdas. *Symbolic, a mano; comprobado solo en esta cuerda.*

**3.6. Parejas de campos con color** (fuerzas del primer bloque; entre paréntesis, SU(6), color, débil). Van las de nivel menor que 1/2; todas están en el archivo.

| Nivel | Espín | Choque (sectores) | Color y débil del polo |
|---|---|---|---|
| 1/6 | 0 | (6, 3̄, 2) del 0 con (1, 3̄, 2) del 1 | **3, singlete débil** |
| 1/6 | 0 | (1, 3, 1) del 2 con (6̄, 3, 1) del 3 | **3̄, singlete débil** |
| 1/3 | 0 | (15̄, 3̄, 1) o (6, 3̄, 2) del 0 con (1, 3, 1) del 2 | sin color |
| 1/3 | 0 | (1, 3̄, 2) del 1 con (6̄, 3, 1) del 3 | sin color, doblete |
| 1/3 | 1 | (15̄, 3̄, 1) del 0 con anti-(1, 3̄, 2) del 1 | sin color, doblete |
| 1/3 | 1 | (1, 3, 1) del 2 con anti-(6̄, 3, 1) del 3 | sin color |

- Un campo con su propia antipartícula no da fracciones: solo enteros.
- Con octete de color hay que subir a 1/2 (espín 0) y a 5/6 (espín 1).
- Absorber un gluon o un gravitón deja niveles enteros (R10812).

**3.7. Acoplos y anchuras.** El residuo en el nivel 1/6 es ±π, sin dependencia angular: espín 0, y el acoplo de Yukawa de cada pareja es λ = g. En el nivel 1/3 (A con anti-B) es también π; con el factor cinemático de espín 1, el acoplo es g/√2, el de un bosón W. Para un estado con n parejas finales:

- escalar: Γ / M = α n / 4;
- vector: Γ / M = α n / 8 (dos tercios a fermiones y un tercio a escalares).

| Partícula | Estados | n | Γ / M | con α = 1/25 |
|---|---|---|---|---|
| escalar 1/6 con color, (6, 3, 1; 6̄, 1, 1) y sus análogos | 864 | 4 | α | 4 % |
| escalar 1/6, (1, 3̄, 2; 1, 3̄, 2) y su análogo | 144 | 12 | 3α | 12 % |
| vector 1/3 | 360 | 6 | 3α/4 | 3 % |
| vector 1/3 | 216 | 10 | 5α/4 | 5 % |

He contado todos los pares de materia sin masa. El escalar no puede ir a una partícula y una antipartícula: ninguna pareja tiene las cargas izquierdas necesarias. No hay ningún vector en 1/6. No queda ningún escalar en 5/6 que se forme con dos zurdos.

**3.8. Números sin elegir nada.**

1. M(1/6)² : M(1/3)² : M(1/2)² : M(1)² = 1 : 2 : 3 : 6.
2. Anchura entre masa y α del primer escalar con color: exactamente 1.
3. Anchura del vector de 1/3 entre la del escalar de 1/6: 3√2/4 = 1,06 o 5√2/4 = 1,77.

Con α = 1/25 las masas son 7,0; 10,0; 12,2 y 17,3 × 10¹⁷ GeV. La primera anchura es 2,8 × 10¹⁶ GeV.

**3.9. M30.** El mismo programa con sus cargas guardadas (P² = 2 y R² = 3/4 comprobados). Los números son sus campos.

| Nivel | Choque | Pesos en el polo | Lectura |
|---|---|---|---|
| 1/6 | Q (45, 71; sector 0) con d (123, 153; sector 1) | 6 | (1, 2)_{1/2}: cargas de un Higgs |
| 1/6 | d (123, 153) con u del sector 2 | 6 | (3, 1)_{−1/3}: diquark |
| 1/3 | Q (45, 71) con Q (287; sector 2) | 12 | (3̄, 1)_{1/3}: diquark |
| 1/3 | d (123) con anti-Q (287) | 12 | primer espín 1 |

El Q pesado (287) choca con los ligeros en 1/3. La lectura del color sale de contar pesos. Las familias físicas pueden ser mezclas de estos campos: entonces cada polo aparece en varias parejas, con las masas intactas.

## 4. Comparación con las resonancias conocidas

- **arXiv:0807.3333** (resumen y conclusiones abiertos). Cuerdas abiertas: los choques de cuatro gluones y de dos gluones con dos quarks son universales, con picos en las masas de Regge. Los de cuatro fermiones dependen de la geometría.
- **arXiv:1110.5424** (final de la sección 3 y sección 4). Cuerdas abiertas en D6-branas: escalares con M² proporcional al ángulo, que es una cantidad libre. Es el precedente directo de los polos fraccionarios.
- **arXiv:1911.03947** (CMS). Límites: 7,9 TeV para resonancias de cuerda y 7,5 TeV para diquarks escalares.

**Qué añade esto.** El ángulo no es libre: es un sexto. El acoplo es el de las fuerzas y la gravedad está en la misma fórmula. El choque de quark sin girar y girado no depende de la geometría. *No he encontrado estas anchuras en los artículos abiertos; no es una búsqueda completa.*

**Qué cuerdas conservan la huella.** Las que tienen un quark en el sector 1 y otro sin girar de un plano de 1/6, o uno en el 2 y otro en el 3, con las cargas izquierdas adecuadas. Un orden 4 empezaría en 1/4 y un orden 3, en 1/3. *Symbolic para el primer caso; los demás órdenes, por la misma regla, sin calcular una cuerda.*

## 5. Límites

- Nivel árbol. En el primer nivel la anchura es del 4 % o más, y las correcciones pueden mover las masas en una cantidad parecida.
- La cuerda de E8 no tiene tres familias. M30 sí, pero ahí solo he mirado posiciones y cargas, no anchuras.
- La supersimetría se supone exacta. Se usa en las vías a escalares.
- No he comparado con la frase «sin campos encendidos»: en un vacío real los valores mezclan sectores y mueven los niveles. En M30 no está calculado.
- No he abierto el artículo original de 1987; uso la fórmula de arXiv:0711.4894, que lo cita, y la identidad comprobada aquí.
- De las 32 frases de la ley no he usado ninguna.

## 6. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17107 | numerical | *On the E6 lattice the chiral four-twist block of the turn (1/6,1/6,1/3) is elementary: the lattice sum equals F_{1/6}(z)^2 F_{1/3}(z) (checked to 3e-12)* |
| R17108 | symbolic | *Closed tree amplitude of four massless fermions in the E8 x E8 x E6 string with exp(2 pi i Y): six Gamma functions of the charge products* |
| R17109 | symbolic | *Its massless t pole is kappa^2 s [s - (4/alpha') P_A.P_B]/t: graviton and gauge exchange in one term, g^2 = 4 kappa^2/alpha'* |
| R17110 | symbolic | *A field of sector 1 and an untwisted field of plane j first meet at level a_j (spin 0) or 1 - a_j (spin 1), a = (1/6,1/6,2/3), independently of the internal sizes* |
| R17111 | symbolic | *In that string the first new state made by two coloured fields is a colour-triplet weak-singlet scalar at alpha' M^2/4 = 1/6* |
| R17112 | symbolic | *The level-1/6 scalars couple to each pair of massless fermions with the gauge coupling g; the first spin-1 states, at level 1/3, with g/sqrt 2* |
| R17113 | symbolic | *Tree width over mass: alpha for the 864 scalars with four decay pairs, 3 alpha for the other 144 (unbroken supersymmetry assumed)* |
| R17114 | symbolic | *Level-1/3 vectors: width over mass 3 alpha/4 (360 charged states) and 5 alpha/4 (216), unbroken supersymmetry assumed* |
| R17115 | symbolic | *Fractional poles appear in collisions of two different matter fields, never with gluons or gravitons nor between a field and its own antiparticle* |
| R17116 | numerical | *M30 keeps level-1/6 poles: Q (sector 0) with d (sector 1) in a colour-singlet weak doublet, and u with d in a colour triplet* |
| R17117 | symbolic | *With alpha = 1/25 the first pole lies at g M_P/sqrt 6 = 7.0e17 GeV with width 2.8e16 GeV (reduced Planck mass 2.435e18 GeV)* |

R17118 a R17126 quedan libres.

## 7. Siguiente paso exacto

Encender en M30 los valores de su vacío S1a y ver qué les pasa a los tres primeros polos de quarks: si el escalar de 1/6 con cargas de Higgs se mezcla con el Higgs ligero. Es una cuenta de términos A·B·R con los campos encendidos. Si se mezcla, el tercer paso deja huella en las masas de los quarks ligeros, no solo a 10¹⁷ GeV. *Idea por comprobar.*

## 8. Archivos

`scripts/build_amp.py` (twist, spectrum, table, width, mixed, check; unos 10 segundos en total), `scripts/build_amp_m30.py` (medio minuto; lee `data/sixth_susy.json`), salida en `data/build_amp.txt`. `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** cuerda E8 × E8 × E6 con exp(2πiY): **abierta**, ahora con amplitud completa; no es candidata. M30: sin cambio de estado; conserva los polos de 1/6.
