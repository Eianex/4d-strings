- **Eslabón de la ley:** la cadena entera «nuestros quarks → D = 4». **Decisión en 4D que cambia:** el 8 queda fuera con *todas* las condiciones a la vista, y la cadena se lee en un solo texto: este.
- **Impuesto:** cuatro premisas, P1 a P4. La cuarta es la que Astra pidió escribir: al tocarse, *cada lado hace su cuenta por separado*.
- **Deducido:** los lados 24 y 12, los topes 26 y 10, y D = 4 para un mundo con nuestros quarks.
- **Seguir o cerrar:** **cerrada con hipótesis.** Esta junta no se toca más. Si P4 cae, vuelve el hueco del 8.

# core-joints3: de los quarks al 4, en un solo texto

> **Nota del 31 de diciembre de 2026, integración 92.** **CORRECCIÓN, fila 9, 7, 5:** en dimensión impar no tiene mano un quark *casi a la velocidad de la luz*; quieto y con masa propia sí la tiene en 5 y 9 (R14961, R14963). Lista en vigor: tercera edición de [core-law](core-law.md), R14792.

> **Nota del 31 de diciembre de 2026, integración 91.** Lista en vigor: [core-law](core-law.md). **P4 se deduce en la clase covariante (R14782) y sigue impuesta fuera.** Que el quark sea una vibración hace falta también para el tope 10. El caso b > 0 existe: lo realiza una garganta con SU(16) (R14766).

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14700 a R14711. Primera salida guardada en [core_joints3.txt](../data/core_joints3.txt). El repaso final no lo ha leído nadie más.

## Una página para el propietario

**Palabras.** Una cuerda cerrada tiene dos *lados*. *Contenido*: el sitio de cada lado. *Portador*: la partícula que lleva una fuerza; el color tiene 8.

**La cadena.**

1. **Gravedad y relatividad.** Solo caben dos clases de lado: contenido 24 × 1 = 24, o 24 × 1/2 = 12.
2. **Sitio.** 24 + 2 = **26**. Con espín, 12 ÷ (1 + 1/2) = 8, y 8 + 2 = **10**. Son topes.
3. **El quark gira 1/2.** Hace falta un lado de 12: *como mucho 10*.
4. **La fuerza débil distingue al quark zurdo del antiquark zurdo.** Bajamos desde 10:

| Dimensiones | Por qué caen |
|---|---|
| 9, 7, 5 | no hay zurdos ni diestros |
| 10 y 6 | el antiquark tiene la misma mano que el quark, y sentiría lo mismo |
| 8 | las cargas no cuadran, y nada lo puede pagar |
| 3 y 2 | no hay ondas de gravedad que giren 2 |
| **4** | **cabe** |

**Lo que Astra pidió decir en voz alta.** El 8 cae porque el color no cabe en un lado de 12: hay sitio para 3 ÷ (1/2) = 6 portadores, y son 8. Para probarlo comparo portadores con gravitones y divido. *Eso solo vale si lo que no conozco es igual en las dos cuentas.* Yo lo daba por hecho. Ahora es una premisa:

> *Cuando las cuerdas se tocan, cada lado hace su cuenta sin mirar al otro. Lo demás es un factor igual para todas.*

**¿Se pone o se deduce?** *Se pone.* Sale sola en la escritura habitual de la supercuerda, donde el espacio es una pieza aparte. En general, no sé deducirla.

**La frase.**

> *Si la gravedad, las fuerzas y los quarks son vibraciones de una misma cuerda cerrada que interactúa poco, que se tocan en puntos sin que importe el camino, y cada lado gira, se empuja y hace su cuenta por separado, entonces un mundo donde la fuerza débil distingue a los quarks de los antiquarks de su misma mano, con tantos quarks como antiquarks zurdos y sin otra materia de color de una sola mano, solo puede tener 4 dimensiones.*

Se mira antes del Higgs y sin parejas espejo. *No explica el 4:* esos datos se midieron en cuatro dimensiones.

**Confianza.** *Demostrado a mano con hipótesis; los números, por código. Astra, otro modelo, dio varias reparaciones y ha leído este texto: no ve contraejemplo con estas condiciones. No ha revisado las referencias ni las dos premisas de partida, «floja» y «gira y se empuja».*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14700 a R14711, solo propuestas. Repaso final tras la lectura de Astra: secciones 1.1, 1.3, 3.2, 4 y 6. Programa: [core_joints3.py](../scripts/core_joints3.py), un segundo. No reclamo novedad. Sustituye, como texto de lectura, a core-whole, core-joints y core-joints2.

## 1. Lo que entra

### 1.1 Impuesto

- **P1. Una cuerda cerrada que interactúa poco a toda distancia.** Espacio plano y uniforme, aparte del interior. Probabilidades positivas. *Energías interiores separadas y un solo vacío* se siguen de «poco», de una fuerza que se siente y de un interior completo (R13141, R13147, R13149, R13225).
- **P2. La gravedad, las fuerzas y los quarks son vibraciones suyas, y se tocan en puntos.** Existen correladores completos W(z₁, …, z_m) en la esfera, antes de integrar, y llevar un punto alrededor de otro los deja igual.
- **P3. Cada lado gira y se empuja punto a punto.** El giro propio es una corriente local de peso 1 en cada lado; el empujón, una densidad local de peso 2. *El giro de un lado actúa solo, y sobre el espectro ya proyectado:* de una cuerda que existe salen cuerdas que existen.
- **P4. Cada lado hace su cuenta por separado.**
  - *(a) Antes de insertar nada:* W = U × (espacio y giro, lado 1) × (espacio y giro, lado 2) × (interior). U depende de los puntos y los momentos. **Es el mismo si cambio un portador por un gravitón con el mismo momento.** Basta que no sea cero en un abierto.
  - *(b) Al unir tres cuerdas sin masa:* con momentos complejos y estados interiores fijos, la amplitud es *un* producto A₁ × A₂. A₁ solo depende de lo que hay en el lado 1, con su inserción; A₂, del lado 2. **A₂ no cambia si cambio lo que va en el lado 1**, y al revés. *Se impone sobre el tensor completo de polarizaciones, antes de quedarse con una parte.*

**Consistencia (C).** Las sumas de cargas de las partículas sin masa cierran. Es lo que piden las probabilidades positivas con correcciones.

### 1.2 Observado, todo medido en 4D

- **O1.** Relatividad y gravedad; sus ondas giran 2.
- **O2.** Hay quarks. Giran 1/2, tienen mano y sienten el color, SU(3).
- **O3.** La débil, una SU(2), actúa sobre los quarks zurdos y sobre ningún antiquark zurdo.
- **O4.** Hay tantos quarks como antiquarks zurdos. *Basta que no haya más quarks.*
- **O5.** Con color y una sola mano, solo tripletes y antitripletes.

O3 a O5 se miran con la débil sin romper y sin contar parejas espejo.

### 1.3 ¿P4 se impone o se deduce? (R14700)

| Pieza de P4 | ¿Sale de P1 a P3? |
|---|---|
| Separar espacio y giro del interior | **sí, a mano,** en las cuentas de este texto. X es libre y el giro propio es so(n) de nivel 1: sus productos dan un solo canal, así que no hay suma de bloques |
| Que U sea común | **no.** La localidad no lo dice. Es el punto 1 de Astra |
| Que la unión sea un producto, (b) | **no.** Sin ella los dos lados podrían ir correlacionados |

**La clase donde sí se deduce.** Escritura covariante: superficie = fantasmas ⊗ (X, ψ) ⊗ interior, con G = ψ·∂X + G_int, y toda cuerda del espectro es un operador local de esa teoría completa.

1. Portador: e^(−φ) χₐ × ē·∂̄X e^(ikX). Gravitón: lo mismo con e·ψ en lugar de χₐ. *Llevan los mismos fantasmas y el mismo e^(ikX).* Con el operador local e^(2φ) en un punto auxiliar para que la cuenta no sea nula, U es la función de los fantasmas y de los momentos: **común**. *Es para cuatro cuerdas NS, imagen −1:* −4 + 2 = −2.
   - *Lema 2:* dos NS (−1) y dos R (−1/2) suman −3. El auxiliar es e^φ, que **no es local con R** (exponente 1/2) ni es un operador físico. No hace falta que lo sea: con NS su exponente es entero, 1. Llevo la NS alrededor de la R sin rodear el auxiliar, y en el cociente el auxiliar se va.
   - *Otra opción:* R en −1/2 y −3/2, con e^(2φ), que es local con todas. Pide justificar esa pareja externa; no la uso.
   - *Son identidades de correladores auxiliares, no amplitudes físicas.*
2. *Para la paridad (sección 4.1) no hace falta (b):* dar una vuelta entera solo al giro propio de un lado deja igual X, ψ, G_int y los fantasmas, y cambia de signo los espinores de ese lado. Es una simetría exacta de la unión.
3. *Para que g₁ y g₂ no se mezclen (4.2), tampoco:* el factor (ψ̃, ψ̃, χ̃) contiene ⟨χ̃⟩ o ⟨G_int χ̃⟩, y los dos son cero. El segundo, porque los pesos 3/2 y 1/2 son distintos.

Los puntos 2 y 3 evitan P4 (b) *en esos dos pasos*. **No demuestran el rango uno para cualquier terna.**

**Dónde falla «común».** *Después* de insertar G. Los gravitones reciben ψ·∂X; los portadores, además, G_int. Código, con tres fermiones libres y SU(2): el cociente vale 1 exacto antes de insertar, y después 22/21, 109/105 o 43/42 según el momento. *Por eso P4 (a) habla de antes.*

**Veredicto:** P4 queda **impuesta** en el enunciado. Dejaría de ser una premisa aparte si el paso 1 se cierra por el camino covariante (core-timelike2, en marcha) *y* su premisa 3 se lee como «teoría local completa».

## 2. Los dos lados y los topes

Notación: n = D − 2 direcciones transversales; a = coste; k = nivel del giro propio; c = contenido.

**S1. Solo hay dos clases de lado (R14463).** Dos empujones seguidos dan un giro (P3, O1). Probado sobre la vibración n-ésima, pide c = 24a y 2a + k + κ = 2, con κ ≥ 0. Un lado que gira una unidad sin usar posiciones gasta al menos 1/(2k). El gravitón gira 2 y cada lado da como mucho 1: es 1 + 1. Entonces k = 0 y a = 1, o bien k ≥ 1/(2a) y k ≤ 2 − 2a, o sea (2a − 1)² ≤ 0: a = 1/2, k = 1. Quedan **(a, k, c) = (1, 0, 24) y (1/2, 1, 12)**.
*Prueba completa:* [core-review11](core-review11.md), secciones 2 y 3.

*Otro camino:* cambiar P3 por «la cuerda es una superficie igual para todos, con una sola energía y ninguna regla de peso mayor que 2» (core-timelike). **Tiene un paso en reparación;** aquí no lo uso.

**S2. Topes.** Cada dirección ocupa 1 en el lado de 24, y 1 + k/2 = 3/2 en el de 12. Así n ≤ 24 y n ≤ 8. El interior del lado de 12 tiene contenido 12 − 3n/2.

**S3. El quark (O2)** gira 1/2. En un lado de 24 todo giro es entero. Hace falta un lado de 12: **D ≤ 10**.

## 3. Dos lemas sobre los portadores del lado de 12, en D = 8

n = 6. El lado de 12 tiene interior 12 − 9 = 3. Un portador *ordinario* de ese lado es un vector sin masa cuyo índice va en el lado opuesto. Allí gasta todo el coste. Su operador interior χₐ tiene pesos (0, 1/2): 0 en el opuesto, 1/2 en el suyo.

### 3.1 Lema 1: son fermiones libres y caben 6 (R14701)

**Polarizaciones (punto 2 de Astra).** Cuatro momentos sin masa que suman cero generan 3 dimensiones si s t u ≠ 0. Quedan 8 − 3 = **5** direcciones perpendiculares a *todos*; hacen falta 4. Con a, b, c, d ortonormales entre ellas:

    e₁ = (a + ib)/√2     e₂ = (a − ib)/√2     e₃ = (c + id)/√2     e₄ = (c − id)/√2

e_r ⊗ e_r es simétrico y sin traza: **un gravitón puro**. Solo e₁·e₂ = e₃·e₄ = 1; lo demás es cero. *Mi elección antigua, i ⊗ k con i ≠ k, mezclaba el gravitón con el campo de dos índices.* El caso nulo s t u = 0 se evita: basta un abierto de momentos. En la escritura transversal se eligen las dos direcciones de la luz dentro de las 3 de los momentos, y quedan las mismas 5.

**Prueba.**

1. *Una coordenada.* ‖L₋₁χ‖² = 0 en el lado opuesto, con normas positivas. χ no depende de esa coordenada.
2. *Cuatro portadores* con e_r en el lado opuesto; *cuatro gravitones* e_r ⊗ e_r con los mismos momentos. El lado opuesto da lo mismo en los dos: 1/w₁₂² w₃₄² con ∂X, o 1/w₁₂ w₃₄ con ψ̃. El lado propio del gravitón da 1/z₁₂ z₃₄. *Un término, sin ceros.*
3. *Cociente,* por P4 (a), donde U ≠ 0:

       W(portadores) / W(gravitones) = F_abcd(z) × z₁₂ z₃₄

4. *Un solo valor.* Sigo un lazo que empieza y acaba en el abierto. Las dos W vuelven a su valor (P2). Luego F también, y como es analítica, en todas partes. *El lazo puede cruzar ceros de U.*
5. *Forma.* Los pesos interiores no son negativos, así que F crece como mucho como 1/z en un choque: polos simples. Con peso 0 solo está el vacío. Lejos cae como 1/z₁. Queda fijada:

       F_abcd = δ_ab δ_cd / z₁₂z₃₄ − δ_ac δ_bd / z₁₃z₂₄ + δ_ad δ_bc / z₁₄z₂₃

   Es la de fermiones libres.
6. *Sitio.* Sumo a, a, b, b, con x = z₁₂z₃₄ / z₁₃z₂₄: N² + N(x² + x³ + …). La energía interior aporta N² x² / 2c, y todo lo demás es positivo: N²/2c ≤ N. **N ≤ 2c = 6.** ∎

*Lo mismo con las corrientes J_b del lado de 24, pesos (1, 0):* F tiene un solo valor y polos de orden 2 como mucho. Sale un álgebra de corrientes con nivel positivo.

### 3.2 Lema 2: con espín 1/2 en ese lado, caben 2 (R14702)

Sea S una cuerda sin masa que toma espín 1/2 del lado de 12: un quark, o un portador con espín en los dos lados.

1. Alrededor de S y su conjugada comparo dos gravitones e₁ ⊗ e₁, e₂ ⊗ e₂ con dos portadores χₐ, χ_b de polarización opuesta e₁, e₂. U y el lado opuesto son comunes.
2. ψ cambia de signo alrededor de un espinor. El cociente tiene un solo valor. **Luego χₐ también cambia de signo.**
3. *La función diagonal.* Pongo S en 0 y su conjugada en ∞. S tiene en ese lado peso interior h = 1/2 − 6/16 = **1/8**. Sea F_aa(z, w) la función de χₐ(z) χₐ(w) entre las dos.
   - √(zw) F_aa ya no tiene raíz: es una función racional de u = z/w.
   - En 0 y en ∞ está acotada. Un modo que baje 1 o más llevaría 1/8 a un peso negativo.
   - Solo tiene un polo, simple, en u = 1. Luego es A + B/(u − 1). El residuo da B = 1; cambiar z por w cambia el signo, y da A = 1/2:

         F_aa = (z + w) / (2 √(zw) (z − w)) = 1/(z − w) + (z − w)/(8w²) + …

4. *La energía de los fermiones.* T_χ sale de Σ χₐχₐ, que es par y local; no hace falta χ suelto. Un fermión libre da 1/(z − w) + 2(z − w) T. Luego **⟨T_χ⟩ = N/(16 w²)**: peso N/16 sobre S.
5. *Positividad.* Sea T′ = T_int − T_χ. Por la identidad de Ward, S tiene peso 1/8 − N/16 bajo T′. L′₁ anula S, porque bajaría 1/8 a un peso negativo. Entonces

       ‖L′₋₁ S‖² = 2 (1/8 − N/16) ≥ 0,   o sea   **N ≤ 2**. ∎

*Solo la diagonal queda fijada.* Para a ≠ b puede sobrar una matriz antisimétrica de modos cero; no se usa. (En general, N ≤ 10 − D.)

## 4. D = 8: el color va en un lado de 24

**Dos lados de 24:** no hay quarks. Quedan 24 + 12 y 12 + 12. Portadores posibles:

| Clase | Lado 1 | Lado 2 | Cuándo |
|---|---|---|---|
| g₁ | χ, interior 1/2 | vector de giro propio, o ∂X | siempre; N₁ ≤ 6 |
| g₂ | vector ψ | χ̃ (lado de 12, N₂ ≤ 6) o corriente J (lado de 24) | siempre |
| g′ | espinor, interior 1/8 | espinor, interior 1/8 | solo 12 + 12 |

### 4.1 La paridad: un número impar de g′ no se acopla (R14703, de Astra)

1. Tres momentos sin masa que suman cero cumplen pᵢ·pⱼ = 0: generan un plano nulo de dimensión 2. Con sus dos duales son 4 direcciones. **Quedan 8 − 4 = 4.** El grupo que deja quietos los momentos contiene S = Spin(4, C). *Código: dimensión 15, y so(4) es perfecta.*
2. Por P4 (b), la amplitud es A₁ ⊗ A₂. S gira los dos lados a la vez y la deja igual. Entonces cada recta es un carácter: A₁ → λ A₁, A₂ → λ⁻¹ A₂.
3. S es conexo y semisimple: no tiene caracteres. **λ = 1.** Cada lado es invariante *por separado*.
4. El −1 de S vale +1 en vectores y −1 en espinores. Con un número impar de espinores en un lado, A₁ = −A₁ = 0. ∎

**Bloques completos.** P4 (b) se impone sobre el tensor completo, antes de proyectar polarizaciones. Los g′ son el vector 6 dentro de 4 × 4 = 6 + 10. Proyectar primero *correlaciona* los lados y el paso 2 falla: tres vectores sí tienen un acoplo permitido. El bloque completo existe si P3 vale *sobre el espectro ya proyectado*, y así está escrita: el giro propio de un lado actúa solo, y de un estado de 4 × 4 salen los 16, con las mismas energías.

*Mi prueba antigua (tres gravitones fijan la inserción) se retira:* U depende de la clase de espín, y no decía nada de una terna con g′.

### 4.2 g₁ y g₂ no se mezclan (R14704)

1. Sea m_c el factor del lado 2 para (vector, vector, χ̃_c). En tres puntos hay *un solo* factor invariante, (e₁·p₂)(e₂·p₁). El otro candidato, e₁·e₂, no lo es: cambia si sumo p₁ a e₁. Los dos son **simétricos** al cambiar 1 por 2.
2. En «dos gravitones y un g₂» va con el factor de tres vectores del lado 1. Hay dos posibles, y los dos son **antisimétricos**.
3. Son bosones iguales: el total tiene que ser simétrico. Luego (tres vectores) × m_c = 0.
4. El primero no es cero: tres gravitones se acoplan. Luego **m_c = 0**.
5. Por P4 (b), *es el mismo m_c* con dos g₁ en vez de dos gravitones: cero. Al revés, igual. ∎

Usa polarizaciones independientes en cada lado: el multiplete tensor completo (gravitón, campo de dos índices y dilatón), que P3 da como en 4.1, con la misma lectura. *El código cuenta los factores, 1 y 2, y sus signos.*

### 4.3 El color no cabe en lados de 12 (R14705)

**Lema de álgebra (Astra, R14666).** Un álgebra compacta con una paridad cuya parte par es abeliana es una suma de su(2) y cargas sueltas. *Prueba línea a línea:* [core-joints2](core-joints2.md), 3.3. No contiene su(3).

- **24 + 12.** Las fuerzas son g₁ ⊕ g₂. En g₁ caben 6; el color tiene 8 y es simple: su parte en g₁ es cero. **Está entero en el lado de 24, con nivel k₃ > 0.**
- **12 + 12 sin g′.** Dos sumandos con 6 o menos. No cabe.
- **12 + 12 con g′.** Por el lema 2, N₁ ≤ 2 y N₂ ≤ 2; por 4.2 no se mezclan: la parte par es abeliana. Por 4.1 es una paridad. Por el lema de álgebra, no cabe.

Luego D = 8 solo puede ser 24 + 12.

### 4.4 La suma que no se paga (R14706)

1. *Un solo campo de dos índices, B.* Un índice gasta todo el coste en cada lado y el vacío interior es único. *Solo en 24 + 12:* con dos lados de 12 podría haber otro, y por eso se excluye antes.
2. En D = 8 entran 8/2 + 1 = 5 fuerzas en cada suma. Sea N el número de quarks zurdos que sienten la débil, *contados con su peso*: 1 por doblete, 4 por triplete débil (índice de Dynkin). Con solo dobletes es su número. Sea b = tripletes menos antitripletes, zurdos. Lo que multiplica a tr C³ es

       b (tr C² − p₁) / 144  +  N tr W² / 12

   C es el color, W la débil, p₁ la curvatura. Aquí se usan O3 y O5: ningún antiquark resta en el segundo término, y N > 0.
3. B paga un producto: (k₃ tr C² + k₂ tr W² − p₁) × α tr C³. Los escalares solo pagan términos con una carga suelta (R13006), y aquí no la hay.
4. **Si b = 0:** k₃ α = 0 y k₃ > 0, luego α = 0. Queda N/12 sin pagar. *Contradicción.*
5. **Si b < 0:** pide b k₂ = 12 N k₃. El quark ocupa el lado de 12. Allí N₁ ≤ 2 (lema 2), y un álgebra de 1 o 2 portadores es abeliana: *la proyección de SU(2) a ese lado es cero*. La débil está en el de 24 y k₂ > 0. No hace falta que sea un factor simple; puede ir dentro de una fuerza mayor o repartida entre varias de ese lado. Entonces b > 0. *Contradicción.*

Por O4, b ≤ 0. **D = 8 fuera.** ∎

## 5. Dimensión a dimensión

| D | Qué la quita | Usa |
|---|---|---|
| más de 26 | ningún lado tiene sitio: n ≤ 24 | P1, P3, O1 |
| 26 a 11 | el quark pide un lado de 12, y n ≤ 8 | P1, P3, O1, O2 |
| 9, 7, 5 (y 3) | en dimensión impar no hay mano | O2, espacio uniforme |
| 10, 6 (y 2) | la antipartícula conserva la mano: D/2 − 1 = 4, 2, 0 es par. Al quark zurdo que siente la débil le corresponde un antiquark zurdo que la siente | O3 |
| 8 | secciones 3 y 4 | P1 a P4, C, O1 a O5 |
| 3 y 2 | no hay onda de gravedad de giro 2: pide n ≥ 2 | O1 |
| **4** | *no se excluye:* 3 fuerzas en cada suma, 2 − 1 − 1 = 0 | – |

**Solo en el 8 trabaja P4.** P2, dicha de portadores y quarks, también. Las demás filas no las necesitan.

*Existencia:* no la demuestra. Hay cuerdas de D = 4 con tres familias a primer orden (M1, M50); ninguna con un vacío demostrado que dure (R12688).

## 6. Estado y lectores

*Otro modelo* = Astra. *Misma línea* = otro agente nuestro: una segunda derivación, no una revisión de fuera.

| Paso | Estado | Segundo lector |
|---|---|---|
| Energías separadas, un vacío | a mano | misma línea (R13225) |
| S1, dos clases de lado | a mano; código en casos | misma línea, y Astra con cinco avisos ya incorporados |
| Topes, dimensión impar | conocido | – |
| 10, 6 y 2, por la antipartícula | a mano | misma línea; Astra de acuerdo |
| Lema 1 | a mano; código para 2 y 6 | Astra, también en este texto: *correcto con P4 (a)*; suyas las polarizaciones |
| Lema 2 | a mano | atajo y pasos 3 a 5 de Astra, comprobados por mí: *dos lectores* |
| 4.1, paridad | a mano; código para el grupo | argumento de Astra, verificado por mí: *dos lectores*, con P3 y P4 (b) leídas como en 1.1 |
| 4.2, no se mezclan | a mano; código para los factores | Astra, también en este texto: *correcto*, con la misma lectura |
| Lema de álgebra | a mano; ejemplos exactos | de Astra, verificado por mí: *dos lectores* |
| 4.4, la suma en D = 8 | simbólico | misma línea, dos veces (R12780, R14166); Astra la da por buena; el índice y la proyección de SU(2), pedidos por ella |
| 1.3, dónde P4 se deduce | a mano | Astra, con la corrección del auxiliar e^φ ya puesta |
| P1 y P3 | impuestas | Astra *no* las ha revisado aquí |
| Referencias y resultados citados por su ID | – | *sin revisión independiente* en esta lectura |
| Este texto entero | – | Astra: *ningún contraejemplo con sus condiciones*. El repaso final no lo ha leído nadie |

## 7. Astra, punto por punto

| Punto | Respuesta |
|---|---|
| 1. U común y separación, impuestos | **correcto.** Es P4 (a), a la vista y en la frase. Basta un abierto. *Añado:* la separación sí sale de P1 a P3 en estas cuentas; U común, solo en la escritura covariante y antes de insertar |
| 2. Polarizaciones | **correcto, adoptado.** En D = 8 hay 5 direcciones y hacen falta 4 |
| 3. Paridad con Spin(4, C) | **correcto, adoptado.** Rango uno impuesto en P4 (b), bloques completos antes de proyectar |
| 4. Mismo factor del lado no tocado | **correcto, adoptado:** P4 (b). Los factores, contados: 1 simétrico, 2 antisimétricos |

## 8. Lo que la tumbaría y límites

- **Contraejemplo:** una cuerda con P1 a P4 en D = 8 y más de 6 portadores en un lado de 12, o un lado con otros números que lleve el gravitón. *No buscado en listas.*
- **Lo más débil:** P4 y P3. No conozco una cuerda cerrada débil que cumpla P1 a P3 y no P4; *tampoco la he buscado*.
- 4.1 y 4.2 usan tres partículas sin masa con momentos complejos, como es costumbre.
- Primer orden en la fuerza de la cuerda, salvo C.
- Que un solo B paga en producto es literatura, citada por R12780; no he abierto el original.
- El código comprueba números y grupos; *no comprueba P4*.
- **No dice:** por qué hay cuatro, ni 1/72 y 1/144, ni el 2 y el 3 de la operación, ni tres familias, tamaños o masas.
- *Ejecutado:* el programa de este informe y `ruff` sobre él. Ni pytest ni Lean. Ninguna fuente nueva abierta.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14700 | Locality alone does not give a common external factor: it is imposed (P4) for correlators before insertions, and follows in the covariant class ghosts x (X, psi) x interior; after inserting the supercurrent the ratio of carriers to gravitons depends on the momenta | symbolic, by hand; exact example by code |
| R14701 | In D = 8 four pure gravitons e_r x e_r, with polarisations orthogonal to all four momenta (five directions, four needed), divide four carriers of weights (0, 1/2): free-fermion function and N at most 6, given P4 | symbolic, by hand |
| R14702 | Under P4 a massless string with spin 1/2 from a side of content 12 makes its N carriers change sign around it, so N is at most 2 in D = 8 | symbolic, by hand |
| R14703 | Astra's parity: if the three-point amplitude of complete polarisation blocks is one product of two sides, Spin(4,C) in the stabiliser of three massless momenta in D = 8 makes each side invariant and an odd number of spinors on a side vanishes | symbolic, by hand; group checked by code |
| R14704 | With the same factor of the untouched side and independent polarisations, the two ordinary classes of carriers do not mix: the factor with two vectors and a scalar is unique and symmetric, the two with three vectors are antisymmetric | symbolic, by hand; counted by code |
| R14705 | Under P1 to P4 colour in D = 8 lies wholly on a side of 24 with positive level, and two sides of 12 are excluded | symbolic, by hand |
| R14706 | Under P1 to P4, with no more left quarks than left antiquarks, colour^3 x weak^2 stays unpaid in D = 8 | symbolic |
| R14707 | VERDICT: from the observed quark to D = 4 the chain is closed with hypotheses: four imposed premises (closed and weak; contact at points; local rotations and boosts of each side; each side counts separately), five observed facts; it links the quarks to D = 4 and does not explain the 4 | heuristic; symbolic pieces |
| R14708 | The premise of separate counting and that of point contact for forces and quarks are used only to exclude D = 8 | symbolic |
| R14709 | In the covariant class parity and non-mixing need no factorisation premise: a full turn of one side's own spin is an exact symmetry, and the inner one-point functions vanish; this does not prove rank one for every triple | symbolic, by hand |
| R14710 | Around a massless spin 1/2 string of inner weight 1/8 the diagonal function of a carrier is (z+w)/(2 sqrt(zw)(z-w)); the N carriers weigh N/16 on it and positivity of the rest gives N at most 2; off the diagonal a zero-mode matrix may remain | symbolic, by hand; expansion checked by code |
| R14711 | In the D = 8 sum N counts left quarks with the weak Dynkin index, and with at most two carriers on the side of 12 the projection of the observed SU(2) to that side is zero, so it need not be a simple factor | symbolic, by hand |

Dependencias: R14701 de R14700; R14702 de R14700 y R14710; R14705 de R14701 a R14704 y R14666; R14706 de R14705, R14711, R12780, R13006 y R14166; R14707 de R14463, R14706, R13001 y R13141. R14711 de R14702; R14712 a R14719 quedan libres.

**Correcciones:**

- **R14660:** el factor común y la separación no son parte de «encuentro local»; son P4. *Decía demasiado:* «parte de la definición de un fondo covariante» vale solo antes de insertar.
- **R14661:** polarizaciones i ⊗ k sustituidas por e_r ⊗ e_r. Prueba: R14701.
- **R14662:** su recuento «cuatro frases con un supuesto más dentro» se cambia por P1 a P4.
- **R14664:** enunciado igual, con P4. Prueba: R14702.
- **R14665:** retirada la prueba de la paridad; sustituida por R14703. La de no mezcla necesita R14704.
- **R14667 y R14500:** sustituidas por R14707. En R14500, «not closed» pasa a «closed with hypotheses».
- **R14501:** deja de ser conjetura en la forma de R14705; su prueba original, retirada.
- **R14502:** solo con lados 24 y 12.
- **R14503:** lo impuesto hoy es P1 a P4.
- **R14588:** J4 retirada; ver R14700.
- **R14663 y R14666:** sin cambio.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*, cadena cerrada con hipótesis.

## 10. Siguiente paso

Integrar este texto en lugar de los tres anteriores. Lo único que puede acortar la lista es core-timelike2: si cierra el camino covariante, P3 cambia y P4 deja de contarse aparte.
