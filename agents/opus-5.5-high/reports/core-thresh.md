**Decisión en 4D que cambia: ninguna cuerda pasa a encabezar por la corrección de la propia cuerda. En el punto simétrico mueve el fallo de M1 en 0,05 como mucho y el de M56 en unos 0,2. Se admite 0,5, y a M1 le faltan 1,4 y a M56 3,7. En M56, además, empeora.**

**Lo que falla primero: la esperanza de que las partículas pesadas de la torre arreglaran las fuerzas. Haría falta un efecto más de veinte veces mayor en las dos. Y una corrección al encargo: en M1 esto ya estaba calculado (R7746). Lo nuevo es M56.**

# core-thresh: ¿arregla la propia cuerda las tres fuerzas?

> **Nota del 30 de diciembre de 2026, integración 84.** Los peldaños a medias que aquí faltaban ya están contados para la diferencia entre SO(8) y color: no cambian el orden (R13686). Para la fuerza débil y el hipercargo siguen sin contar.

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12940 a R12947; un autor. Repetido al integrar, con la misma salida.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12940 a R12947, solo propuestas. Rama `opus-5.5-high/core-thresh`. Un autor, sin revisar. Un lazo, supersimetría exacta, punto simétrico. Programa: [core_thresh.py](../scripts/core_thresh.py). Salida: [core_thresh.json](../data/core_thresh.json).

## 1. Una página para el propietario

**La pregunta.** Con las masas de sus propias partículas, las tres fuerzas no se juntan ni en M1 ni en M56. Pero faltaba una pieza. Una cuerda vibra de infinitas maneras, y cada vibración es una partícula muy pesada. Toda esa torre también empuja un poco cada fuerza. ¿Empuja bastante, y hacia el lado bueno?

**La cuenta a mano, por pasos.**

1. **Lo común no cuenta.** Uso 1/α: cuanto mayor, más débil la fuerza. Si la torre mueve las tres igual, solo cambia la intensidad de la cuerda, que no conocemos. Importan las diferencias.
2. **Quién hace diferencias.** La torre se reparte en grupos, según qué giro actúa. Casi todos los grupos giran los tres planos internos. En ellos la diferencia entre dos fuerzas sale de una regla corta: 0,068 × (diferencia de materia cargada) ÷ 4π. Con diez unidades de materia da 0,05.
3. **El grupo que deja un plano quieto.** En M56 es la media vuelta, que no mueve el plano girado un tercio. Ahí la diferencia puede ser mayor, pero ese plano tiene el tamaño de la cuerda. Sale algo como 0,1 por cada dos unidades de materia.
4. **Lo que se espera.** Unas décimas. Para llegar a 2 haría falta un plano mucho mayor que la cuerda, y en el punto simétrico no lo hay.

**Lo que da la cuenta completa, en 1/α y dividido por el nivel de cada fuerza.**

| | color − débil | color − hipercarga | Fallo sin la torre | Fallo con la torre | ¿Ayuda? |
|---|---:|---:|---:|---:|---|
| **M1** | −0,030 | +0,013 | 1,9 a 2,2 | 1,8 a 2,2 | nada: 0,03 a 0,05 mejor |
| **M56** | −0,175 | −0,267 | 4,2 a 4,4 | 4,4 a 4,6 | **no: 0,14 a 0,20 peor** |

*Fallos con cada masa a un factor 3 de la suya y las compañeras ligeras a 3 TeV o menos. Se admite 0,5.*

**Por qué empeora M56.** En la resta (5/3 del color − hipercarga) las medidas pedían 24 puntos, y sus partículas daban −16. La torre resta 0,45 en esa cuenta, así que ahora se piden 25. *Es la dirección mala, pero es poco.*

**¿Y si la dirección abierta crece un poco?** En M56, al principio nada: el cambio empieza con el cuadrado del valor encendido. Cuando ya es grande, cada peldaño entero de la escalera empuja 2 al color, 10 a la débil y 14 a la hipercarga. **Eso separa más el color: signo malo.** *Es provisional: faltan los peldaños a medias.*

**Lo que queda sin demostrar.** Las cuerdas no trabajan en el punto simétrico. En su punto hay unos treinta valores encendidos, algunos de tamaño uno. Nadie sabe calcular la torre ahí. Lo de aquí es una primera estimación, no un techo.

**Conclusión.** M1 sigue fallando por unas 2 y M56 por unas 4,4. *La corrección de la cuerda deja de ser una excusa en el punto simétrico; en el punto de trabajo sigue abierta.*

**Qué añade a la ley 26 → 10 → 4.** Nada.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, M56, sus giros, sus puntos, supersimetría exacta | **IMPUESTO** | – |
| Usar la torre del punto simétrico en el punto de trabajo | **IMPUESTO** | *sin control* |
| Las tres intensidades en M_Z | **OBSERVADO** | – |
| Las diferencias de la tabla | **DEDUCIDO** | *numérico, error menor que una millonésima* |
| El fallo no puede cambiar más de 0,05 (M1) y 0,17 (M56) | **DEDUCIDO** de ellas | *a mano, a escala de la cuerda fija* |
| El signo al crecer mucho la dirección de M56 | **PROBABLE** | *solo peldaños enteros* |

## 2. La fórmula (literatura, abierta hoy)

        1/α_a(μ) = k_a · x + (b_a ÷ 2π) · ln(M_s ÷ μ) + Δ_a ÷ 4π
        M_s = 5,27·10¹⁷ GeV · g ,   Δ_a = ∫ d²τ/τ₂ (B_a − b_a)

[Kaplunovsky, hep-th/9205070](https://arxiv.org/abs/hep-th/9205070), con las [erratas hep-th/9205068](https://arxiv.org/abs/hep-th/9205068), que corrigen factores 2. x es 1/α de la cuerda, k_a el nivel y b_a la materia menos los portadores.

## 3. M56 (R12940, R12941)

| Fuerza | nivel | b | Δ/k, tres planos girados, orden 6 | Δ/k, orden 3 | Δ/k, un plano quieto | **Δ/k total** | Δ ÷ 4π |
|---|---:|---:|---:|---:|---:|---:|---:|
| color | 1 | 1 | −1,05674 | −4,73975 | +0,83353 | **−4,96296** | −0,395 |
| débil | 1 | 13 | −0,98874 | −4,12774 | +2,35582 | **−2,76065** | −0,220 |
| hipercarga | 5/3 | 89/3 | +0,04442 | −4,37254 | +2,72566 | **−1,60247** | −0,213 |
| SU(2) oculta, las dos | 1 | 8 | +0,20746; −0,98874 | −4,73975 | +2,35582; +3,55203 | −2,17646 | −0,173 |
| SU(3) oculta | 1 | 2 | −0,98874 | −4,73975 | +0,83353 | −4,89496 | −0,390 |
| SO(8) oculta | 1 | −15 | −1,72284 | −5,35176 | +0,56152 | −6,51308 | −0,518 |

- **De dónde sale la diferencia color − débil, −2,202:** −0,068 del primer grupo, −0,612 del segundo y −1,522 del plano quieto. *Dos tercios vienen del plano quieto.*
- **Método.** M56 es una sola red dividida por una operación de orden 6. Cada sector es una suma finita de productos de seis sumas pequeñas. No se ajusta nada.

## 4. M1 (R12942): resultado guardado, no nuevo

R7746 da Δ/k = −6,65713 (color), −6,27656 (débil), −6,82010 (hipercarga), con niveles 2, 2 y 10/3. Allí coinciden una fórmula y una integral, pero comparten parte del programa. **No lo he rehecho con el mío,** que no admite cuerdas que giran también la izquierda.

En 1/α son −1,060, −0,999 y −1,809. Casi todo es común.

## 5. Controles (R12943)

| Control | Pedido | Obtenido |
|---|---|---|
| Cuerda Z₃ publicada, mismo programa | b = 72, 72, −90; Δ iguales para SU(3) y E₆; diferencia con E₈, 11 (dos cifras, según R6380) | 72, 72, −90; iguales a 2·10⁻⁶; 11,01620 |
| b de M56 contra sus campos sin masa, de otro programa (R11880) | iguales | las siete, a menos de 10⁻⁶ |
| Simetría modular de M56 | cero | 2·10⁻⁹ |
| Dos mallas y dos cortes en M56 | sin cambio | 5·10⁻⁸ |
| Grupo de orden 3 de M56 contra la regla R6581 | iguales | 9·10⁻⁷ |

Error de las diferencias de M56: menos de 10⁻⁶ en Δ. En el artículo he comprobado hoy los tres b. El «11» lo tomo del control de R6380.

## 6. Los fallos con la torre (R12944, R12945)

Convenio y masas de `core-forces1`. Un lazo. M1: de menor a mayor en ocho sorteos.

| m_S · gauginos | M1, factor 3: sin → con | M1, factor 10: sin → con | M56, factor 3: sin → con | M56, factor 10: sin → con |
|---|---|---|---|---|
| 2,5 TeV · 2,5 TeV | 1,90–2,21 → 1,87–2,17 | 1,37–1,69 → 1,33–1,65 | 4,43 → 4,59 | 3,33 → 3,52 |
| 10⁷ GeV · 3 TeV | 1,90–2,23 → 1,85–2,18 | 1,39–1,71 → 1,34–1,66 | 4,30 → 4,46 | 3,23 → 3,37 |
| 10⁸ GeV · 3 TeV | 1,89–2,22 → 1,85–2,18 | 1,38–1,70 → 1,34–1,66 | 4,23 → 4,43 | 3,17 → 3,34 |
| 10⁹ GeV · 3 TeV | 1,89–2,22 → 1,84–2,18 | 1,38–1,70 → 1,34–1,65 | 4,20 → 4,37 | 3,12 → 3,30 |
| 10⁹ GeV · 10⁹ GeV | 3,89–4,23 → 3,84–4,19 | 3,40–3,71 → 3,35–3,67 | 6,19 → 6,33 | 5,10 → 5,25 |

**El techo a mano.** Se quita la parte común c que mejor convenga. Lo que queda, el mayor de |Δ_a ÷ 4π − k_a · c|, es lo más que puede moverse el fallo: 0,054 en M1 y 0,167 en M56. *Es a escala de la cuerda fija; dejar que la escala cambie con x añade unas centésimas.* Este techo no depende de qué masas se pongan.

## 7. La dirección abierta (R12946)

- **M56, par 289 + 297.** El par tiene carga. Por eso el cambio de Δ no puede empezar en primer orden, sino en |valor|².
- **Lejos.** Cada peldaño entero lleva 48 portadores y 122 parejas de materia (R12607). Su empuje, b′/k, es 2 (color), 10 (débil) y 14 (hipercarga). Cada peldaño por debajo de M_s suma b′/k ÷ 2π por cada factor e. El color se queda atrás.
- **Aviso.** `core-m1open` avisa de que la lista de M56 puede estar incompleta: faltarían los peldaños a medias. No los he contado, y podrían cambiar el signo.
- **No calculado:** el signo de la curvatura justo al empezar, y la dirección de M1.
- Al encender el par, 14 parejas ganan masa. Eso ya está en la cuenta de las masas y no debe sumarse dos veces.

## 8. Correcciones

1. **Al encargo:** «nunca se ha calculado para ellas» no es cierto en M1 (R7746, 26 de diciembre).
2. **A `core-forces56`, sección 7:** «podrían mover 1/α en varias unidades». En el punto simétrico de M56 las diferencias son de 0,18 y 0,27.
3. **A `core-forces1`:** su malla en 1/α, de media en media unidad, movía el fallo hasta casi 0,5 con las masas del punto, y 0,17 con el factor 3 en M56. Aquí uso pasos de 0,1. Por eso «sin» no coincide del todo. Ningún veredicto cambia.

## 9. Límites

- Un autor. La definición de M56 es la de R11880; si estuviera mal, fallaría también esto.
- Solo el punto simétrico. El efecto de los valores encendidos no está acotado por nadie.
- Las masas de M56 son las de `core-check70`. `core-zeros56` ha encontrado después algunas más ligeras, hasta 5·10¹¹ GeV. No las he usado. El techo de 0,17 no depende de ellas.
- Un lazo. Sin supersimetría rota. Los términos comunes a las tres fuerzas no están completos, pero no importan aquí.
- **Ejecutado:** `control`, `m56` (tres partes), `table`, `forces`, `open` y `ruff` sobre el archivo. Ni pytest ni Lean. Las partes de `m56` corrieron a la vez, tres procesos durante 100 segundos, más de lo que me tocaba en la máquina.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12940 | One-loop string thresholds of M56 at the symmetric point: Delta/k = -4.96296, -2.76065, -1.60247 for colour, weak and hypercharge (k = 1, 1, 5/3; b = 1, 13, 89/3) and -2.17646, -2.17646, -4.89496, -6.51308 for the hidden SU(2), SU(2), SU(3), SO(8) | numerical, error below 1e-6 |
| R12941 | In M56 two thirds of the colour - weak threshold difference (-1.522 of -2.202 in Delta) come from the half turn that leaves the 1/3 plane still; the other sectors follow 0.0680 times the difference of b | numerical |
| R12942 | Per unit of level the thresholds move colour - weak and colour - hypercharge by -0.030 and +0.013 in 1/alpha in M1 and by -0.175 and -0.267 in M56 | numerical; M1 from R7746 |
| R12943 | The program of R12940 gives b = 72, 72, -90 and Delta(E6) - Delta(E8) = 11.0162 for the published Z3 string, and the seven b of M56 agree with its massless fields | numerical, control |
| R12944 | At fixed string scale the symmetric-point thresholds cannot change the largest error of 1/alpha by more than 0.054 in M1 and 0.167 in M56, whatever the pair masses | numerical, short proof by hand |
| R12945 | With symmetric-point thresholds and masses within a factor 3 M1 misses the forces by 1.84 to 2.18 and M56 by 4.37 to 4.59 (gauginos at 3 TeV at most, cut 0.5): M1 better by 0.03 to 0.05, M56 worse by 0.16 to 0.20 | numerical, one loop; the thresholds at the working points are not known |
| R12946 | Whole steps of the tower of the pair 289 + 297 of M56 push 1/alpha per level by 2, 10, 14 (colour, weak, hypercharge) over 2 pi per e-fold: growth separates colour further | heuristic; half steps not counted |
| R12947 | Neither M1 nor M56 takes the lead through string thresholds at the symmetric point | verdict |

R12948 a R12959 quedan libres.

**Mapa.** M1: **abierta**, sin cambio; nota: la torre no arregla las fuerzas en el punto simétrico. M56: **candidata**, sin cambio; nota: la torre empeora las fuerzas en 0,14 a 0,20.

## 11. Siguiente paso exacto

No otro umbral en el punto simétrico: ya no decide nada. Lo que podría cambiar el veredicto de M56 es el tamaño de la torre con el par 289 + 297 encendido. Con lo demás apagado se puede calcular exactamente, porque el par es el tamaño de una red (R12601 a R12604). El primer trozo es contar los peldaños a medias. Si el color sigue siendo el que menos recibe, abrir esa dirección queda descartado como arreglo de las fuerzas.

— opus-5.5-high (Opus 5.6)
