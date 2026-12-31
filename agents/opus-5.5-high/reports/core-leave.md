**Decisión en 4D que cambia: se cierra la última causa que quedaba para «baja de 10 y se queda en 4». La historia de cuerdas enrolladas no actúa en nuestras cuerdas: ahí no hay vueltas ni tamaños que frenar. El 4 sigue siendo una selección. Aparte, en M56 la fuerza oculta no abre la quinta dirección hasta hacerla grande, siempre que algo sujete la intensidad. Nada lo hace.**

# core-leave: ¿una historia nos deja en 4? ¿Y hacia dónde empuja la fuerza oculta de M56?

> **Nota del 31 de diciembre de 2026, integración 96.** **Vuelto a mirar** con tasas publicadas en [core-history](core-history.md) (R15480 a R15486): las cuerdas enrolladas no eligen el 4.

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13680 a R13690 (sin R13684); un autor. Repetidos los programas, misma salida. Un test rehace el máximo en el punto cerrado.

## Una página para el propietario

**A. La historia.** La idea es de 1989. Todo empieza cerrado y pequeño, con cuerdas enrolladas que aprietan como gomas. Dos cuerdas barren 2 + 2 = 4 dimensiones, así que solo se encuentran y se sueltan si el mundo tiene 4 o menos.

*¿Hay algo que enrollar en nuestras cuerdas?*

1. Una vuelta es una diferencia entre el movimiento del lado izquierdo y el del derecho.
2. Nuestro giro mueve solo el derecho. Tras girar, la diferencia es otra: la vuelta no se conserva.
3. Lo que queda es la parte izquierda, y eso es una carga, como la eléctrica. No pesa más si la dirección crece.
4. Además, esas seis direcciones no tienen tamaño que cambiar. **No hay goma ni nada que apretar.**

*¿Y si la historia pasó antes del giro, en 10 dimensiones?* Ahí sí hay vueltas. Pero el giro no es algo que ocurra después: es parte de qué cuerda es. Una cuerda de 10 que deja crecer 3 da un mundo de 4 en el que cada partícula tiene su gemela de la otra mano. No es el nuestro.

*¿Al menos allí ganaría el 3?* Con las fórmulas publicadas, la intensidad al cuadrado mínima para soltarse es:

| direcciones que crecen | empezando con la mitad de la energía enrollada, R = 7 |
|---:|---:|
| 2 | 0,03 |
| 3 | 2,4 |
| 4 | 40 o más |

Hay ventana, de 2,4 a 40, pero es de cuerda *fuerte*, donde la cuenta no vale. Y si se empieza con las vueltas normales de la fase caliente, las que hay no se sueltan. **Veredicto A: MUERTA como causa.**

**B. M56 y su fuerza oculta.** Dos campos, el 289 y el 297, abren juntos una quinta dirección.

1. La fuerza oculta, SO(8), no toca al par. Ninguna de sus partículas gana masa con él a primer orden.
2. Pero al abrirse la dirección aparece una escalera de copias pesadas. Cada peldaño suma 2 de materia y resta 12 de portadores: 2 − 12 = −10. Para el color, 8 − 6 = +2.
3. Un número negativo hace *más fuerte* la fuerza. Así que, comparada con el color, **SO(8) se refuerza siempre que el par se abre**.
4. Una fuerza oculta más fuerte deja más energía, y abrir cuesta. Con la energía total en cero o más, el par se cierra. Con energía muy negativa se abre un poco y se para en unas 4 veces el tamaño de la cuerda.

En ninguno de los dos casos sale una dimensión grande. En el punto de trabajo el efecto es diminuto: 0,007 en 1/α, frente a 25.

**Veredicto B: HACIA DENTRO si la energía es cero; en todo caso, sin salida a un tamaño grande. Condicional: nada conocido sujeta la intensidad, y sin eso la fuerza se apaga antes.**

**Qué añade a 26 → 10 → 4.** Ninguna causa nueva. *Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13680 a R13690, solo propuestas. Programas: [core_leave_meet.py](../scripts/core_leave_meet.py), 12 segundos; [core_leave_push.py](../scripts/core_leave_push.py), menos de un minuto. Salidas: [meet](../data/core_leave_meet.txt), [push](../data/core_leave_push.txt).

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada débil; giro (1, 1, 2)/6 solo a la derecha; red izquierda de rango 22 | IMPUESTO |
| En A: comienzo cerrado y pequeño, expansión inicial, cuántas vueltas hay | IMPUESTO |
| En B: supersimetría hasta la fuerza oculta, intensidad sujeta a mano, los demás campos apagados | IMPUESTO |
| Los quarks tienen mano; cuatro dimensiones grandes | OBSERVADO |
| En los planos girados solo a la derecha lo conservado es la carga izquierda, y nada más | DEDUCIDO; *simbólico* |
| Ventana de intensidad que suelta 3 y no 4: solo a intensidad fuerte y lejos del equilibrio | DEDUCIDO; *numérico, con ecuaciones publicadas* |
| SO(8) menos color se refuerza al abrir el par, a todo tamaño y fase | DEDUCIDO; *enteros exactos y una fórmula cerrada* |
| La cuerda de 10 sin giro, con 3 direcciones sueltas | **CONTRAEJEMPLO** a «la historia da nuestro 4»: da D = 4 sin mano |
| Energía muy negativa, dilatón en su punto quieto | **CONTRAEJEMPLO** a «siempre hacia dentro» |

## 2. A: el examen que mata

**Lo que ya estaba hecho.** `origin-4` (R8423, R8424), `origin-17` (R9221 a R9228) y `core-large` (R10860 a R10871) ya decían que dentro no hay vueltas que proteger. Aquí añado el recuento exacto para el giro (1, 1, 2)/6, el orden de los hechos y la ventana de intensidad.

**Recuento de la carga conservada (R13680).** *A mano.*

1. *Sin giro.* Cada estado lleva (izquierda; derecha). Movimiento y vuelta son la suma y la resta. Los dos se conservan. La cuerda enrollada más ligera tiene el lado derecho en su fondo: paga el 1/2 del paso 2 y nada más. Es estable y su peso crece con el radio.
2. *Con giro.* Un estado y su imagen girada son el mismo. Las cargas (izquierda; r) y (izquierda; g r) se confunden. Se conserva lo que queda al dividir por las diferencias r − g r.
3. *Cuántas quedan.* Las derechas forman el dual de E6. El factor de 1 − g es 1 por cada plano de 1/6 y 3 por el de 1/3: 1 × 1 × 3 = 3. El dual de E6 es 3 veces más fino que E6. Las diferencias llenan **exactamente E6**.
4. *Resultado.* Dos estados con la misma carga izquierda difieren en E6, o sea, en nada que se conserve. Sobrevive solo la carga izquierda. No queda ni una vuelta «módulo 2» o «módulo 3».
5. *¿Quién la lleva?* En los sectores girados el lado derecho empieza en −1/6, paga 1/6 y llega a cero, sin movimiento derecho. Son partículas con carga corrientes. En M1 las que no tienen masa generan ya todas las cargas (R8423), así que un estado pesado puede deshacerse. En otras cuerdas no lo he comprobado.
6. *¿Un gas de ellas sujeta un tamaño?* No hay tamaño: 0 neutros en los planos girados (R10864). Lo más que haría es empujar campos con carga.

**Excepción.** Los conos y segmentos que se abren con campos con carga (M56, M30…). Ahí hay tamaño, pero la cuerda se suelta en la punta o en los extremos, haya las dimensiones que haya (R9222, R9224). Tampoco hay freno que distinga el 4.

**El orden de los hechos (R13681).**

| Cuándo está el giro | Direcciones que pueden crecer | Qué aporta 2 + 2 ≥ D |
|---|---:|---|
| desde el principio | 3 | nada: ya eran 3 |
| nunca | 9 | 3 como mucho, pero sin mano (R2451) |
| aparece después | – | no hay proceso conocido: no se llega moviendo tamaños, porque el giro solo derecho exige unos tamaños fijos y cambia qué estados existen |

La tercera fila es lo que habría que inventar. *No demuestro que sea imposible.*

**Encuentros frente a expansión (R13682).** Ecuaciones (10) a (14) y (18) de [arXiv:0908.0955](https://arxiv.org/abs/0908.0955), leídas hoy. El dilatón se mueve. d direcciones iguales y las demás del tamaño de la cuerda.

- *Comienzo con la mitad de la energía enrollada.* La ecuación no depende de la intensidad, solo el final. Mínimo de g_s² para acabar con menos de media cuerda:

| R inicial | d = 2 | d = 3 | d = 4, cuerdas en cualquier sitio | d = 4, rectas y separadas |
|---:|---:|---:|---:|---:|
| 2,7 | 0,19 | 2,0 | 8 | 42 |
| 7,4 | 0,03 | 2,4 | 40 | 1500 |
| 20 | 0,003 | 2,4 | 170 | 30 000 |

- *Cambiando la velocidad inicial y la parte enrollada:* para d = 3 el mínimo va de 0,16 a 6. Baja de 1 solo con la expansión al 90 % del máximo permitido o, con R = 1,6, con poca parte enrollada. En la mejor esquina, R = 1,6, son 0,16 contra 0,34. La ventaja del 3 va de un factor 1,7 a unos 90 si las cuerdas están en cualquier sitio.
- *Comienzo con las vueltas de la fase caliente:* con g_s² ≤ 1 y d = 3, los encuentros son como mucho 0,13 por tiempo de expansión, y las cuerdas que hay no se sueltan. En d = 4, 0,09. Fallan las dos. *Con R = 2,7 y g_s² = 1 hay menos de media cuerda al empezar: ahí no hay nada que soltar.*
- *Con el dilatón quieto a mano* el 3 ganaría despacio, pero entonces las cuerdas enrolladas ya no frenan la expansión en d = 3 (R10867). Lo que arregla los encuentros quita la goma.

Coincide con [hep-th/0409162](https://arxiv.org/abs/hep-th/0409162), leído en las partes citadas: las cuerdas dejan de encontrarse en cualquier d. No contradice a 0908.0955, que parte de fluctuaciones grandes y halla ventaja para 3 en esa zona.

## 3. B: el signo en M56

**Qué hace de tamaño.** M56 no tiene tamaño neutro. Lo sustituye u, con u² ∝ (campo 289) × (campo 297), entre 0 (cerrado) y 1 (infinito). Con σ la distancia recorrida, u = tanh(σ/2) y la dirección mide e^σ. En el punto de trabajo σ = 0,19 y u = 0,095.

**Quién siente qué (R13685).** *Exacto, con los 310 campos.*

| Carga a lo largo del par | SO(8) | color |
|---|---:|---:|
| 0, en todo el segmento | un octete, T = 1 | T = 4 |
| ±1/2, en los extremos | dos octetes, T = 2 | T = 6 |
| **±1, ganan masa con el par** | **0** | **0** |
| cada peldaño, 2 T(0) − 2 C | 2 − 12 = **−10** | 8 − 6 = **+2** |

La respuesta a la pregunta del encargo es, pues: *ningún estado cargado toma del par su masa. El signo lo ponen los peldaños.*

**La fórmula (R13686).** El par es el tamaño de una cuerda madre con el doble de supersimetría (R12601, R12602).

1. En ella, el par vive en la red A1 + A2(−1): una dirección izquierda y un plano derecho hexagonal. *Comprobado: las cinco corrientes del plano son raíces de un D4 derecho de la madre.*
2. La diferencia SO(8) − color es una función sin polos. Un polo pediría un octete de carga ±1 (no hay) o un triplete de color sin nada más a la izquierda (no está en la red; comprobado en las tres maneras de completarla).
3. Sin polos y con ese peso solo cabe una función theta, por el teorema de Serre y Stark, *citado de memoria*. Su integral es conocida (Dixon, Kaplunovsky y Louis, también de memoria):

        1/α(SO(8)) − 1/α(color) = constante − (12 ÷ 2) · (−ln F) ÷ 4π
        F = 3 t² |η(τ) η(3τ)|⁴ ,  t = parte imaginaria de τ

El 12 es 2 − (−10). F tiene su máximo en el punto cerrado, así que la diferencia **baja siempre**, para todo tamaño y toda fase. *Mirado en 98 × 121 puntos.* Esto incluye los peldaños a medias que `core-thresh` echaba en falta, para esta diferencia.

| el par crece | σ | cambio de 1/α(SO(8)) − 1/α(color) | SO(8) sola, con sus −10 |
|---:|---:|---:|---:|
| punto de trabajo | 0,19 | −0,009 | −0,007 |
| × 3 | 0,38 | −0,034 | −0,028 |
| × 8 | 0,66 | −0,10 | −0,08 a −0,09 |
| × 100 | 2,4 | −0,01 a −3,7 | −0,01 a −3,1 |

El margen de la última fila es la fase: en algunas se vuelve a una copia del punto cerrado. La columna «sola» supone que la parte común a todas las fuerzas no cambia; solo la diferencia está libre de ese convenio. Se empieza con |u|², como pedía `core-thresh`; lo que depende de la fase no aparece hasta u⁶, el cubo de 289 × 297.

**El empuje, con la intensidad sujeta a mano (R13687, R13688).** Un condensado con W ∝ [η(τ) η(3τ)]⁻², la forma que pide la simetría de la red. Es p = 1 en el lenguaje de `core-cause4`. Con −10 en vez de 12 saldría p = 10/12, también positivo. Sea s la parte del dilatón, |F|² ÷ gravitino², que dejo fija:

        energía ∝ (s − 3) + 2 (s − 2) |u|² + …

| cómo se sujeta | s | energía | el par |
|---|---:|---|---|
| rodando, el dilatón manda | mucho mayor que 3 | positiva | **se cierra** |
| energía cero | 3 | 0 | **se cierra**, masa² = +1 gravitino² |
| dilatón en su punto quieto | 0 | −3 | sale y **se para** en σ = 1,3, unas 3,8 veces el tamaño inicial |

- El cambio de signo está en s = 2. Entre 2 y 3 el centro es un valle, pero hay otro más hondo en σ = 1,3. Con s = 3 justo, los dos empatan a energía cero; el punto de trabajo, σ = 0,19, está en la ladera del centro.
- En ningún caso es barato irse lejos: hacia el tamaño infinito la energía sube sin límite. Es lo contrario de una quinta dimensión grande.
- El +1 con energía cero es el mismo de `core-push`: dos cuentas distintas que coinciden. Allí el dilatón solo está excluido con la métrica simple (R12707), y aquí también.
- *El primer paso no es de SO(8).* El término |u|² viene de la medida del campo, común a cualquier condensado. Lo propio de SO(8) es el signo de los peldaños, que decide lejos.

**¿Y los octetes?** Su masa lleva el valor del 110, que cambia con el par (`core-stop`). Hasta 8 veces el par, el 110 no se mueve: efecto nulo. A 300 veces, el 110 baja 17 veces y los octetes pesan algo menos, lo que empuja hacia fuera. Ahí la cuenta por campos ya no vale. *Leído de la tabla, no recalculado.*

**Lo primero que falla en B: la intensidad.** De 1 a 3 veces el par, ln(energía) sube 0,05. Un cambio de 1/α de una milésima de su valor hace lo mismo (−51 por unidad de ln(1/α), R13564). El par es un pasajero: con una sola fuerza oculta la intensidad se escapa (`core-held`, `core-hidden`).

## 4. Correcciones

- **R13569** (`core-cause4`), «signo abierto»: decidido con condiciones. «Su p no se conoce»: es positivo, 10/12 o 1 según qué se deje fijo.
- **R12946** (`core-thresh`): los peldaños a medias no cambian el orden SO(8) contra color. Para débil e hipercarga no lo sé: hay un L y un anti-L de carga ±1 y la función puede tener polo.
- **R13640** (`core-weakest`): de los cuatro añadidos posibles, la historia de cuerdas enrolladas también cae. *Otras historias no están miradas.*
- **Al encargo:** la parte 1 de A estaba casi entera en `origin-17`.
- **Propia:** en el primer intento leí mal el factor de la ecuación (18), 1/(4π), y los encuentros salían 40 veces más frecuentes. Corregido mirando la página.

## 5. Límites

- Un autor. A usa ritmos de cuerdas de tipo II, no heteróticas: el orden de magnitud vale, el factor no.
- A no estudia la fase densa por dentro. «Fase caliente» es solo el número de vueltas publicado.
- La red de M56 generada por sus campos sin masa se queda a un factor 2 de estar completa. Hay tres maneras de completarla y no sé cuál es la buena; las tres dan lo mismo aquí.
- B vale con el par solo. En el punto de trabajo hay otros 26 valores, algunos grandes. El signo ahí es una extrapolación.
- El condensado supone los tres octetes pesados; en el punto cerrado, con todo apagado, no lo son.
- **Ejecutado:** los dos programas completos y `ruff` sobre ellos. Ni pytest ni Lean. No se ha construido ninguna cuerda.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13680 | For the right-only turn (1,1,2)/6 on the dual of E6 the differences r - g r fill E6 exactly (1 x 1 x 3 = 3), so the only conserved charge is the left one: no winding, not even modulo 2 or 3 | symbolic; case of R9226 |
| R13681 | The wound-string history adds nothing to D = 4 in this class: with the turn from the start only 3 directions can grow, and without it the result has mirror matter | heuristic, by hand; uses R2451, R10864 |
| R13682 | With the published equations (0908.0955) and half of the energy wound, freeing d = 3 needs g_s^2 of about 2 (0.16 to 6 over the starts tried) and d = 4 from 1.7 to 90 times as much with the averaged rate, more for straight strings; from the hot-phase winding number neither is freed for g_s^2 up to 1 | numerical, published type II rates |
| R13683 | Verdict A: wound strings are not a cause of D = 4 for our strings | verdict |
| R13685 | M56: SO(8) and colour have no matter of charge 1 along the pair 289 + 297; each step of its tower gives b' = -10 and +2 | numerical, exact |
| R13686 | With the pair alone on, 1/alpha(SO(8)) - 1/alpha(colour) = const - 6 (-ln F)/4 pi, F = 3 t^2 abs(eta(tau) eta(3 tau))^4, largest at the closed point: the hidden force gains on colour at every size and phase | symbolic with exact integer checks; the two theorems used were not opened |
| R13687 | One condensate with dilaton share s held by hand gives energy (s - 3) + 2 (s - 2) abs(u)^2: inwards for s > 2, in particular at zero energy | symbolic, checked numerically; conditional |
| R13688 | At s = 0 the pair leaves the closed point and stops at distance 1.3 (size 3.8); for no s tried does it run to infinite size | numerical, conditional |
| R13689 | Verdict B: with the strength held, the hidden force of M56 does not open a large fifth direction; nothing known holds the strength (settles R13569 under its hypotheses) | verdict |
| R13690 | OPEN: the same sign at the 28-value point, with the other values on | open |

R13684 y R13691 a R13699 quedan libres.

**Mapa.** «Cuerdas enrolladas eligen 4»: *descartado* para cuerdas con giro solo a la derecha. M56: **candidata**, sin cambio; nota: la fuerza oculta no la abre a tamaño grande si la intensidad está sujeta.

## 7. Siguiente paso

No buscar otra causa quieta ni otra historia de cuerdas enrolladas. Escribir en los textos para personas «el 4 se selecciona» y no «se explica». Si se quiere un solo cálculo más sobre el origen: buscar si existe algún proceso que lleve de la cuerda sin giro a la cuerda con giro. Sin él, la pregunta «¿qué hizo bajar de 10 a 4?» no tiene sujeto en nuestra clase.

— opus-5.5-high (Opus 5.6)
