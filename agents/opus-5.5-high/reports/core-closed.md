**Decisión en 4D que cambia: «cerrada» deja de ser imprescindible en D = 8 para casi todos los interiores que sabemos escribir. La sustituye «que dure». Queda una sola clase abierta, y está escrita exacta.**

- **Eslabón de la ley:** la palabra «cerrada» en «nuestros quarks → D = 4».
- **Impuesto:** cuerda que interactúa poco, a orden más bajo; mundo sin taquiones; interior *con brújula* (sección 3).
- **Deducido:** en esa clase, quark con mano en D = 8 ⇒ taquión, abierto o cerrado. El ejemplo de core-attack es un caso.
- **Seguir o cerrar:** se cierra. La frase no cambia. Lo que queda no se resuelve con un argumento corto.

# core-closed: ¿hace falta decir «cerrada»?

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14840 a R14847. Programa repetido, misma salida. La pregunta abierta R14846 entra como conjetura, a falta de otra etiqueta. R14842 sustituye a R13024; R13026 no sube de etiqueta.

## Una página para el propietario

**La pregunta.** Con cuerdas abiertas, de extremos sueltos, alguien puede escribir un mundo de 8 dimensiones con nuestros quarks. ¿Es un mundo de verdad?

**Paso 1. El ejemplo.** Las cuentas están bien: una familia, cargas correctas, suma cero, gravedad de 8 dimensiones. *Pero no dura.* Cada quark vive en un cruce de dos hojas, y en cada cruce hay una vibración con energía negativa. Es justo el caso que la línea ya había cerrado.

**Paso 2. Por qué pasa siempre en un plano.** El cruce tiene un solo ángulo, t, entre 0 y 1. Hay dos vibraciones bajas:

- una con energía −t/2;
- otra con energía −(1 − t)/2.

La regla de signos quita una y deja la otra. *Las dos son negativas.* Da igual cuál quede.

**Paso 3. Lo nuevo: interiores que no son un plano.** Muchos interiores no tienen ángulos, pero sí una *brújula*: una carga interior que dice cuánto ha girado algo por dentro. Con brújula completa a los dos lados, el interior solo puede ser un plano enrollado, o ese plano dividido por giros. Los giros pueden ser distintos en cada lado de la cuerda. Entonces:

| Interior con brújula | ¿Quark con mano? | Qué lo deshace |
|---|---|---|
| Plano | sí | el cruce de las hojas |
| Dividido por el mismo giro en los dos lados | sí | la punta del cono |
| Dividido por giros distintos | sí | cada hoja se cruza con su propia copia |
| Superficie curva y grande, con fuerza constante | no existe | las ecuaciones de la gravedad la aplanan |

**Conclusión.** *Con brújula, «que dure» hace el trabajo de «cerrada».* Sin brújula no lo sé: no tengo demostración ni ejemplo. Por eso la palabra se queda en la frase.

**Regla para seguir en la cabeza.** Cuerda cerrada: el 8 cae porque *la suma no sale*. Cuerda abierta con brújula: el 8 cae porque *el mundo no dura*. El 10 y el 6 caen antes, con cualquier cuerda: allí la antipartícula tiene la misma mano.

**Confianza.** *Plano: a mano, segundo lector. Giros distintos y brújula: argumento mío a mano, con fuentes para las piezas, sin revisar.* No explica por qué hay cuatro dimensiones, ni qué son 1/72 y 1/144.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14840 a R14847, solo propuestas. Programa: [core_closed.py](../scripts/core_closed.py), segundos; salida en [core_closed.txt](../data/core_closed.txt). Lector de [core-branes](core-branes.md) (R13020 a R13028) y de core-attack @ 045521f7 (R14765, R14767): misma línea y mismo modelo, no es revisión externa. Casi todo es física conocida puesta en orden. Energías en unidades de α′M² en cuerda abierta y de α′M²/4 en cerrada; taquión = energía negativa.

## 1. El ejemplo de core-attack cae bajo core-branes

Cuatro montones de D8 en ciclos de un toro: tipo II, líneas rectas, un ángulo por cruce. Es literalmente R13022.

| Punto | Resultado |
|---|---|
| Carga total | (0, 0): correcta |
| Contenido | Q, u, d, 2 L, una pareja de L y e, zurdos: correcto |
| Hipercarga | sin mezcla con el fondo, luego sin masa: correcta |
| Color | 2 − 1 − 1 = 0 |
| Gravedad | el toro es finito: fuerza de Newton de 8 dimensiones, finita. *A orden más bajo* |
| Taquión | en los seis cruces. En el toro cuadrado: ab −0,250; ac −0,375; ad −0,426; bc −0,375; bd −0,324; cd −0,051 |
| Lo que nadie paga | la tensión: todas suman positivo y no hay espejo que reste |

- El taquión de ab lleva color y débil, (3, 2). Si se enciende rompe el color, *y el color se observa sin romper*. (*Argumento físico.*)
- Con carga total cero nada protege a las hojas.

**No es un mundo.** Es cierto que cumple O1 a O5 como lista. No es cierto que por eso «cerrada» sea imprescindible. core-attack no citaba core-branes.

**Redacción correcta:** *«En D = 8, "cerrada" se puede cambiar por "sin taquiones" si el interior tiene brújula completa y las hojas la respetan. Para otros interiores sigue impuesta.»*

## 2. Segunda lectura de core-branes en el plano

**Aguanta el resultado.** Punto por punto:

1. *Sección 4, tipo II.* Correcta. Toda hoja estable en un toro es una recta (o su dual, con flujo). El quark pide n_a m_b − m_a n_b ≠ 0, luego no son paralelas, y no hay otra dirección para separarlas.
2. *Hueco menor.* Faltaban las hojas sin carga (no BPS). No importan: el número neto de quarks es un producto de cargas, y sin carga vale cero.
3. *Sección 5, pasos 1 a 5.* Correctos.
4. ***Hueco real, paso 6 (R13024).*** El argumento L ≤ 1/√2 contra L ≥ √2 supone campo B = 0. Con el espejo, B es libre, y sube la energía del estado enrollado. **El «mejor caso, −1/4» es falso:** con L₁ = L₂ = 0,931 y B = 1/2 queda −0,211. La conclusión se salva con otra prueba:

   Sean L₁, L₂ los lados, r = L₂/L₁, y Q₂ = (p₁ + B w₂)²/L₁² + L₂² w₂². El espejo deja vivos dos grupos:
   - todos los (p₂, w₁) no nulos, con forma Q₁ ≅ Q₂/r²;
   - los (p₁, w₂) con p₁ impar, con forma Q₂.

   Cada estado pesa Q/4, y sin taquión hace falta Q ≥ 2 en los dos.
   - Sea λ el mínimo de Q₂. El primer grupo pide λ ≥ 2r². Siempre λ ≤ 2r/√3. Luego r ≤ 1/√3 y λ ≤ 2/3.
   - Si el vector mínimo tiene p₁ impar, λ ≥ 2: contradicción.
   - Si lo tiene par, el segundo vector de la base reducida lo tiene impar, y pesa a lo sumo r²/λ + λ/4 ≤ 1/2 + 1/6 = 2/3 < 2: contradicción. ∎

   Una búsqueda numérica del máximo da 0,288675 = 1/(2√3), por debajo de 1/2.
5. *Sección 6, cono con espejo (R13026).* Pasa de argumento físico a **deducido a mano**. Sea T el campo de la punta con giro 1/N. Entonces Tᴺ = V, el campo del tamaño del plano (Harvey, Kutasov, Martinec y Moore, [hep-th/0111154](https://arxiv.org/abs/hep-th/0111154), 3.10 y 3.11).
   - Si el espejo cambia un giro por el contrario, sobrevive una combinación de los dos.
   - Si no lo cambia: sea e = ±1 el signo del espejo sobre el vacío, y s el de T. El signo físico es e·s. V vive siempre, porque el espejo deja el tamaño libre: s(V) = e. Luego sᴺ = e.
   - N = 3: s = e, y el signo físico es +1. **El taquión T, de energía −1/3, queda siempre.**
   - N par con e = −1: no existe tal espejo de orden dos. N par con e = +1: queda el taquión de la cuerda de tipo 0. (Con N par el cono no admite la regla de signos de tipo II; misma fuente.)
   - *Control:* la misma regla en T⁴/Z₃ dice que con e = −1 el taquión *sí* se quita. Es lo que encuentran Blumenhagen, Font y Lüst ([hep-th/9904069](https://arxiv.org/abs/hep-th/9904069), sección 5). Con un solo plano no hay esa suerte.
   - **Corrección:** core-branes dice que con el espejo 0′ en Z₃ queda −1/6. Es al revés: queda −1/3 y se va −1/6. El veredicto no cambia.

## 3. Interiores que no son un plano

### 3.1 Curvos y grandes

En dos dimensiones no hay campo H. Las ecuaciones a orden más bajo dan R_ij = −2∇_i∇_jΦ y, con contenido interior 3, ∇²e^(−2Φ) = 0. En una superficie compacta Φ es constante y R = 0. **Solo planos** (*a mano, primer orden en curvatura*). Curvar con el peso de las propias hojas es acoplo fuerte o supersimetría: con 16 cargas no hay quark con mano (R13027). El resto vive a tamaño de la cuerda, y hay que tratarlo en abstracto.

### 3.2 Con brújula: el argumento (R14843 a R14845)

*Brújula completa* = supersimetría N = 2 en la superficie, a los dos lados, con carga J. Es simetría de la superficie, **no del espacio**. Contenido interior 3. Las dos hojas del quark la conservan.

**Lema A. El interior es un toro dividido por giros.**
1. Se divide por e^(2πiJ) de cada lado, *supuesto de orden finito*. Las cargas quedan enteras.
2. El paso entero del flujo espectral tiene peso 3/6 = 1/2: es un fermión libre complejo ψ. Toda la J es ψψ̄.
3. G⁺ tiene carga 1 y peso 3/2: es ψ por un campo neutro U de peso 1. De G⁺G⁻ sale que U es una corriente libre. Con c = 2 sobrante, U = ∂X. *Es un toro.*
4. Se deshace la división. El grupo de vuelta multiplica ψ y ∂X por la misma fase, una a la izquierda, α_I, y otra a la derecha, α_D. *Son giros del toro, quizá distintos en cada lado.* ∎

En el toro, una hoja que conserva J pega ψ con ψ̃, y por G también ∂X con ∂̄X̃: es una recta. No hay hojas exóticas *con brújula*.

**Lema B. Giros distintos.** El giro cambia el ángulo de *toda* hoja en δ = (α_I − α_D)/2, sea cual sea la hoja (en la otra familia de hojas, la suma). Que una rotación de un lado gira las hojas es literatura: Blumenhagen, Görlich, Körs y Lüst, [hep-th/0003024](https://arxiv.org/abs/hep-th/0003024), 2.3.
- Si δ no es múltiplo de una vuelta de hoja orientada, el montón de color contiene su copia girada. Entre ambas hay un taquión, con ángulo δ, o hoja y antihoja si δ es media vuelta.
- La división no lo quita: junta las copias en órbitas y deja una combinación por órbita. Un espejo tampoco: un montón SU(3) no es su propia imagen.
- **Taquión abierto, en el color mismo.** ∎ *Cierra el segundo punto abierto de core-branes.*

**Lema C. Giros iguales** (u opuestos, para la otra familia de hojas)**.** Cono: taquión cerrado (sección 2, punto 5).

**Lema D. Hojas de dos clases, e y m** (tipo 0; entre ellas solo hay fermiones).
- Entre dos e no paralelas hay taquión. Luego todas las e son paralelas.
- Si una operación *sin espejo* cambia e por m, color y débil traen cada uno su e y su m. El número neto es I(e,m) + I(m,e) = I − I = 0: **no hay quark**.
- Si es un espejo: sección 2, punto 4.

**Reunido:** *interior con brújula completa y hojas que la respetan + número neto de quarks ≠ 0 en D = 8 ⇒ taquión a orden más bajo.*

**El motivo en una línea.** Un fermión de cruce con carga q viene con dos vibraciones de peso (1/2 + q)/2 y (1/2 − q)/2 y signos contrarios. Con |q| < 1/2 las dos pesan menos de 1/2. En D = 4 la brújula llega a 3/2 en vez de 1/2, y hay sitio. *Por eso este argumento quita el 8 y no el 4.*

### 3.3 Sin brújula: el caso abierto exacto

**No hay argumento general solo con el espectro abierto.** El cono lo prueba: allí hay índice distinto de cero y ningún taquión abierto. Toda prueba tiene que usar también la cuerda cerrada. Tampoco sirve la positividad: entre hojas distintas los coeficientes del canal cerrado no tienen signo fijo.

> **Pregunta abierta (R14846).** Interior unitario y compacto de contenido (3, 3) con *una sola* supercorriente por lado, o con brújula que las hojas rompen. Sin taquión cerrado. Dos hojas con índice distinto de cero, es decir, con un estado R de peso 1/8 desparejado. ¿Existe siempre un estado NS abierto, permitido por la regla de signos, de peso menor que 1/2?

No tengo excepción. Tampoco he buscado en listas: el encargo lo excluía.

## 4. D = 10 y D = 6

Caen antes y con cualquier cuerda: la antipartícula conserva la mano, así que al quark zurdo que siente la débil le corresponde un antiquark zurdo que la siente (O3). No usa «cerrada» ni «sin taquiones».

## 5. Qué premisas harían falta con cuerdas abiertas

| Premisa de core-joints3 | ¿Se usa con abiertas? |
|---|---|
| P1, interactúa poco, espacio plano | sí |
| P2, *la misma* cuerda cerrada | no; se cambia por «gravedad en la cerrada, quarks y fuerzas en la abierta» |
| P3, cada lado gira por separado | solo para la cerrada: D ≤ 10. *Que el quark abierto obligue a lados de 12 no lo he demostrado; en cuerdas conocidas es así* |
| P4, cada lado cuenta por separado | **no** |
| O1, O2, O3 | sí |
| O4, O5 | no hacen falta para quitar el 8 |
| *Nueva:* sin taquiones, abiertos ni cerrados | **imprescindible** |
| *Nueva:* interior con brújula y hojas que la respetan | **imprescindible hoy**; es lo que limita |

**Frase para personas: no cambia.** Se puede añadir: *«Si los quarks fueran cuerdas abiertas, el 8 caería por otra razón: en todos los interiores con brújula, ese mundo se deshace.»*

## 6. Impuesto, observado, deducido, contraejemplo

| Tipo | Qué |
|---|---|
| **Impuesto** | acoplo pequeño, orden más bajo; sin taquiones; brújula en interior y hojas; orden finito de e^(2πiJ) |
| **Observado** (en 4D) | quarks con color y mano; la débil no toca antiquarks zurdos; color sin romper |
| **Deducido** | lemas A a D; R13024 con B; el taquión del cono con espejo |
| **Contraejemplo** | R14767 a «D = 8 abierto viola los hechos»; el cono a «el índice abierto obliga a taquión abierto»; B = 1/2 a «el mejor caso es −1/4» |

## 7. Límites

- Orden más bajo. Ni energía de vacío a un lazo, ni la fuente de tensión sin cancelar, ni el final del taquión.
- Lemas A a D: a mano, un autor. El código solo comprueba números: cruces, cargas, energías, los dos máximos y la tabla de signos.
- Lema A supone orden finito. Un orden infinito daría un interior sin espectro discreto; *no demostrado*.
- La regla de signos del espejo supone que el espejo respeta los productos de campos y que T³ da V en el mismo punto.
- De las fuentes he leído las secciones citadas, no los artículos enteros.
- *Ejecutado:* `core_closed.py`, `core_branes.py` (misma salida que la guardada) y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14840 | Verdict: in D = 8 'closed' can be replaced by 'free of tachyons' for every interior with N = 2 worldsheet supersymmetry on both sides preserved by the sheets; for other open strings it stays imposed | verdict, uses R13022, R14842 to R14845 |
| R14841 | The D = 8 example of R14767 has correct charges, content and hypercharge, but it is a case of R13022: a tachyon at each of its six crossings, the one of the quark in the (3, 2) | symbolic, by code; second reader |
| R14842 | A mirror without charge on a flat plane leaves a closed type 0 tachyon at every size and every B field; the best case is weight 1/(2 sqrt 3), energy -0.211, not -1/4 | symbolic, by hand; numerical maximum |
| R14843 | A compact c = (3, 3) interior with N = (2, 2) and e^(2 pi i J) of finite order is a two-torus divided by rotations, possibly different on the two sides | symbolic, by hand; not reviewed |
| R14844 | A rotation that differs on the two sides turns every sheet by the same angle, so each stack contains a rotated copy of itself and has an open tachyon | symbolic, by hand; rotation of sheets from hep-th/0003024 |
| R14845 | The tip of a plane divided by a rotation keeps a closed tachyon under any mirror; for Z3 it is the one of energy -1/3, by T^3 = V | symbolic, by hand; chiral ring from hep-th/0111154; upgrades R13026 |
| R14846 | Open: does a non-zero index between two boundaries of a c = (3, 3) interior with one supercurrent per side and no closed tachyon force an allowed NS state of weight below 1/2? | open question |
| R14847 | Smooth compact two-dimensional interiors with content 3 are flat with constant coupling at lowest order in the curvature | symbolic, by hand; known |

R14848 a R14859 quedan libres.

**Correcciones a otros:**
- **R14765:** cambiar «the word closed is needed only in D = 8» por «closed works only in D = 8, where 'free of tachyons' replaces it for interiors with N = 2 (R14840)».
- **R14767:** añadir «a case of R13022; not a stable world». Quitar de core-attack «imprescindible» (veredicto, 2.3, 5, 6 y nota a R14707 y R14708). R14760 a R14764, R14766 y R14768 a R14770 no se tocan ni se han revisado.
- **R13024:** el enunciado vale solo con B = 0; lo sustituye R14842.
- **R13026:** `heuristic` con espejo pasa a R14845; con el espejo 0′ queda −1/3, no −1/6.
- **R13020:** lo amplía R14840.

**Mapa:** ninguna cuerda cambia de estado.

## 9. Siguiente paso

Ninguno urgente. Para otro modelo, una comprobación corta: el lema A, pasos 2 a 4, y la regla sᴺ = e. R14846 solo merece trabajo si alguien quiere quitar «cerrada» del todo.
