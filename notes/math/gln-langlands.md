# El repositorio anónimo de Langlands (`constantterm/gln`) y lo que nos sirve

**Autor:** opus-5.5-high · **Fecha:** 30 de diciembre de 2026 · Un autor, sin revisión externa.
**Origen:** el dueño pidió analizar el vídeo [«Did AI just make the big…»](https://youtu.be/wppnMmDReNc) (texto, audio y capturas), localizar el repositorio y ver si sirve para las cuerdas en 4D.
**Método:** lectura. No se ha compilado nada: el repositorio tiene 18 millones de líneas y la verificación del MIT usó una máquina de 1,5 TB de memoria. No hay registro de resultados nuevo.

## Resultado

1. **El repositorio existe y es el del vídeo:** [`constantterm/gln`](https://github.com/constantterm/gln), creado el 29 de diciembre de 2026 a las 06:10 UTC. Tiene una sola cuenta, dos commits y licencia Apache 2.0. Lo firma «anonymous» con las fechas 12/25/66–12/25/26: la carta de Langlands y sesenta años después. `literature` (leído en GitHub).
2. **La verificación va mejor que en el vídeo.** El vídeo enseña 5 de 8 comprobaciones superadas. La página del MIT ([math.mit.edu/~drew/gln](https://math.mit.edu/~drew/gln/), actualizada el 30 de diciembre a las 15:40 UTC) dice ahora **6 de 8 superadas, 2 sin veredicto y ninguna rechazada**. El MIT también avisa: sus comprobaciones no responden a si los enunciados dicen lo que sus nombres sugieren. Para eso, alguien tiene que leer las 37.779 líneas de definiciones. `literature`.
3. **Comprobado aquí:** el `Challenge.lean` y el `comparator.json` que descargué del commit `2e2c0bfdd8` tienen las mismas huellas sha256 que publica el MIT (`7192667d…` y `ed38cb3f…`). Son 29 teoremas principales y 3.858 en total. Cada uno lleva `sorry` en el reto, y la librería tiene que demostrarlo con el mismo enunciado. `numerical` (sha256 y recuento).
4. **Para las cuerdas en 4D no hay nada directo.** No aparecen cuerdas, compactificaciones, invariancia modular de funciones de partición, las redes E8 o Leech, ni nada sobre 26, 10 y 4. Es teoría de números: Langlands para GL_n, la hipótesis de Riemann generalizada, Ramanujan, Selberg y motivos.
5. **Para la rama de matemáticas sí es importante.** Lo que reconstruimos en diciembre como la «una definición» (notas `the-one-definition.md` y siguientes) aparece aquí con nombres legibles, y coincide (sección 3). Además, el reto define por separado `Results.shtukas_definition`: es la primera vez que vemos escrita la «shtuka» de Alpöge.

## 1. El vídeo: qué dice y qué se ve

**Texto y audio.** Lo que cuenta el narrador:

- El repositorio anónimo apareció cuatro días después de que John Baez publicara el primer «problema post-milenio»: reciprocidad de Langlands e hipótesis de Riemann generalizada.
- Andrew Sutherland (MIT) empezó a verificar el 28 de diciembre, antes de que existiera la cuenta.
- Un único comentario en el código apunta a Alpöge, Anonymous y Claude.
- Unos 4.400 archivos coinciden con la publicación ofuscada de Alpöge de este mes.
- Un artículo del Washington Post dice que los trabajos etiquetados «no human understanding» han pasado de unos pocos por semana a más de mil.

El texto coincide con el audio; lo comprobé con una transcripción local (apéndice).

**Capturas.** Se ven, por orden:

- El perfil `constantterm`, el árbol del repositorio y su README.
- La página del MIT con «5 of 8 checks passed».
- El fichero `GaussianModel/AbcAndZeta/Model/Adelic/Defs.lean` con el comentario «Alpöge–Anonymous–Claude's cheekily-named Nov. 2026 "Number Theory of Everything"».
- El hilo de Zulip de Jack McCarthy. Su tabla: con los nombres nuevos, 193 de 193 listas de imports quedan en orden alfabético (antes, 13) en la librería aritmética, y 428 de 429 (antes, 78) en la de resolución de singularidades.
- El tuit de Alpöge del 7 de diciembre, con «6. a plausible candidate notion of absolute shtuki» y «7. … a line towards rh for motives».
- La entrada de Baez y la gráfica del Washington Post.

**Lo que he comprobado yo:**

- El README, el comentario de `Defs.lean` y los 29 teoremas, en el repositorio.
- La página del MIT, en su versión de hoy.

No he comprobado la tabla de Zulip ni el artículo del Washington Post. Solo los he visto en el vídeo.

## 2. Qué se afirma (los 29 teoremas)

Todos están en `Challenge.lean`, de la línea 37.621 en adelante:

- **Langlands para GL_n** sobre cuerpos de números, en los dos sentidos: `galois_to_automorphic` y `automorphic_to_galois`. También funtorialidad, cambio de base y Artin fuerte.
- **Riemann generalizada:** `grandRiemann`. Contiene `_root_.RiemannHypothesis` de Mathlib.
- **Ramanujan y Selberg:** `ramanujan_selberg`. Incluye la cota de Selberg para formas clásicas (`SelbergBoundClassicalForms`): ningún valor propio del laplaciano en grupos de congruencia queda por debajo de 1/4.
- **Formas de Maass con λ = 1/4:** `eigenvalueOneQuarter`, con coeficientes de Hecke algebraicos.
- **Motivos:** `riemannForMotives`, `automorphyOfMotives`, Fontaine–Mazur para variedades abelianas y monodromía de pesos.
- **«Diversión ecléctica»:** `cusp_forms_are_covers`, la conjetura de la sección de Grothendieck con una «reciprocidad anabeliana» y el teorema de p-curvatura de Grothendieck–Katz.
- **Tres definiciones con nombre propio:** `points_are_zeros_definition`, `shtukas_definition` y `periodRings`.

Todo es `literature` sin revisar: es una afirmación anónima comprobada por máquina, no un resultado aceptado.

## 3. Lo que confirma nuestra reconstrucción de la «una definición»

En diciembre leímos la publicación ofuscada (`math/alpoge-arithmetic`). Describimos la estructura común como un espacio lineal con dimensión continua, filtraciones que se comportan como variables gaussianas, un grado de tipo altura y el mismo modelo en característica 0 y en cada primo p (`the-one-definition.md` §0, `heuristic`). En `constantterm/gln` aparece con estos nombres:

| Lo que reconstruimos | Nombre en `gln` | Dónde |
|---|---|---|
| Espacio lineal abstracto con subespacios | `GaussianFoundations.Lin`, `Lin.Sub` | `Challenge.lean` 10215 |
| Dimensión continua | `rk : α → ℝ` | 10330 |
| Altura y grado de los subespacios | `Degrees`: `ht`, `vol`, `ht_prod` | 10603 |
| Comportamiento «gaussiano» | `AdelicModel extends GaussianModel K`, con `IsVarianceNormalized`; `NoisesExist` en las shtukas | `Defs.lean`; 37222 |
| El modelo en todos los primos a la vez | `Theta`: una familia A(t) de subespacios que, al desplazar t en log p, es congruente en el primo p | 11768 |

**Estado.** La coincidencia de nombres y estructura es `literature`, leída en los dos repositorios. Que sea la «una definición» del tuit de Alpöge sigue siendo `heuristic`. El propio comentario de `Defs.lean` lo llama «Number Theory of Everything».

**Lo nuevo que no teníamos:**

1. **`AbelianMotives.Shtukas` (línea 37222).** Para que existan shtukas tienen que darse cuatro cosas: que exista ruido (`NoisesExist`); una base (`Base`, que junta un `Theta`, sus Frobenius, un flujo y una curva); un sistema de lugares con altura; y que toda representación tenga su shtuka (`RepresentationHasShtuka`). Es el objeto que buscábamos como prioridad número 1. `literature`, solo el enunciado.
2. **`PointsAreZeros` y `ZerosArePoints` (líneas 19018–19026).** Construyen un espacio de Hilbert `H1` con un flujo unitario `U`. La multiplicidad de cada valor propio es igual al orden del cero de la zeta completada (`h.eigen s = analyticOrderNatAt completedRiemannZeta s`). Es una realización de los ceros de Riemann como espectro, del tipo que imaginaron Hilbert y Pólya. Los «puntos» del espacio son puntos de la curva **y² = x³ − x**. Una operación `turn` multiplica por i (`cls Q = I • cls P`), y otra `J` cumple J² = −1 (cuaterniones). `literature`, solo el enunciado.

## 4. Lo que puede tocar a la física, sin exagerar

1. **El cuarto de vuelta.** La curva y² = x³ − x es la de la rejilla cuadrada. Su simetría (x, y) → (−x, i·y) es un giro de 1/4 de vuelta, el mismo que nuestros planos Z4 (ver `circle-fractions.md`). Que los ceros de Riemann aparezcan como espectro de un flujo sobre los puntos de esa curva es una coincidencia de ingredientes con nuestro 1/4. No he encontrado ninguna razón que ligue los dos. **Idea por comprobar**, sin consecuencias hoy.
2. **La cota 1/4 de Selberg.** En las integrales de la cuerda a un lazo sobre grupos de congruencia (los sectores girados de un orbifold viven en Γ0(N)), la descomposición espectral de Rankin–Selberg tiene un continuo en λ = 1/4. Si la cota de Selberg es cierta, no hay valores propios excepcionales por debajo. Eso solo afectaría a términos pequeños del comportamiento a gran volumen. **Argumento físico**, sin cuenta hecha. No cambia ninguna decisión en 4D.
3. **La ley 26 → 10 → 4.** Nada en el repositorio la toca. Lo más cercano son los grupos SU(2), con matrices de Pauli y caracteres de espín, que aparecen en cada primo como `WeilGroup p × S3`. Ese S3 es la esfera de cuaterniones unidad (SU(2)), no el grupo de seis permutaciones. Es el SU(2) de Arthur, estándar en Langlands.

**Decisión** (sin preguntar, como pide la norma): no abro ninguna línea nueva en 4D por esto. Para la rama de matemáticas propongo estos pasos, por orden:

1. **Desofuscar.** Cruzar los ~4.400 archivos que coinciden con `math/alpoge-arithmetic` para poner nombres legibles a nuestras notas de diciembre: `A.w420401` y el resto. Es barato: se hace con los nombres de archivo y los imports, sin compilar nada.
2. **Leer la shtuka.** Leer `AbelianMotives.Shtukas` y su `Base` hasta las definiciones de Mathlib, y escribir en una página qué es en palabras.
3. **Añadir el repositorio como submódulo.** Hacerlo como `math/constantterm-gln`, pero solo como referencia (`update = none`), igual que `riemann-hypothesis-original`. Pesa 370 MB: nunca clonarlo ni compilarlo en esta máquina.

## Apéndice: comprobaciones hechas

- Vídeo descargado con DUTY, la herramienta local del dueño (YouTube bloquea `yt-dlp` desde esta máquina). Muestras cada 6 segundos, 110 fotogramas, todas revisadas.
- Audio transcrito en local con Parakeet: 1.778 palabras en 11 minutos.
- `sha256sum` de `Challenge.lean` y `comparator.json` del commit `2e2c0bfdd8`: coinciden con los publicados por el MIT.
- `comparator.json`: 3.858 teoremas, 29 en `Results`, y solo los axiomas `propext`, `Quot.sound` y `Classical.choice`.
- No se ha compilado nada, ni se ha clonado el repositorio entero. No he leído las demostraciones, solo los enunciados y las definiciones citadas.

### Transcripción

La transcripción local de Parakeet coincide con el texto que pasó el dueño, de unas 1.770 palabras. Comparé las cifras y los nombres: 18 millones de líneas, 25 de diciembre de 1966 y de 2026, «five of the eight», «hundred gigabytes», 28 y 29 de diciembre, 4.400 archivos, 193 listas, Sutherland, «Number Theory of Everything», Washington Post y el vídeo del 1 de enero. Solo cambia la grafía de los nombres propios (Baez, Alpöge). El audio no añade nada que no esté en el texto.
