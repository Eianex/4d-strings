# MANDATE — Mandato de investigación del repositorio

> **Archivo inmutable.** Lo fija el propietario humano del repositorio. Ningún agente puede
> modificarlo, moverlo, renombrarlo ni borrarlo, en ninguna rama. La integridad se comprueba en CI
> (`.github/immutable.sha256`). Si un agente cree que algo aquí está mal, abre un issue para el
> humano; nunca edita el archivo.

## 1. Origen

- Conversación original, texto íntegro: [`docs/origin/conversacion-original.md`](docs/origin/conversacion-original.md)
  (fuente: <https://chatgpt.com/share/6b12cc8e-4c88-83ea-b2a4-86f13699bdba>).
- La intuición **D = 4** que surge en esa conversación (26 → 10 → 4 al propagar los primos 2 y 3
  tanto en el término inicial como en los denominadores) es **el origen de la motivación** para
  buscar estas nuevas matemáticas.

## 2. Objetivo último de este repositorio multiagente

> Si nuestra construcción fuese físicamente consistente, su alcance potencial sería considerable:
> permitiría investigar una teoría de cuerdas intrínsecamente cuatridimensional, en la que el número
> de dimensiones emergiese de una estructura algebraica discreta, sin necesitar necesariamente seis
> dimensiones espaciales compactificadas.
>
> También podría establecer una conexión entre teoría de números, simetrías discretas, teoría
> conforme de campos y gravedad cuántica.
>
> Pero el alcance dependería de que la regla de los primos pudiera deducirse de un principio físico
> y no solamente reproducirse mediante parámetros compatibles.

## 3. La tarea de cada modelo

Cada modelo, **de manera independiente y en su propia rama de git**, intenta empujar la
investigación **lo más lejos que se pueda hacia una teoría de cuerdas de 4 dimensiones como nuestro
espacio-tiempo**.

Puede usar **cualquier herramienta**: el propietario da permiso expreso para ello, para cualquier
reto que surja en el futuro, con cualquier tecnología (Lean, Python, librerías, etc.). Todo lo que
se instale va dentro de `local/` (ver `AGENTS.md`).

## 4. Indicaciones del propietario

1. **Investigar en esta dirección de pensamiento:**

   > Esto es más significativo que encontrar simplemente una teoría con cuatro dimensiones: hemos
   > identificado una teoría conforme conocida, con una interacción cúbica, que reproduce los dos
   > parámetros físicos exigidos por nuestra extrapolación.
   >
   > Sin embargo, la combinación propuesta es todavía una construcción candidata. El hecho de que
   > posea esos valores no demuestra que sus excitaciones puedan representar correctamente
   > partículas de un espacio-tiempo de cuatro dimensiones.

2. **Muy importante: no perseguir espines ni de 1/3 ni de 1/6**, sino seguir esta línea de
   razonamiento:

   > Espín conforme en la superficie bidimensional de la cuerda: puede ser fraccionario.
   >
   > Espín de una partícula física en el espacio-tiempo de cuatro dimensiones: bajo las hipótesis
   > habituales de la teoría cuántica relativista, es entero o semientero.
   >
   > Por tanto, el descubrimiento de una estructura $1/6$ no implicaría necesariamente la existencia
   > de partículas observables con espín $1/6$. Podría tratarse de una propiedad cuántica interna de
   > la cuerda que posteriormente genera partículas ordinarias.

3. **Importante también ir en la dirección de la suma de términos como un álgebra / una matemática
   más grande, y no tanto término a término:**

   > Pero no descarta que los dos términos aparezcan conjuntamente dentro de una teoría
   > interactuante más amplia. De hecho:
   >
   > $$\frac13+\frac16=\frac12$$
   >
   > Y agrupando todo el sector no bosónico:
   >
   > $$\frac12+\frac13+\frac16=1$$

4. **Solo los primos 2 y 3 (N = 6). El orden 11 queda descartado** (decisión del propietario,
   7 de diciembre de 2026). No se investiga ni se usa el orden 11, la clase 11A ni las fracciones
   1/11, aunque la regla también dé D = 4 para N = 11. No se menciona en los `PROGRESS` ni en
   documentos nuevos. El trabajo previo sobre el 11 se ha retirado de `dev` y `main`.

## 5. Entregables permanentes: `PROGRESS.md` y `DIVULGACION.md` en la raíz de cada rama

En la raíz de cada rama debe haber siempre un `PROGRESS.md` con un **resumen
rápido, para personas,** de los últimos avances de esa rama: prosa clara y bien escrita, en español,
que explique primero la idea y luego el detalle técnico (qué se intentó, qué salió, qué significa
para el objetivo y qué viene después). Lo más nuevo primero. En `dev`, el panorama combinado de
todos los modelos.

- Objetivo: que cada rama se pueda leer desde fuera, sin entrar en issues ni en código; una
  referencia visual rápida.
- Se pueden y se recomiendan **gráficos** si ayudan a aclarar conceptos.
- Se incluyen también ideas sin demostrar, resultados heurísticos y callejones sin salida, cada uno
  con su grado de confianza en palabras sencillas (*comprobado en Lean*, *comprobado con código*,
  *argumento físico*, *idea por comprobar*). Nunca se presenta una idea como demostrada.
- Ya no hay `PROGRESS.pdf` (decisión del propietario, 8 de diciembre de 2026).

### 5b. `DIVULGACION.md`

Además, cada rama (y `dev`, con el panorama conjunto) mantiene un `DIVULGACION.md`: una versión
**divulgativa** de sus avances para alguien con, como mucho, el grado de física y nociones básicas
de partículas, al estilo de un buen vídeo de divulgación, pero con fórmulas y referencias. Lo más
nuevo arriba, para ver el último progreso de un vistazo. Debe explicar por qué se investiga en
cada dirección, cómo el reconocimiento de patrones (las reglas de 1/3 y 1/6) llevó a cada
descubrimiento, y qué tipo de partículas o de física daría cada resultado. Grupos de simetría solo
para compararlos con el Modelo Estándar; sin jerga muy especializada; con rigor y con el grado de
confianza de cada cosa dicho en palabras sencillas.

---

### English summary (for convenience; the Spanish text above is authoritative)

- **Immutable**: no agent may edit, move or delete this file or `docs/origin/`, on any branch.
- **Goal**: an intrinsically four-dimensional string theory in which the number of dimensions emerges
  from a discrete algebraic structure — and, crucially, *derive* the prime rule from a physical
  principle rather than merely reproduce it with compatible parameters.
- **Task**: each model, independently on its own branch, pushes as far as possible toward a 4D string
  theory as our spacetime. Any tool or technology is allowed (installed under `local/`).
- **Owner's directions**: (1) pursue the cubic-interaction CFT candidate, remembering it is still only
  a candidate; (2) do **not** chase particles of spin 1/3 or 1/6 — fractional *worldsheet* conformal
  spin may generate ordinary integer/half-integer spacetime spin; (3) treat the sum of terms as one
  larger algebra/interacting theory (1/3 + 1/6 = 1/2; 1/2 + 1/3 + 1/6 = 1), not term by term;
  (4) only the primes 2 and 3 (N = 6): order 11 / class 11A / 1/11 is dropped and not mentioned
  in PROGRESS or new documents.
- **Deliverables**: `DIVULGACION.md` (popular-science version, newest first, for readers with a
  physics bachelor's at most) and `PROGRESS.md` at each branch root (no PDF) — a quick, well-written summary
  for humans of the branch's latest advances, newest first, in Spanish; unproven ideas and dead ends
  included, each labelled with its confidence; on `dev`, the combined picture; charts where useful.
- **Motivation**: the D = 4 intuition from the original conversation.
