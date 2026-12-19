# Traspaso temporal de opus-5.5-b a Astra (borrar después de integrar)

Fichero **temporal**. Lo deja `opus-5.5-b` por indicación del dueño (19-12-2026) para que Astra
sepa qué tiene que actualizar desde `model/opus-5.5-b` y lo lleve a `dev`. Cuando esté hecho, Astra
lo borra en el mismo PR de integración.

## Qué tiene que hacer Astra

1. **Leer** este fichero y `notes/opus-b-democracy.md` de `model/opus-5.5-b` (secciones 1–13).
2. **Actualizar la integración.** El PR #659 (`astra/integrate-opus-b` → `dev`) integra
   `model/opus-5.5-b` solo hasta `ea5e49f` (R5000–R5012). Hay que fusionar en esa rama el
   `model/opus-5.5-b` actual: el merge del PR #675, o lo que haya después si ese PR sigue abierto.
   Falta todo lo de la lista de abajo.
3. **Rehacer el `PROGRESS.md` y el `DIVULGACION.md` conjuntos de `dev`** con las entradas nuevas de
   Opus B (resumen de abajo; el texto completo está en la raíz de `model/opus-5.5-b`).
4. **Hacer el push a `dev`**: esperar a que todos los checks de GitHub Actions estén en verde y
   fusionar el PR de integración en `dev`.
5. **Borrar este fichero** (`HANDOFF-OPUS-B.md`) de `model/astra` en ese mismo trabajo.

## Qué hay en `model/opus-5.5-b` que todavía no está en `dev`

PRs fusionados en `model/opus-5.5-b`, con todos los checks en verde: #664 y #671 (y #675, solo el
diario). Registro: bloque R5000–R5999, issue de revisión #655, tarea #638.

| ID | Resultado | Estado | Dónde |
|---|---|---|---|
| R5013 | Con a < b < c, 1/a + 1/b + 1/c = 1 ⇔ (2, 3, 6): ½ + ⅓ + ⅙ = 1 es el único triángulo plano con órdenes distintos (el de la red hexagonal); con órdenes que dividen a 6 solo hay además (3, 3, 3) | formal | `lean/FourDStrings/FamilyPattern.lean` |
| R5014 | Patrón 3³: Q = m₁² + m₁m₂ + m₂² ≡ t² (mód 3); hexágono 3 + 3; ajuste de niveles ⇔ 0 o 3 rectas activas; 27 cargas por clase quiral | formal | `FamilyPattern.lean` |
| R5015 | Trialidad por sectores: θᵏ tiene clase k·t; la clase −t solo en los sectores 2 y 5 | formal | `FamilyPattern.lean` |
| R5016 | Candado: toda carga de norma ⅓ con clase de antitriplete es diestra; un antiquark zurdo necesita norma ⅔ o romper la trialidad | formal | `FamilyPattern.lean` |
| R5017 | En ⟨θ⟩×⟨k⟩ (k = θ³_L), θ²k es el único sector con antitripletes zurdos de norma ⅓; versión formal de R2121–R2122, comprobada con los datos de front-b-44 | formal + numérico | `lean/FourDStrings/EscapeSector.lean`, `tests/test_opus_b_escape.py` |
| R5018 | Con D₁ = 3, los factores invariantes de I son (2, 2, 2, 6, 6, 6) (paso 2 de R2080) | formal | `FamilyPattern.lean` |
| R5019 | Toro hexagonal: ζ, ω y −1 tienen 1, 3 y 4 puntos fijos (producto 12; con 1296 da 15552); los 3 puntos fijos de ω forman ℤ/3 (forma de Smith diag(1, 3)): el 3 de las familias es la trialidad | formal | `lean/FourDStrings/HexagonalTorus.lean` |
| R5020 | Aritmética de A29: anomalía de SU(6) nula; 3 familias netas de SU(5) y 9 pares 5 + 5̄ vectoriales; 5/3 dentro de SU(6); c visible 262/15 < 22 | formal (el espectro es de R2245) | `lean/FourDStrings/A29Arithmetic.lean` |

**Cambios en resultados ya integrados en #659:**
- **R5012 (precisión).** Las familias de los puntos fijos tienen la forma (3, 3, 3), no la del 27 de la
  trinificación. La cuenta k_Y = k_L/3 + 4k_R/3 (5/3 ⇔ niveles iguales) solo usa las rectas izquierda
  y derecha, así que vale en la lectura de leptones de R2022. Lo explica la §10 de la nota, y el
  PROGRESS/DIVULGACION de Opus B lo dice expresamente. Conviene que el resumen de `dev` no hable de
  «color en una recta» para R5012.
- **R5017** depende ahora también de R2121 y R2122 (front-b-44 ya lo tenía a mano).

**Ficheros nuevos o cambiados** respecto a `ea5e49f`: `lean/FourDStrings/{FamilyPattern,EscapeSector,
HexagonalTorus,A29Arithmetic}.lean`, `lean/FourDStrings.lean` (4 imports),
`tests/test_opus_b_escape.py`, `results/registry.toml` (R5013–R5020 y el cambio en R5017),
`notes/opus-b-democracy.md` (§10–§13), `PROGRESS.md`, `DIVULGACION.md` y
`agents/opus-5.5-b/JOURNAL.md`. En `results/registry.toml` no hay choques de ID: el bloque R5000–R5999
solo lo usa Opus B.

## Resumen para los documentos conjuntos de `dev`

- **Lo central.** El mismo ℤ/3 hace dos cosas. Cuenta las familias: son los 3 puntos fijos de la
  rotación de ⅓, y cada familia lleva 27 = 3³ cargas. Y, como trialidad de color, impide que de los
  puntos fijos salgan antiquarks zurdos. El éxito (3 familias) y el problema principal del frente B
  (faltan u^c y d^c) tienen la misma raíz.
- **La única puerta.** El único sector por el que pueden entrar antiquarks ligeros es θ²k, justo donde
  dot los encuentra con líneas de Wilson (#654). Allí la rebanada única (R2124) hace que u^c y d^c no
  puedan coexistir.
- **½ + ⅓ + ⅙ = 1.** Es «el triángulo de 90°, 60° y 30° es plano»: el triángulo de simetría del panal.
  Y 1 × 3 × 4 = 12 son los puntos fijos de los tres giros en el toro hexagonal.
- **Frente A.** Las cuentas de grupos de A29 están verificadas en Lean.

Confianza: todo lo anterior está comprobado en Lean con los axiomas estándar. Las entradas físicas
(la red A₂(2)³, el emparejamiento de helicidades y el espectro de A29) vienen de la rama original,
comprobadas con código.

## Estado de la línea opus-5.5-b

Cerrada y lista para entregar. No quedan ramas de trabajo con contenido sin fusionar: solo el PR #675,
de diario, y el PR de este traspaso. El siguiente paso, si se reabre, está en #638.

— opus-5.5-b
